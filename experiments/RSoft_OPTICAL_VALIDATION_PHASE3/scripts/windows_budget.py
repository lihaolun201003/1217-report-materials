"""Bound native RSoft jobs on this Windows host."""
from contextlib import contextmanager
import ctypes
from datetime import datetime
import msvcrt
import os
import subprocess
import time

import psutil
import win32api
import win32job


MIB = 2**20


def check_pause(root):
    if (root / "PAUSED").exists():
        raise SystemExit("Phase 3 is paused.")


@contextmanager
def dispatch_slot(root, solver):
    folder = root / "logs" / "slots"
    folder.mkdir(exist_ok=True)
    slot = "native_fullwave" if solver == "fullwave" else "native_host"
    with (folder / f"{slot}.lock").open("a+b") as lock:
        if not lock.tell():
            lock.write(b"0")
            lock.flush()
        while True:
            check_pause(root)
            lock.seek(0)
            try:
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError:
                time.sleep(2)
            else:
                break
        try:
            yield
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)


def await_headroom(root, estimated_bytes, solver):
    start = time.monotonic()
    deadline = start + (600 if estimated_bytes >= 1500 * MIB else 1800)
    hot_samples = 0
    while True:
        check_pause(root)
        memory = psutil.virtual_memory()
        cpu = psutil.cpu_percent(interval=2)
        hot_samples = hot_samples + 1 if cpu >= 85 else 0
        sample = {"timestamp": datetime.now().astimezone().isoformat(), "cpu_percent": cpu,
                  "memory_percent": memory.percent, "available_bytes": memory.available}
        # Fine-grid MPI can use a small part of the normal reserve. Never
        # start above 75% usage, or with an estimated remainder below 21%.
        reserve = .21 if estimated_bytes >= 800 * MIB else .25
        sample["estimated_post_launch_memory_percent"] = (
            100 * (memory.used + estimated_bytes) / memory.total)
        sample["single_beamprop_memory_fallback"] = False
        if (memory.percent <= 75 and memory.available >= memory.total * reserve + estimated_bytes
                and cpu < 85):
            return sample
        if (solver == "bsimw32" and estimated_bytes <= 350 * MIB and
                time.monotonic() - start >= 120 and cpu < 85 and memory.percent <= 77 and
                sample["estimated_post_launch_memory_percent"] <= 79 and
                not any(p.info["name"].casefold() in ("fullwave.exe", "fwmpirun.exe")
                        for p in psutil.process_iter(["name"]) if p.info["name"])):
            sample["single_beamprop_memory_fallback"] = True
            return sample
        if time.monotonic() >= deadline:
            raise TimeoutError(f"Native dispatch deferred: {sample}, estimated job bytes {estimated_bytes}, "
                               f"consecutive high CPU samples {hot_samples}")
        time.sleep(8)


@contextmanager
def launch(cmd, *, mpi, threads, **kwargs):
    available = psutil.Process().cpu_affinity()
    budget = max(1, len(available) // 2)
    if mpi * threads > budget:
        raise ValueError(f"{mpi} ranks × {threads} threads exceeds {budget} logical processors")
    cpus = available[-budget:]
    job = win32job.CreateJobObject(None, "")
    try:
        limits = win32job.QueryInformationJobObject(job, win32job.JobObjectExtendedLimitInformation)
        limits["BasicLimitInformation"].update(
            LimitFlags=win32job.JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
            | win32job.JOB_OBJECT_LIMIT_AFFINITY | win32job.JOB_OBJECT_LIMIT_PRIORITY_CLASS,
            Affinity=sum(1 << cpu for cpu in cpus), PriorityClass=subprocess.BELOW_NORMAL_PRIORITY_CLASS)
        win32job.SetInformationJobObject(job, win32job.JobObjectExtendedLimitInformation, limits)
        env = kwargs["env"]
        for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
            env[var] = str(threads)
        if mpi > 1:
            env["I_MPI_PIN"] = "0"
        with subprocess.Popen(cmd, creationflags=0x00000004 | subprocess.BELOW_NORMAL_PRIORITY_CLASS,
                              **kwargs) as process:
            try:
                handle = win32api.OpenProcess(0x1F0FFF, False, process.pid)
                try:
                    win32job.AssignProcessToJobObject(job, handle)
                    resume = ctypes.windll.ntdll.NtResumeProcess
                    resume.argtypes = [ctypes.c_void_p]
                    if resume(int(handle)):
                        raise OSError("Unable to resume the resource-limited RSoft launcher")
                finally:
                    handle.Close()
                yield process, job, cpus
            finally:
                counts = win32job.QueryInformationJobObject(job, win32job.JobObjectBasicAccountingInformation)
                if counts["ActiveProcesses"]:
                    win32job.TerminateJobObject(job, 1)
                if process.poll() is None:
                    process.kill()
    finally:
        job.Close()


def sample(job):
    counts = win32job.QueryInformationJobObject(job, win32job.JobObjectBasicAccountingInformation)
    limits = win32job.QueryInformationJobObject(job, win32job.JobObjectExtendedLimitInformation)
    memory = psutil.virtual_memory()
    return {"timestamp": datetime.now().astimezone().isoformat(), "cpu_percent": psutil.cpu_percent(),
            "memory_percent": memory.percent, "available_bytes": memory.available,
            "active_job_processes": counts["ActiveProcesses"], "total_job_processes": counts["TotalProcesses"],
            "peak_job_commit_bytes": limits["PeakJobMemoryUsed"]}
