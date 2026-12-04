"""Benchmark documented FullWAVE MPI settings without changing the P0 input deck."""
import argparse
from contextlib import contextmanager
import ctypes
import json
from ctypes import wintypes
import math
from pathlib import Path
import msvcrt
import os
import re
import struct
import subprocess

import psutil
import win32api
import win32job

from p0_run import design_for, native_state, optical_results, parameters, signature, validate_trace
import run_rsoft as rs
import windows_budget as budget

# 2020.03 FullWAVE manual section 7.D documents fwmpirun -np and -hosts.
DEFAULT_OPTIONS = (("legacy4", 4), ("performance4", 4), ("physical8", 8),
                   ("physical12", 12), ("physical16", 16), ("physical24", 24))


def physical_cpu_ids():
    query = ctypes.windll.kernel32.GetSystemCpuSetInformation
    query.argtypes = [ctypes.c_void_p, wintypes.ULONG, ctypes.POINTER(wintypes.ULONG),
                      wintypes.HANDLE, wintypes.ULONG]
    size = wintypes.ULONG()
    query(None, 0, ctypes.byref(size), None, 0)
    buffer = ctypes.create_string_buffer(size.value)
    if not query(buffer, size, ctypes.byref(size), None, 0):
        raise OSError("Windows did not return CPU topology")
    allowed = set(psutil.Process().cpu_affinity())
    physical = {}
    pos = 0
    while pos < size.value:
        length, kind = struct.unpack_from("<II", buffer, pos)
        if kind == 0:
            _, group, logical, core, _, _, efficiency = struct.unpack_from("<IHBBBBB", buffer, pos + 8)
            if group == 0 and logical in allowed:
                physical.setdefault(core, (efficiency, logical))
        pos += length
    return [logical for _, logical in sorted(physical.values(), key=lambda slot: (-slot[0], slot[1]))]


@contextmanager
def cpu_job(cmd, *, mpi, threads, cpus, **kwargs):
    if mpi * threads > len(cpus):
        raise ValueError("MPI request exceeds selected physical cores")
    job = win32job.CreateJobObject(None, "")
    try:
        limits = win32job.QueryInformationJobObject(job, win32job.JobObjectExtendedLimitInformation)
        limits["BasicLimitInformation"].update(
            LimitFlags=win32job.JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
            | win32job.JOB_OBJECT_LIMIT_AFFINITY | win32job.JOB_OBJECT_LIMIT_PRIORITY_CLASS,
            Affinity=sum(1 << cpu for cpu in cpus), PriorityClass=subprocess.BELOW_NORMAL_PRIORITY_CLASS)
        win32job.SetInformationJobObject(job, win32job.JobObjectExtendedLimitInformation, limits)
        env = kwargs["env"]
        for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
            env[key] = str(threads)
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
                        raise OSError("Unable to resume the P0 solver job")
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


def instrumented_launch(original, cpus, accounting):
    @contextmanager
    def launch(cmd, *, mpi, threads, **kwargs):
        env = original(cmd, mpi=mpi, threads=threads, **kwargs) if cpus is None else cpu_job(
            cmd, mpi=mpi, threads=threads, cpus=cpus, **kwargs)
        with env as (process, job, allowed):
            yield process, job, allowed
            basic = win32job.QueryInformationJobObject(job, win32job.JobObjectBasicAccountingInformation)
            accounting.update(cpu_busy_seconds=(basic["TotalUserTime"] + basic["TotalKernelTime"]) / 1e7,
                              logical_cpu_ids=allowed)
            try:
                combined = win32job.QueryInformationJobObject(job, win32job.JobObjectBasicAndIoAccountingInformation)
                io = combined.get("IoInfo", combined.get("IoCounters", {}))
                accounting["job_read_bytes"] = io.get("ReadTransferCount")
                accounting["job_write_bytes"] = io.get("WriteTransferCount")
            except (OSError, ValueError, NotImplementedError):
                pass
            rs.write_json(Path(kwargs["cwd"]) / "benchmark_accounting.json", accounting)
    return launch


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-root", required=True, type=Path)
    parser.add_argument("--history", required=True, type=Path)
    parser.add_argument("--install", required=True, type=Path)
    parser.add_argument("--angle", type=float, default=45.0)
    parser.add_argument("--grid", type=float, default=.24)
    args = parser.parse_args()
    root = args.native_root.resolve(strict=True)
    if (root / "PAUSED").exists():
        parser.error("P0 must be drained and resumed deliberately before benchmarks")
    if any(p.info["name"].casefold() in ("fullwave.exe", "fwmpirun.exe")
           for p in psutil.process_iter(["name"]) if p.info["name"]):
        parser.error("A FullWAVE process is already active")
    root_bench = root / "cpu_benchmark"
    root_bench.mkdir(exist_ok=True)
    results_path = root_bench / f"a{args.angle:g}_g{args.grid:g}.json"
    fields = args.history / "00_baseline_audit/orthogonal_reference_fields"
    inputs = {p.name: p.read_bytes() for p in sorted(fields.glob("mode_*"))}
    if len(inputs) != 36:
        raise ValueError("Missing the 36 historical fields")
    rs.ROOT = root
    original = budget.launch
    ids = physical_cpu_ids()
    records = []
    best = None
    reference = None
    with (root / "p0.lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        for label, ranks in DEFAULT_OPTIONS:
            cpus = None if label == "legacy4" else ids[:ranks]
            if cpus is not None and len(cpus) != ranks:
                break
            requested = dict(parameters(args.install, inputs), mpi=ranks)
            members, raw = [], {}
            for role in ("control", "pair"):
                accounting = {}
                budget.launch = instrumented_launch(original, cpus, accounting)
                deck = design_for(args.angle, args.grid, role == "pair")
                key = dict(requested, input_sha256=signature(deck))
                name = f"a{args.angle:g}_g{args.grid:.2f}_{label}_{role}"
                volume = math.ceil(40 / args.grid) ** 2 * math.ceil(12 / args.grid)
                estimate = int(110 * volume + (300 + 32 * ranks) * 2**20)
                try:
                    rs.run(args.install, "cpu_benchmark", name, "fullwave", deck, ("out.tmn",),
                           0, timeout=3600, inputs=inputs, mpi=ranks, estimated_bytes=estimate)
                finally:
                    budget.launch = original
                path, evidence = native_state(root_bench, name, "native_benchmark", key)
                if path is None:
                    members.append(dict(role=role, status="failed_or_dispatch_deferred"))
                    break
                raw[role], native = validate_trace(path)
                measurement = path / "benchmark_accounting.json"
                if measurement.is_file():
                    accounting = json.loads(measurement.read_text())
                trace = json.loads((path / "resource_trace.json").read_text())
                elapsed = evidence["execution_seconds"]
                members.append(dict(
                    role=role, status="success", **evidence, **native, **accounting,
                    output_bytes=sum(i.stat().st_size for i in path.glob("out.*")),
                    min_available_phys_bytes=min(sample["available_bytes"] for sample in trace),
                    mean_host_cpu_percent=sum(s["cpu_percent"] for s in trace) / len(trace),
                    peak_host_cpu_percent=max(s["cpu_percent"] for s in trace),
                    disk_free_bytes=psutil.disk_usage(str(path)).free,
                    system_swap_used_bytes=psutil.swap_memory().used,
                    avg_job_cpu_percent=100 * accounting["cpu_busy_seconds"] / (elapsed * psutil.cpu_count())
                    if "cpu_busy_seconds" in accounting else None,
                ))
            row = dict(label=label, mpi_ranks=ranks, members=members)
            records.append(row)
            if len(raw) < 2:
                row["decision"] = "native_or_resource_failure"
            else:
                observables = [r for r in optical_results(raw["pair"], raw["control"]) if r["distance_um"] == 10]
                optics = {r["scope"]: r["excess_il_db"] for r in observables if "excess_il_db" in r}
                xt = {r["port"]: r.get("xt_candidate_db") for r in observables if r["port"] in ("P3", "P4")}
                used = sum(m["execution_seconds"] for m in members)
                row.update(paired_seconds=used, center_relative_il_db=optics, center_resolved_xt_db=xt,
                           decision="baseline")
                if reference is None:
                    reference = optics, xt
                else:
                    ref_il, ref_xt = reference
                    differences = {k: abs(optics[k] - ref_il[k]) for k in optics.keys() & ref_il.keys()}
                    xt_differences = {k: abs(xt[k] - v) for k, v in ref_xt.items()
                                      if v is not None and xt.get(k) is not None}
                    detection_change = {k for k in xt if (xt[k] is None) != (ref_xt.get(k) is None)}
                    row.update(speedup_vs_legacy4=records[0]["paired_seconds"] / used,
                               relative_il_abs_change_db=differences, xt_abs_change_db=xt_differences,
                               xt_detection_change=sorted(detection_change))
                    if (len(differences) != 2 or max(differences.values()) > .001
                            or detection_change or any(v > .2 for v in xt_differences.values())):
                        row["decision"] = "optical_replay_difference"
                    elif min(m["min_available_phys_bytes"] for m in members) < psutil.virtual_memory().total * .20:
                        row["decision"] = "memory_pressure"
                    elif best and used >= .95 * best["paired_seconds"]:
                        row["decision"] = "no_meaningful_speedup"
                    else:
                        row["decision"] = "improved_throughput"
                if row["decision"] in ("baseline", "improved_throughput"):
                    best = row
            rs.write_json(results_path, dict(angle_deg=args.angle, grid_um=args.grid, logical_cpu_count=os.cpu_count(),
                                            physical_cpu_count=len(ids), best_trial=best["label"] if best else None,
                                            trials=records))
            print(label, row["decision"], row.get("paired_seconds"), row.get("speedup_vs_legacy4"), flush=True)
            if row["decision"] in ("native_or_resource_failure", "memory_pressure", "optical_replay_difference"):
                break
            if row["decision"] == "no_meaningful_speedup" and ranks >= 8:
                break


if __name__ == "__main__":
    main()
