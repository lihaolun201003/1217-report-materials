"""Resume P2 BeamPROP cases while yielding this host to FullWAVE."""
import argparse
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

import msvcrt
import numpy as np
import psutil
import win32api
import win32job

ROOT = Path(__file__).resolve().parent
PHASE3 = ROOT.parents[1] / "RSoft_OPTICAL_VALIDATION_PHASE3"
sys.path.insert(0, str(PHASE3 / "scripts"))
from beamprop_normal_core import normal_width, remove_phase
from convergence_runs import basis, symbols
from crossing import bpm_cross
from run_rsoft import digest, write_json

GIB = 2**30
ANGLES = sorted({*range(1, 41), .25, .5, .75, 5.153763, 5.5, 6.5, 7.5, 8.5,
                 9.5, 12.5, 17.5, 22.5, 27.5, 32.5, 37.5})
BASE = (.25, .35, 24, 2, "BC_STBC", 0)
OPTIONS = {"monitor_step_size": 4, "num_threads": 2}
FIXTURES = (1, 5, 7.5, 10, 20, 30, 40)
SMALL_PEAK_NEIGHBORS = (.625, .875, 1.5, 1.75, 2.25, 2.5)


def cases():
    for a in [39] + [a for a in ANGLES if a != 39]:
        yield "baseline", a, BASE
    for a in (6.75, 7.25, 7.75, 8.25):
        yield "peak_neighbor", a, BASE
    for a in (7.25, 7.5, 7.75):
        for grid, step in ((.175, .35), (.125, .175), (.10, .125)):
            yield "peak_resolution", a, (grid, step, *BASE[2:])
    for a in SMALL_PEAK_NEIGHBORS:
        yield "small_peak_neighbor", a, BASE
    for a in (.5, .75, 1, 1.5, 1.75, 2, 2.25):
        yield "small_peak_grid", a, (.2, *BASE[1:])
    for a in (.75, 1.75, 2):
        yield "small_peak_step", a, (BASE[0], .175, *BASE[2:])
    for a in FIXTURES:
        for axis, values in (
            (0, (.30, .20, .175, .15, .125, .10, .0875)),
            (1, (1, .5, .25, .175, .125)),
            (2, (30, 36)),
            (3, (1, 3)),
            (4, ("BC_FTBC",)),
            (5, (.25, .5, .75)),
        ):
            for value in values:
                config = list(BASE)
                config[axis] = value
                yield "control_" + str(axis), a, tuple(config)
        for grid, step in ((.125, .175), (.10, .125), (.0875, .125)):
            if a != 7.5 or (grid, step) == (.0875, .125):
                yield "fine_grid_and_step", a, (grid, step, *BASE[2:])


def tag(a, config):
    g, z, pad, order, bc, shift = config
    stem = f"a{a:.9g}_g{g:g}_z{z:g}_p{pad:g}_pa{order}"
    return stem if (bc, shift) == BASE[4:] else f"{stem}_{bc}_s{shift:g}"


def design_for(a, config, pair):
    g, z, pad, order, bc, shift = config
    design = normal_width(bpm_cross(a, g, z, pad, pair, 0, order > 1), a)
    design = symbols(remove_phase(design), {
        "pade_order": order, "pade_order_denominator": order if order > 1 else 0,
    })
    if bc != BASE[4:]:
        design = symbols(design, {"bc_type": bc})
    if shift:
        design = symbols(design, {"boundary_min": -26-pad+g*shift,
                                  "boundary_max": 26+pad+g*shift,
                                  "boundary_min_y": -pad+g*shift,
                                  "boundary_max_y": pad+g*shift})
    return design


class PerformanceInfo(ctypes.Structure):
    _fields_ = [("cb", ctypes.c_ulong)] + [
        (name, ctypes.c_size_t) for name in (
            "commit_total", "commit_limit", "commit_peak", "physical_total", "physical_available",
            "system_cache", "kernel_total", "kernel_paged", "kernel_nonpaged", "page_size",
        )
    ] + [(name, ctypes.c_ulong) for name in ("handles", "processes", "threads")]


def resources():
    info = PerformanceInfo()
    if not ctypes.windll.psapi.GetPerformanceInfo(ctypes.byref(info), ctypes.sizeof(info)):
        raise ctypes.WinError()
    return {"available_bytes": info.physical_available * info.page_size,
            "commit_available_bytes": (info.commit_limit-info.commit_total)*info.page_size,
            "cpu_percent": psutil.cpu_percent(), "disk_free_bytes": shutil.disk_usage(ROOT).free,
            "fullwave_processes": sum((p.info["name"] or "").lower() in ("fullwave.exe", "fwmpirun.exe")
                                      for p in psutil.process_iter(["name"]))}


def find_evidence(base, parameters, history):
    if not base.is_dir():
        return None
    for status in base.glob("*/success.json") if history else (base / "success.json",):
        if not status.is_file():
            continue
        try:
            saved = json.loads(status.read_text(encoding="utf-8"))
            attempt = status.parent / saved["attempt"]
            execution = json.loads((attempt / "execution.json").read_text(encoding="utf-8"))
            actual = execution["parameters"]
            hashes = saved["output_sha256"]
            if (all(actual.get(k) == v for k, v in parameters.items())
                    and execution["success"] and "out.mon" in hashes
                    and digest(attempt / "design.ind") == parameters["input_sha256"]
                    and all((attempt / name).is_file() and digest(attempt / name) == hashes[name]
                            for name in ("out.mon",))
                    and (attempt / "log.txt").is_file()):
                monitor_data(attempt)
                return attempt
        except (OSError, KeyError, ValueError):
            continue
    return None


def monitor_data(attempt):
    with (attempt / "out.mon").open() as stream:
        labels = [stream.readline().split(":", 1)[-1].split() for _ in range(5)]
        data = np.loadtxt(stream, ndmin=2)
    if (labels[1] != ["1", "0", "1", "1", "2", "2", "2"] or data.shape[1] != 8
            or len(data) < 3 or not np.isfinite(data).all() or not (np.diff(data[:, 0]) > 0).all()
            or not math.isclose(data[0, 0], 0, abs_tol=1e-8)
            or not 0.9 < data[0, 1] < 1.1):
        raise ValueError("invalid monitor shape, paths, or incident power")
    return data


def non_fullwave_affinity():
    visible = set(psutil.Process().cpu_affinity())
    reserved = set()
    for process in psutil.process_iter(["name"]):
        if (process.info["name"] or "").lower() not in ("fullwave.exe", "fwmpirun.exe"):
            continue
        try:
            reserved.update(process.cpu_affinity())
        except (psutil.AccessDenied, psutil.NoSuchProcess):
            continue
    if reserved and visible - reserved:
        return sorted(visible - reserved)
    return sorted(visible)


def launch(exe, attempt, initial, timeout, idle_retry=False):
    job = win32job.CreateJobObject(None, "")
    try:
        limits = win32job.QueryInformationJobObject(job, win32job.JobObjectExtendedLimitInformation)
        allowed = non_fullwave_affinity()
        limits["BasicLimitInformation"].update(
            LimitFlags=win32job.JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
            | win32job.JOB_OBJECT_LIMIT_PRIORITY_CLASS | win32job.JOB_OBJECT_LIMIT_AFFINITY,
            Affinity=sum(1 << core for core in allowed),
            PriorityClass=subprocess.IDLE_PRIORITY_CLASS,
        )
        win32job.SetInformationJobObject(job, win32job.JobObjectExtendedLimitInformation, limits)
        args = [str(exe), "-hide", "design.ind", "prefix=out", "wait=0"]
        args.extend(f"{key}={value}" for key, value in OPTIONS.items())
        env = os.environ.copy()
        env["PATH"] = str(exe.parent) + os.pathsep + env.get("PATH", "")
        for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            env[var] = "2"
        started = time.monotonic()
        samples = [initial]
        failure = None
        peak_rss = 0
        pressure = 0
        with (attempt / "stdout.log").open("wb") as stdout, (attempt / "stderr.log").open("wb") as stderr:
            with subprocess.Popen(args, cwd=attempt, env=env, stdout=stdout, stderr=stderr,
                                  creationflags=0x4 | subprocess.IDLE_PRIORITY_CLASS) as process:
                try:
                    handle = win32api.OpenProcess(0x1F0FFF, False, process.pid)
                    try:
                        win32job.AssignProcessToJobObject(job, handle)
                        resume = ctypes.windll.ntdll.NtResumeProcess
                        resume.argtypes = [ctypes.c_void_p]
                        if resume(int(handle)):
                            raise OSError("Cannot resume idle-priority BeamPROP")
                    finally:
                        handle.Close()
                    observed = psutil.Process(process.pid)
                    next_sample = 0
                    while process.poll() is None:
                        elapsed = time.monotonic() - started
                        try:
                            memory = observed.memory_info()
                            peak_rss = max(peak_rss, memory.peak_wset)
                        except psutil.NoSuchProcess:
                            pass
                        if elapsed >= next_sample:
                            sample = resources()
                            sample["elapsed_s"] = round(elapsed, 2)
                            samples.append(sample)
                            next_sample = elapsed + 2
                            if idle_retry and sample["fullwave_processes"]:
                                write_json(attempt / "resource_trace.json", samples)
                                failure = "P0 resumed during idle-host retry"
                                win32job.TerminateJobObject(job, 1)
                                break
                            commit_floor = 1.5*GIB if idle_retry else 2.5*GIB
                            low = (sample["available_bytes"] < 2.35*GIB
                                   or sample["commit_available_bytes"] < commit_floor)
                            pressure = pressure + 1 if low else 0
                            write_json(attempt / "resource_trace.json", samples)
                        if (ROOT / "PAUSED").exists() or pressure >= 5 or elapsed > timeout:
                            failure = ("operator pause" if (ROOT / "PAUSED").exists() else
                                       "P0 host resource reserve" if pressure >= 5 else "timeout")
                            win32job.TerminateJobObject(job, 1)
                            break
                        time.sleep(.20)
                    exit_code = process.wait()
                finally:
                    if process.poll() is None:
                        process.kill()
        counts = win32job.QueryInformationJobObject(job, win32job.JobObjectBasicAccountingInformation)
        limits = win32job.QueryInformationJobObject(job, win32job.JobObjectExtendedLimitInformation)
        return {"priority": "idle", "logical_cpu_affinity": allowed, "return_code": exit_code, "wall_s": round(time.monotonic()-started, 3),
                "cpu_s": (counts["TotalUserTime"] + counts["TotalKernelTime"]) / 10**7,
                "peak_working_set_bytes": peak_rss, "peak_job_commit_bytes": limits["PeakJobMemoryUsed"],
                "failure": failure}
    finally:
        job.Close()


def run_member(exe, source_inputs, input_hashes, solver_hash, a, config, pair, allow_launch):
    if not allow_launch:
        return _run_member(exe, source_inputs, input_hashes, solver_hash, a, config, pair, False)
    lock_dir = ROOT / "native_local" / "case_locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    name = tag(a, config) + ("_pair" if pair else "_control")
    with (lock_dir / f"{name}.lock").open("a+b") as lock:
        if lock.tell() == 0:
            lock.write(b"0")
            lock.flush()
        lock.seek(0)
        try:
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            print(f"DEFER {name}: another P2 worker holds the case lock", flush=True)
            return "already_running", None
        try:
            return _run_member(exe, source_inputs, input_hashes, solver_hash, a, config, pair, True)
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)


def _run_member(exe, source_inputs, input_hashes, solver_hash, a, config, pair, allow_launch):
    name = tag(a, config) + ("_pair" if pair else "_control")
    design = design_for(a, config, pair)
    parameters = {"input_sha256": hashlib.sha256(design).hexdigest(), "solver_sha256": solver_hash,
                  "auxiliary_sha256": input_hashes, "options": OPTIONS}
    destination = ROOT / "native_local" / name
    cache = find_evidence(destination, parameters, False)
    if cache:
        return "new_native", cache
    history = find_evidence(PHASE3 / "05_crossing_database" / name, parameters, True)
    if history:
        return "phase3_native", history
    if not allow_launch:
        return "pending", None
    if (ROOT / "PAUSED").exists():
        return "paused", None
    psutil.cpu_percent(interval=1)
    initial = resources()
    initial["cpu_percent"] = psutil.cpu_percent(interval=1)
    g, _, pad, _, _, _ = config
    cells = (52 + 2*pad) * (2*pad) / g**2
    estimated_working_bytes = 45 * 2**20 * cells / (100*48/.25**2)
    physical_reserve = max(2.75*GIB, 2.4*GIB + estimated_working_bytes)
    idle_retry = os.environ.get("P2_IDLE_HOST_RETRY") == "1" and not initial["fullwave_processes"]
    if idle_retry:
        # This optional single-case retry is reserved for a host with no active FullWAVE.
        # The observed native peak commit of this configuration is below 0.08 GiB.
        samples = [initial]
        for _ in range(4):
            time.sleep(6)
            samples.append(resources())
        idle_retry = all(not sample["fullwave_processes"]
                         and sample["available_bytes"] >= 3.5*GIB
                         and sample["commit_available_bytes"] >= 1.75*GIB
                         for sample in samples)
        initial = samples[-1]
    commit_reserve = max(1.75*GIB, 5*estimated_working_bytes) if idle_retry else 3.5*GIB
    if (initial["available_bytes"] < physical_reserve or initial["commit_available_bytes"] < commit_reserve
            or initial["cpu_percent"] >= 75 or initial["disk_free_bytes"] < 10*GIB):
        write_json(ROOT / "dispatch_status.json", {"status": "resource_deferred", "resources": initial,
                                                   "case": name, "utc": time.time()})
        return "resource_deferred", None
    if (ROOT / "PAUSED").exists():
        return "paused", None
    attempt = destination / f"attempt-{time.time_ns()}"
    attempt.mkdir(parents=True)
    (attempt / "design.ind").write_bytes(design)
    for filename, value in source_inputs.items():
        (attempt / filename).write_bytes(value)
    print(f"START {name}", flush=True)
    meta = {"parameters": parameters, "initial_resources": initial, "status": "running",
            "estimated_working_bytes": round(estimated_working_bytes), "idle_host_retry": idle_retry}
    write_json(attempt / "execution.json", meta)
    try:
        meta.update(launch(exe, attempt, initial, 5400, idle_retry=idle_retry))
    except (OSError, RuntimeError) as exc:
        meta["failure"] = type(exc).__name__
    logs = "\n".join((attempt / log).read_text(errors="replace") for log in
                     ("log.txt", "stdout.log", "stderr.log") if (attempt / log).is_file())
    if re.search(r"(?i)license checkout failed|cannot (?:find|check out) .*licen|licensed number of users", logs):
        meta["failure"] = "license unavailable"
    elif re.search(r"(?im)\berror:|\bfatal\b", logs):
        meta["failure"] = "solver error"
    try:
        data = monitor_data(attempt)
        length = 52/math.tan(math.radians(a))
        if data[-1, 0] < length - OPTIONS["monitor_step_size"] - config[1]:
            raise ValueError("incomplete propagation")
    except (OSError, ValueError):
        meta["failure"] = meta.get("failure") or "invalid or incomplete monitor"
    meta["success"] = meta.get("return_code") == 0 and not meta.get("failure") and (
        "Actual Computation Time" in logs)
    meta["status"] = "success" if meta["success"] else "failed"
    write_json(attempt / "execution.json", meta)
    print(f"{meta['status'].upper()} {name} {meta.get('wall_s')}s {meta.get('failure')}", flush=True)
    if meta["success"]:
        write_json(destination / "success.json", {"attempt": attempt.name, "output_sha256": {
            path.name: digest(path) for path in attempt.glob("out*") if path.is_file()
        }})
        return "new_native", attempt
    return meta.get("failure") or "failed", None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rsoft-root", type=Path, required=True)
    parser.add_argument("--inventory", action="store_true")
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    exe = args.rsoft_root / "bin" / "bsimw32.exe"
    solver_hash = digest(exe)
    source_inputs = basis()
    input_hashes = {name: hashlib.sha256(value).hexdigest() for name, value in source_inputs.items()}
    # Windows releases this advisory lock even when a runner is interrupted.
    with (ROOT / "queue.lock").open("a+b") as lock:
        if lock.tell() == 0:
            lock.write(b"0")
            lock.flush()
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        try:
            if args.pilot:
                status, _ = run_member(exe, source_inputs, input_hashes, solver_hash, 39, BASE, False, True)
                return 0 if status in ("new_native", "phase3_native") else 1
            from reduce_p2 import process_queue
            return process_queue(exe, source_inputs, input_hashes, solver_hash, args.inventory)
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)


if __name__ == "__main__":
    sys.exit(main())
