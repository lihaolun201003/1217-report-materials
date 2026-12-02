"""Phase 5 F native BeamPROP holdout and symmetric-boundary controls."""
import argparse
import csv
import hashlib
import json
import math
import msvcrt
import os
import re
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import psutil

ROOT = Path(__file__).resolve().parent
PHASE = ROOT.parent
sys.path.insert(0, str(PHASE / "E_mode_evolution"))
import native_e as e

e.ROOT = ROOT
e.SIGNAL = ROOT / "scheduler.signal"
HOLDOUT = 190
CONFIGS = {
    "base": (.25, .5, 24),
    "fine": (.175, .5, 30),
}


def assignments(text, key):
    return re.findall(rf"(?m)^[ \t]*{re.escape(key)} = ([^\n]+)", text)


def settings(text, key):
    value, = assignments(text, key)
    return value


def last(text, key):
    return assignments(text, key)[-1]


def design(template, h, straight, tier):
    original = (template / "design.ind").read_text(encoding="ascii")
    setup = original.split("segment 1\n", 1)[0]
    dx, dz, pad = CONFIGS[tier]
    window = min(0, h)-pad, max(0, h)+pad, -pad, pad
    for key, value in zip(("grid_size", "grid_size_y", "step_size", "boundary_min",
                           "boundary_max", "boundary_min_y", "boundary_max_y"),
                          (dx, dx, dz, *window)):
        setup = e.replace(setup, key, value)
    theta = math.acos(1 - abs(h) / (2*e.RADIUS))
    angle = math.copysign(math.degrees(theta), h)
    span = e.RADIUS * math.sin(theta)
    s = 2*e.PORT + 2*e.RADIUS*theta
    endpoint = s if straight else 2*e.PORT+2*span
    points = [(0, 0), (0, e.PORT), (h/2, e.PORT+span),
              (h, e.PORT+2*span), (h, endpoint)]
    if straight:
        points = [(0, 0), (0, endpoint)]
    sections = []
    for i, ((x0, z0), (x1, z1)) in enumerate(zip(points, points[1:]), 1):
        seg = (f"segment {i}\n\tbegin.x = {x0:.12f}\n\tbegin.y = 0\n\tbegin.z = {z0:.12f}\n"
               f"\tend.x = {x1:.12f}\n\tend.y = 0\n\tend.z = {z1:.12f}\n")
        if not straight and i in (2,3):
            start, stop = (0, angle) if i == 2 else (angle, 0)
            seg += ("\tposition_taper = TAPER_ARC\n\tarc_type = ARC_FREE\n"
                    f"\tarc_radius = {e.RADIUS}\n\tarc_iangle = {start:.12f}\n\tarc_fangle = {stop:.12f}\n")
        sections.append(seg + "end segment\n\n")
    pathway = "pathway 1\n" + "".join(f"\t{i}\n" for i in range(1,len(points))) + "end pathway\n\n"
    monitors = "launch_field 1\n" + original.split("launch_field 1\n", 1)[1]
    return (setup+"".join(sections)+pathway+monitors).encode("ascii"), endpoint, s, window


def plan():
    source = e.template("h50_arc_a0_g0.25_z0.5_p24.0_projection_m8_t2")
    solver_hash = e.sha(e.EXE)
    basis_hashes = {name: e.sha(source/name) for name in e.BASIS}
    jobs = []
    for tier, h, shape in [("base", HOLDOUT, "arc"), ("base", HOLDOUT, "ref"),
                           ("fine", HOLDOUT, "arc"), ("fine", HOLDOUT, "ref"),
                           ("base", -HOLDOUT, "arc"), ("base", -HOLDOUT, "ref")]:
        straight = shape == "ref"
        content, endpoint, s, window = design(source, h, straight, tier)
        args = ["-hide", "design.ind", "prefix=out", "wait=0", "monitor_step_size=2", "num_threads=2"]
        key_data = dict(solver="RSoft BeamPROP 2020.03", solver_sha256=solver_hash,
                        input_sha256=hashlib.sha256(content).hexdigest(), basis_sha256=basis_hashes,
                        args=args)
        key = hashlib.sha256(json.dumps(key_data, sort_keys=True).encode()).hexdigest()
        name = f"{tier}_{'plus' if h>0 else 'minus'}_{shape}"
        meta = dict(key_data, source=str(source.relative_to(e.ORIGINAL)),
                    endpoint_z_um=endpoint, length_um=s, height_um=h, radius_um=e.RADIUS,
                    straight=straight, launch=0, tier=tier, window_um=window, pml=None)
        jobs.append((name,key,meta,content,source))
    return jobs


def log(filename, *values):
    with (PHASE / filename).open("a", newline="", encoding="utf-8") as stream:
        csv.writer(stream).writerow((e.utc(), "F", *values))
        stream.flush()
        os.fsync(stream.fileno())


e.log = log


def checkpoint(status, results, **extra):
    path = PHASE/"checkpoint.json"
    full = e.read(path)
    full["task_F"] = dict(status=status, step=extra.pop("step", "native_holdout"),
                          updated_utc=e.utc(), results=results, v2_admitted_new_rows=0, **extra)
    e.save(path, full)


def run():
    results = []
    if any(p.info["name"] and p.info["name"].lower() in {"bsimw32.exe","fullwave.exe","fsimw32.exe"}
           for p in psutil.process_iter(["name"])):
        raise RuntimeError("A native solver session is already active")
    lock = PHASE/".phase5_queue.lock"
    with lock.open("a+b") as handle:
        if not handle.tell():
            handle.write(b"\0")
            handle.flush()
        handle.seek(0)
        msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        state = "incomplete"
        detail = ""
        try:
            import audit_f
            jobs = plan()
            e.save(ROOT/"native_plan.json", {j[0]: dict(j[2], key=j[1]) for j in jobs})
            checkpoint("running", results, scheduler_pid=os.getpid())
            audit_f.run()
            i = 0
            with ThreadPoolExecutor(max_workers=2) as pool:
                while i < len(jobs) and not e.request():
                    cpu = psutil.cpu_percent(1)
                    memory = psutil.virtual_memory().available
                    disk = shutil.disk_usage(ROOT).free
                    if memory < 3*e.GIB or disk < 3*e.GIB or cpu >= 85:
                        detail = f"resource_deferred cpu={cpu} available_bytes={memory} free_bytes={disk}"
                        break
                    healthy = (i and results[-1]["state"] in ("completed","cached")
                               and memory >= 5*e.GIB and cpu < 65 and
                               (not e.SAMPLES or np.mean([x[0] for x in e.SAMPLES[-8:]]) < 88))
                    batch = jobs[i:i+(2 if healthy else 1)]
                    i += len(batch)
                    for task in as_completed(pool.submit(e.execute, job) for job in batch):
                        results.append(task.result())
                        checkpoint("running", results, scheduler_pid=os.getpid(),
                                   solver_processes=list(e.ACTIVE.values()))
                    audit_f.run()
                    if any(r["state"] in {"license","resource_guard","resource_deferred","stopped"}
                           for r in results):
                        break
            state = e.request() or ("finished" if len(results)==len(jobs) and all(
                r["state"] in {"completed","cached"} for r in results) else "incomplete")
        except BaseException as exc:
            detail = str(exc)
            raise
        finally:
            samples = e.SAMPLES
            measured = dict(peak_concurrency=e.PEAK, n_samples=len(samples),
                            cpu_peak=max((x[0] for x in samples),default=None),
                            cpu_mean=float(np.mean([x[0] for x in samples])) if samples else None,
                            mem_min_bytes=min((x[1] for x in samples),default=None),
                            disk_min_bytes=min((x[2] for x in samples),default=None),
                            rss_peak_bytes=max((x[4] for x in samples),default=None))
            info = dict(scheduler_pid=None, solver_processes=list(e.ACTIVE.values()),
                        measured=measured, detail=detail)
            e.save(ROOT/"native_queue_summary.json", dict(status=state, results=results, **info))
            checkpoint(state, results, **info)
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)


if __name__ == "__main__":
    sys.modules["queue_f"] = sys.modules[__name__]
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=("run","resume","pause","stop","status"))
    op = parser.parse_args().operation
    if op == "status":
        print(json.dumps(e.read(PHASE/"checkpoint.json").get("task_F",{}), indent=2))
    elif op in {"pause","stop"}:
        e.SIGNAL.write_text(op, encoding="ascii")
    else:
        if op == "resume":
            e.SIGNAL.unlink(missing_ok=True)
        run()
