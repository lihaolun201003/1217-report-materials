"""Run the K-only resumable native queue and preserve individual attempts."""
import argparse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import msvcrt
import os
from pathlib import Path
import re
import subprocess
import threading
import time

import numpy as np
import psutil

from build_k import ROOT, PHASE, BATCHES, EXE, case_input, digest, jobs, read
from queue_g import append, now, processes, save
from summarize import monitors

SIGNAL = ROOT / "scheduler.signal"
STATE = ROOT / "native_queue_summary.json"
RESOURCE = ROOT / "native_resource_usage.csv"
ARGS = ["-hide", "design.ind", "prefix=out", "wait=0", "monitor_step_size=2", "num_threads=2"]
NATIVE_OUTPUTS = ("out.mon", "out.fld", "log.txt")
GIB = 2**30
IO_LOCK = threading.Lock()


def signal():
    return SIGNAL.read_text(encoding="ascii").strip() if SIGNAL.exists() else ""


def log_resource(job, pid, cpu, available, rss, size, disk):
    with IO_LOCK:
        row = (now(), job, pid, cpu, available, rss, size)
        append(RESOURCE, (*row, disk))
        append(PHASE/"resource_usage.csv", (row[0], "K", *row[1:]))


def valid_cache(folder, key):
    for mark in sorted(folder.glob("attempt-*/result.json"), reverse=True):
        data = read(mark)
        if data.get("success") and data.get("input_key") == key and all(
            (mark.parent / f).is_file() and digest(mark.parent / f) == h
            for f,h in data["checksums"].items()
        ):
            return mark.parent


def solve(job, deck, meta, fields, sources, exe_sha, affinity, threads):
    if deck is None:
        return dict(status="geometry_withheld", detail=meta["reason"])
    arguments = [*ARGS[:-1], f"num_threads={threads}"]
    identity = dict(version="2020.03", executable_sha256=exe_sha, arguments=arguments,
                    deck_sha256=hashlib.sha256(deck).hexdigest(),
                    basis_sha256={n:hashlib.sha256(data).hexdigest() for n,data in fields.items()})
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    folder = ROOT / "native" / job / key[:16]
    for cached in [folder, *(p for p in (ROOT/"native").glob(f"*/{key[:16]}") if p!=folder)]:
        match = valid_cache(cached, key)
        if match:
            return dict(status="cache_hit", path=match.relative_to(ROOT).as_posix(), input_key=key)
    if len(list(folder.glob("attempt-*"))) >= 2:
        return dict(status="retry_budget_exhausted", input_key=key, detail="two preserved attempts")

    raw = folder / f"attempt-{time.time_ns()}"
    raw.mkdir(parents=True)
    path = raw.relative_to(ROOT).as_posix()
    (raw / "design.ind").write_bytes(deck)
    for n,content in fields.items():
        (raw/n).write_bytes(content)
    save(raw/"case.json", dict(meta, **identity, input_key=key, basis_sources=sources))
    with IO_LOCK:
        append(PHASE/"execution_index.csv", (now(),"K",job,"started",key,raw.name,path))

    proc = None
    issue = None
    peak_process_threads = 0
    last_process_cpu_seconds = None
    began = time.monotonic()
    env = dict(os.environ, PATH=str(EXE.parent) + os.pathsep + os.environ.get("PATH", ""))
    try:
        with (raw/"stdout.log").open("wb") as stdout, (raw/"stderr.log").open("wb") as stderr:
            proc = subprocess.Popen([str(EXE), *arguments], cwd=raw, env=env, stdout=stdout,
                                    stderr=stderr, creationflags=subprocess.CREATE_NO_WINDOW)
            child = psutil.Process(proc.pid)
            if affinity:
                child.cpu_affinity(affinity)
            save(raw/"process.json", dict(pid=proc.pid, create_time=child.create_time(),
                                         worker_cpu_affinity=child.cpu_affinity(), startup_threads=child.num_threads()))
            while proc.poll() is None:
                cpu = psutil.cpu_percent(interval=.85)
                available = psutil.virtual_memory().available
                free = psutil.disk_usage(ROOT.anchor).free
                try:
                    rss = child.memory_info().rss
                    peak_process_threads = max(peak_process_threads, child.num_threads())
                    cpu_times = child.cpu_times()
                    last_process_cpu_seconds = cpu_times.user + cpu_times.system
                except psutil.NoSuchProcess:
                    rss = 0
                log_resource(job, proc.pid, cpu, available, rss,
                             sum(p.stat().st_size for p in raw.glob("out*")), free)
                if signal() == "stop" or available < 1.25*GIB or free < 3*GIB or time.monotonic()-began > 480:
                    issue = "stop, critical resource threshold, or 480-second attempt timeout"
                    break
    except (OSError, psutil.Error) as exc:
        issue = str(exc)
    finally:
        if proc is not None and proc.poll() is None:
            proc.terminate()
            try:
                proc.wait(timeout=8)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait(timeout=8)

    missing = [f for f in NATIVE_OUTPUTS if not (raw/f).is_file() or (raw/f).stat().st_size==0]
    errors = [line for name in ("log.txt","stdout.log","stderr.log") if (raw/name).is_file()
              for line in (raw/name).read_text(errors="replace").splitlines()
              if re.search(r"\berror:|\bfatal\b|license.*(?:fail|denied|unavailable)", line, re.I)]
    exit_code = None if proc is None else proc.returncode
    verification = None
    if exit_code == 0 and not (missing or errors or issue):
        try:
            header, arr = monitors(raw)
            if arr.shape[1]!=5 or len(arr)<5 or np.any(np.diff(arr[:,0])<=0):
                raise ValueError(f"unexpected monitor array {arr.shape}")
            end=meta["window_z_um"][1]
            if not 0 <= end-arr[-1,0]+.03 <= 2.04+meta["step_um"]:
                raise ValueError(f"monitor endpoint {arr[-1,0]:.6g} vs window endpoint {end:.6g}")
            if np.any(arr[:,1:] < -1e-12) or arr[0,4]<=0:
                raise ValueError("malformed linear power")
            if arr[0,1+meta["launch_mode"]]/arr[0,4] < .90:
                raise ValueError(f"requested launch mode {meta['launch_mode']} is not dominant at z=0")
            verification=dict(header=header,samples=len(arr),first_and_last_rows=arr[[0,-1],:].tolist())
        except (ValueError, OSError) as exc:
            issue=str(exc)
    success = verification is not None
    checksums = {f.name:digest(f) for f in raw.iterdir() if f.is_file() and f.name!="process.json"}
    save(raw/"result.json",dict(success=success, input_key=key, exit_code=exit_code, seconds=time.monotonic()-began,
                               errors=errors, missing=missing, issue=issue,
                               checksums=checksums, monitor_verification=verification,
                               peak_process_threads=peak_process_threads,
                               last_process_cpu_seconds=last_process_cpu_seconds))
    result=dict(status="completed" if success else "failed", path=path, input_key=key)
    if not success:
        result["detail"]=str(issue or errors or missing or exit_code)
    return result


def dispatch(batches, width, operation, threads):
    if processes():
        raise RuntimeError("Native RSoft solver already active")
    if operation == "resume":
        SIGNAL.unlink(missing_ok=True)
    stage = PHASE/"checkpoint.json"
    previous = read(stage).get("task_K",{})
    cases = previous.get("native_cases",{})
    peak = previous.get("peak_dispatched",0)
    if not RESOURCE.is_file():
        append(RESOURCE,("utc","job","pid","host_cpu_percent","host_available_bytes",
                         "process_rss_bytes","output_bytes","disk_free_bytes"))
    fields,sources = case_input()
    exe_sha = digest(EXE)
    pending = deque(item for batch in batches for item in jobs(batch))
    save(ROOT / ("native_plan_" + "_".join(batches) + ".json"), {job:meta for job,_,meta in pending})
    available_ids = psutil.Process().cpu_affinity()
    slots = np.array_split(available_ids[:max(width, int(.75*len(available_ids)))], width)
    active = {}
    seen = {}

    def checkpoint(state):
        item = dict(status=state, batches=batches, updated_utc=now(), peak_dispatched=peak,
                    scheduler_pid=os.getpid() if state=="running" else None,
                    solver_processes=processes(), native_cases=cases, remaining=[q[0] for q in pending],
                    dispatch_limits={"target_cpu_pct":80,"min_available_gib_single":2.75,
                                     "min_available_gib_double":3.5,"min_free_disk_gib":5,"threads_per_solver":threads},
                    L_started=False)
        data=read(stage)
        data["task_K"]=item
        save(stage,data)
        save(STATE,item)

    def finish(job,result):
        cases[job]=result
        path=result.get("path","")
        with IO_LOCK:
            append(PHASE/"execution_index.csv",(now(),"K",job,result["status"],result.get("input_key",""),
                                               Path(path).name if path else "",result.get("detail",path)))
        print(json.dumps({"job":job,**result}),flush=True)
        checkpoint("running")

    state="queue_exception"
    any_finished=False
    try:
        checkpoint("running")
        psutil.cpu_percent()
        last_progress=time.monotonic()
        with ThreadPoolExecutor(max_workers=width) as pool:
            while active or (pending and not signal()):
                for future,(job,slot,deck_id) in list(active.items()):
                    if not future.done():
                        continue
                    del active[future]
                    try:
                        result=future.result()
                    except Exception as exc:
                        result=dict(status="scheduler_error",detail=f"{type(exc).__name__}: {exc}")
                    if result["status"] in ("completed","cache_hit"):
                        seen[deck_id]=result
                        any_finished = True
                    if "license" in result.get("detail","").lower():
                        SIGNAL.write_text("pause",encoding="ascii")
                    finish(job,result)
                    last_progress=time.monotonic()
                if pending and not signal() and len(active)<(width if any_finished else 1):
                    memory=psutil.virtual_memory().available
                    disk=psutil.disk_usage(ROOT.anchor).free
                    cpu=psutil.cpu_percent()
                    if memory >= (3.5 if active else 2.75)*GIB and disk >= 5*GIB and cpu < 80:
                        job,deck,meta=pending[0]
                        deck_id=hashlib.sha256(deck).hexdigest() if deck else None
                        if deck_id not in {v[2] for v in active.values()}:
                            pending.popleft()
                            if deck_id in seen:
                                finish(job,dict(seen[deck_id],status="cache_hit"))
                            else:
                                slot=next(i for i in range(width) if i not in {v[1] for v in active.values()})
                                future=pool.submit(solve,job,deck,meta,fields,sources,exe_sha,slots[slot].tolist(),threads)
                                active[future]=(job,slot,deck_id)
                                peak=max(peak,len(active))
                            last_progress=time.monotonic()
                if pending and not active and time.monotonic()-last_progress>60:
                    break
                time.sleep(.4)
        state={"stop":"operator_stopped", "pause":"paused"}.get(signal(),
                    "resource_deferred" if pending else "batch_exited")
    finally:
        checkpoint(state)
    return 0 if state=="batch_exited" else 75


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=("run","resume","pause","stop","status"))
    parser.add_argument("batches", nargs="*", metavar="BATCH")
    parser.add_argument("--width",type=int,choices=(1,2),default=2)
    parser.add_argument("--threads",type=int,choices=(2,4,8),default=2)
    args=parser.parse_args()
    if set(args.batches)-set(BATCHES) and args.batches!=["all"]:
        parser.error(f"batches must be chosen from {list(BATCHES)} or all")
    batches=list(BATCHES) if args.batches==["all"] else (args.batches or ["pilot"])
    if args.operation in ("pause","stop"):
        SIGNAL.write_text(args.operation,encoding="ascii")
        return 0
    status=args.operation=="status"
    with (PHASE/".phase5_queue.lock").open("rb" if status else "r+b") as lock:
        try:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBRLCK if status else msvcrt.LK_NBLCK,1)
        except OSError:
            if status:
                print(json.dumps(dict(shared_queue_lock_available=False,solvers=processes(),signal=signal())))
                return 0
            raise
        try:
            if status:
                state=read(STATE) if STATE.is_file() else {}
                print(json.dumps(dict(shared_queue_lock_available=True, solvers=processes(), signal=signal(),
                                      status=state.get("status"), peak_dispatched=state.get("peak_dispatched"),
                                      jobs=len(state.get("native_cases",{})))))
                return 0
            return dispatch(batches,args.width,args.operation,args.threads)
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)


if __name__=="__main__":
    raise SystemExit(main())

