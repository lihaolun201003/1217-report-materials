"""Foreground Phase 5 N queue. Uses the existing Windows byte lock."""
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import csv
import json
import msvcrt
import os
import platform
import statistics
import sys
import threading
from time import perf_counter

import numpy as np
import psutil

from board_topology import OUT, PHASE, SCHEMES, SOURCES, build_layout, partition
from verify_cases import run as run_cases
from verify_n import (EXTRA_SOURCES, NATIVE_FILES, NATIVE_ROOT, board_rows, csv_write, load,
                      publish_arrays, sha, source_eligibility, verify_layouts, write_json,
                      _local_comparisons)

STATE = OUT / "checkpoint.json"
CONTROL = OUT / "control.json"
ROOT_LOCK = PHASE / ".phase5_queue.lock"
EXECUTION = OUT / "execution_index.csv"
SOURCE_COMMIT = "922eb87d3aa174afe2ff72b4132c88d77dbf3cf3"
SOLVERS = {"fwmpirun.exe","fdtd.exe","fdtdw32.exe","fullwave.exe",
           "bsimw32.exe","bsim.exe","femsim.exe","femsimw32.exe"}


def utc():
    return datetime.now(timezone.utc).isoformat()


def native_processes():
    return [p.info["pid"] for p in psutil.process_iter(["name","pid"])
            if (p.info["name"] or "").lower() in SOLVERS]


def explorer():
    # Process status is an availability sample. No UI input or timing probe.
    return [p.info["status"] for p in psutil.process_iter(["name","status"])
            if (p.info["name"] or "").lower() == "explorer.exe"]


@contextmanager
def queue_lock():
    with ROOT_LOCK.open("r+b") as f:
        f.seek(0)
        msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        try:
            yield
        finally:
            f.seek(0)
            msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)


def append_log(job,status,key,attempt=0,detail=""):
    new = not EXECUTION.exists()
    with EXECUTION.open("a",encoding="utf-8",newline="") as stream:
        writer = csv.writer(stream)
        if new:
            writer.writerow(("utc","stage","task","status","input_key","attempt","detail"))
        writer.writerow((utc(),"N",job,status,key,attempt,detail))


class Monitor:
    def __init__(self):
        self.job = "initialization"
        self.samples = []
        self.stop = threading.Event()
        self.thread = threading.Thread(target=self.sample, name="N-resource-monitor")

    def sample(self):
        psutil.cpu_percent()
        process = psutil.Process()
        with (OUT/"resource_usage.csv").open("a",encoding="utf-8",newline="") as stream:
            writer = csv.writer(stream)
            if stream.tell() == 0:
                writer.writerow(("utc","phase","job","executor_pid","cpu_percent",
                                 "available_bytes","parent_and_children_rss_bytes","disk_free_bytes",
                                 "worker_processes","native_solver_count","explorer_process_status"))
            while not self.stop.wait(.5):
                children = process.children(recursive=True)
                rss = process.memory_info().rss
                for child in children:
                    try:
                        rss += child.memory_info().rss
                    except (psutil.NoSuchProcess,psutil.AccessDenied):
                        continue
                row = (utc(),"N",self.job,process.pid,psutil.cpu_percent(),
                       psutil.virtual_memory().available,rss,psutil.disk_usage(str(OUT.anchor)).free,
                       len(children),len(native_processes()),"|".join(explorer()))
                self.samples.append(row)
                writer.writerow(row)
                stream.flush()

    def __enter__(self):
        self.thread.start()
        return self

    def __exit__(self,*_):
        self.stop.set()
        self.thread.join()

    def summary(self):
        rows = self.samples
        return {"interval_seconds":.5,"samples":len(rows),"logical_processors":psutil.cpu_count(),
                "cpu_mean_percent":statistics.mean(r[4] for r in rows) if rows else None,
                "cpu_peak_percent":max((r[4] for r in rows),default=0),
                "samples_ge_80_percent":sum(r[4]>=80 for r in rows),
                "minimum_available_ram_bytes":min((r[5] for r in rows),default=None),
                "peak_combined_rss_bytes":max((r[6] for r in rows),default=0),
                "minimum_disk_free_bytes":min((r[7] for r in rows),default=None),
                "max_sampled_worker_processes":max((r[8] for r in rows),default=0),
                "max_sampled_native_solvers":max((r[9] for r in rows),default=0),
                "explorer_states":sorted({r[10] for r in rows}),
                "desktop_interaction_timing":"not_measured",
                "RSoft_launches":0,"RSoft_license_requests":0}


def check_control():
    if CONTROL.exists():
        request = load(CONTROL)["action"]
        if request in {"pause","stop"}:
            raise InterruptedError(request)


def set_control(action):
    write_json(CONTROL,{"action":action,"updated_utc":utc()})


def state_write(state):
    state["updated_utc"] = utc()
    write_json(STATE,state)


def manifests():
    parents = {rel:sha(PHASE/rel) for rel in (*SOURCES.values(),*EXTRA_SOURCES)}
    frozen = load(PHASE/"M_single_channel_budget/source_manifest.json")["sha256"]
    for rel,digest in parents.items():
        if rel in frozen:
            assert frozen[rel] == digest, rel
    native = {rel:sha(NATIVE_ROOT/rel) for rel in NATIVE_FILES}
    code = {p.name:sha(p) for p in sorted(OUT.glob("*.py"))}
    payload = {"schema":"phase5_N_sources/1.0","source_commit":SOURCE_COMMIT,
               "phase5_derived_sha256":parents,"native_root":str(NATIVE_ROOT),
               "native_read_only_sha256":native,"code_sha256":code,
               "software":{"python":platform.python_version(),"numpy":np.__version__,
                           "psutil":psutil.__version__,"RSoft_evidence_version":"2020.03"}}
    payload["input_key"] = sha256(json.dumps(payload,sort_keys=True).encode()).hexdigest()
    return payload


def concurrency_probe(state, shards, monitor, key):
    directory = OUT / "shards" / "probe"
    directory.mkdir(exist_ok=True)
    selected = ("512_E2","512_E3")
    elapsed = {}
    details = {}
    for workers in (1,2):
        check_control()
        monitor.job = f"worker_probe_{workers}"
        started = perf_counter()
        if workers == 1:
            details[workers] = [build_layout(name,shards[name],directory) for name in selected]
        else:
            with ProcessPoolExecutor(max_workers=2) as pool:
                jobs = [pool.submit(build_layout,name,shards[name],directory) for name in selected]
                details[workers] = [job.result() for job in jobs]
        elapsed[workers] = perf_counter()-started
        append_log(f"worker_probe_{workers}","completed",key,1,f"{elapsed[workers]:.6f}s")
    assert [x["counts"] for x in details[1]] == [x["counts"] for x in details[2]]
    probe_samples = [r for r in monitor.samples if r[2]=="worker_probe_2"]
    ram = min((r[5] for r in probe_samples),default=psutil.virtual_memory().available)
    cpu = max((r[4] for r in probe_samples),default=0)
    n = 2 if elapsed[1]/elapsed[2] >= 1.15 and ram >= 2**31 and cpu < 85 and not native_processes() else 1
    probe = {"layouts":selected,"serial_seconds":elapsed[1],"parallel_seconds":elapsed[2],
             "speedup":elapsed[1]/elapsed[2],"selected_workers":n,
             "parallel_minimum_available_bytes":ram,"parallel_peak_overall_cpu_percent":cpu,
             "serial_case_seconds":[r["seconds"] for r in details[1]],
             "parallel_case_seconds":[r["seconds"] for r in details[2]]}
    write_json(OUT/"concurrency_probe.json",probe)
    state["concurrency_probe"] = probe
    state_write(state)
    return n


def layout_jobs(state, inputs, output, monitor, key, selected_workers):
    pending = []
    for scheme in SCHEMES:
        item = state["layouts"].get(scheme,{})
        target = output / (scheme+".npz")
        if item.get("sha256") and target.exists() and sha(target)==item["sha256"]:
            append_log(scheme,"verified_cache_hit",key,item["attempt"])
            continue
        pending.append(scheme)
    while pending:
        check_control()
        monitor.job = "layout_topology"
        current = 2 if selected_workers == 2 and psutil.virtual_memory().available >= 2**31 and not native_processes() else 1
        batch, pending = pending[:current], pending[current:]
        for scheme in batch:
            item = state["layouts"].get(scheme,{})
            attempt = item.get("attempt",0)+1
            if attempt > 2:
                raise RuntimeError(f"retry limit exceeded: {scheme}")
            state["layouts"][scheme] = {"attempt":attempt, "status":"running"}
            append_log(scheme,"running",key,attempt)
        state_write(state)
        with ProcessPoolExecutor(max_workers=current) if current > 1 else _Inline() as pool:
            jobs = {scheme:pool.submit(build_layout,scheme,inputs[scheme],output) for scheme in batch}
            for scheme, future in jobs.items():
                attempt = state["layouts"][scheme]["attempt"]
                try:
                    result = future.result()
                except Exception as error:
                    state["layouts"][scheme].update(status="failed",error=repr(error))
                    append_log(scheme,"failed",key,attempt,repr(error))
                    if attempt < 2:
                        pending.append(scheme)
                else:
                    state["layouts"][scheme].update(result,status="complete",sha256=sha(output/(scheme+".npz")))
                    append_log(scheme,"verified_output",key,attempt,f"{result['seconds']:.6f}s")
                state_write(state)
    if any(r["status"] != "complete" for r in state["layouts"].values()):
        raise RuntimeError("layout build failed after the retry limit")


class _Inline:
    def __enter__(self):
        return self

    def __exit__(self,*_):
        return None

    def submit(self,callback,*args):
        from concurrent.futures import Future
        future = Future()
        try:
            future.set_result(callback(*args))
        except Exception as error:
            future.set_exception(error)
        return future


def execute():
    with queue_lock():
        available = psutil.virtual_memory().available
        if native_processes() or available < 2**30:
            raise RuntimeError("native solver active or insufficient memory for N")
        started = perf_counter()
        state = None
        with Monitor() as monitor:
            try:
                source = manifests()
                key = source["input_key"]
                write_json(OUT/"source_manifest.json",source)
                state = load(STATE) if STATE.exists() else {}
                if state.get("input_key") != key:
                    state = {"stage":"N","input_key":key,"layouts":{},"O_started":False}
                state.update(status="running", executor_pid=os.getpid(), native_pids=[])
                state_write(state)
                append_log("N","started",key)
                check_control()
                root = OUT/"shards"
                in_dir, out_dir = root/"inputs",root/"layouts"
                in_dir.mkdir(parents=True,exist_ok=True)
                out_dir.mkdir(exist_ok=True)
                inputs = {s:in_dir/(s+".jsonl.gz") for s in SCHEMES}
                monitor.job = "source_partition"
                if not all(p.exists() and sha(p)==state.get("input_shard_sha256",{}).get(s)
                           for s,p in inputs.items()):
                    inputs = partition(in_dir)
                    state["input_shard_sha256"] = {s:sha(path) for s,path in inputs.items()}
                    state_write(state)
                    append_log("source_partition","verified_output",key,1)
                selected = (state["concurrency_probe"]["selected_workers"] if "concurrency_probe" in state
                            else concurrency_probe(state,inputs,monitor,key))
                layout_jobs(state,inputs,out_dir,monitor,key,selected)
                check_control()
                monitor.job = "independent_validation"
                cases = OUT/"network_validation_cases"
                cases.mkdir(exist_ok=True)
                test_results = run_cases(cases)
                verification = verify_layouts(state["layouts"],out_dir)
                verification["symbolic_and_numerical_cases"] = len(test_results)
                verification["qualification"] = source_eligibility()
                verification["local_comparisons"] = _local_comparisons(cases)
                monitor.job = "assemble_public_outputs"
                publish_arrays(out_dir,OUT)
                csv_write(OUT/"board_multistage_crosstalk.csv",board_rows())
                verification["status"] = "accepted_partial_topology_and_algorithm_only"
                verification["input_key"] = key
                write_json(OUT/"N_verification.json",verification)
                append_log("verification","passed",key,1)
                state["status"] = "verified_outputs"
            except InterruptedError as error:
                if state:
                    state["status"] = "paused" if str(error) == "pause" else "stopped"
                    append_log("N",state["status"],state["input_key"])
                return
            except Exception as error:
                if state:
                    state["status"] = "failed"
                    state["last_error"] = repr(error)
                    append_log("N","failed",state["input_key"],detail=repr(error))
                raise
            finally:
                if state:
                    state["executor_pid"] = None
                    state["native_pids"] = native_processes()
                    state_write(state)
        resources = monitor.summary()
        resources["foreground_seconds"] = perf_counter()-started
        write_json(OUT/"resource_summary.json",resources)
        append_log("N","executor_returning",key)


def status():
    state = load(STATE) if STATE.exists() else {"status":"new"}
    lock = "free"
    try:
        with queue_lock():
            pass
    except OSError:
        lock = "held"
    print(json.dumps({"stage":"N","status":state["status"],"recorded_executor_pid":state.get("executor_pid"),
                      "current_native_pids":native_processes(),"global_queue_lock":lock,
                      "O_started":False,"selected_workers":state.get("concurrency_probe",{}).get("selected_workers")},
                     ensure_ascii=False))


if __name__ == "__main__":
    verb = sys.argv[1] if len(sys.argv)>1 else "run"
    if verb=="status":
        status()
    elif verb in {"pause","stop"}:
        set_control(verb)
    elif verb in {"run","resume"}:
        if verb=="resume":
            set_control("run")
        execute()
    else:
        raise SystemExit(f"unknown N action: {verb}")
