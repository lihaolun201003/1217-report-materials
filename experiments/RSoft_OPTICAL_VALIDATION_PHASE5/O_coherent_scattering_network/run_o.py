"""Foreground queue for Phase 5 O. Runs reductions only."""
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from datetime import datetime, timezone
import csv
import hashlib
import json
import msvcrt
import os
from pathlib import Path
import platform
import statistics
import sys
import threading
import time

# Each worker receives a single optical reduction. Avoid oversubscribing BLAS inside it.
for variable in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import psutil
import scipy

import coherent_o as o

ROOT, PHASE = o.ROOT, o.PHASE
LOCK = PHASE / ".phase5_queue.lock"
STATE = ROOT / "checkpoint.json"
CONTROL = ROOT / "control.json"
CACHE = ROOT / "cache"
FILES = ("D_projection_audit.json","D_basis_alignment.json","K_scalar_phase_candidates.json",
         "O_local_validation.json","O_verification.json","P_Q_HANDOFF.json")
STATUS = "verified_local_coherent_candidates_full_board_withheld"
GIB = 2**30
PHASE5_HEAD = "922eb87d3aa174afe2ff72b4132c88d77dbf3cf3"


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def safe_write(path, data):
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    os.replace(temp, path)


def csv_append(path, header, row):
    with path.open("a", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        if not stream.tell():
            writer.writerow(header)
        writer.writerow(row)


def journal(job, outcome, key, attempt="", detail=""):
    header = ("utc","stage","job","status","input_key","attempt","detail")
    row = (utc(),"O",job,outcome,key,attempt,detail)
    for folder in (ROOT, PHASE):
        csv_append(folder / "execution_index.csv", header, row)
    print(*row, flush=True)


def native_processes():
    names = ("femsim", "beamprop", "fullwave", "bsimw32", "fw", "fw32", "bpm", "fem")
    return [{"pid":p.info["pid"],"name":p.info["name"]} for p in psutil.process_iter(["pid","name"])
            if Path(p.info["name"] or "unknown").stem.lower() in names]


@contextmanager
def queue_lock():
    # The global lock file persists. Availability is determined by its byte lock.
    with LOCK.open("r+b") as stream:
        stream.seek(0)
        msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        try:
            yield
        finally:
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)


class Monitor:
    def __init__(self):
        self.job = "initialization"
        self.samples = []
        self.stop = threading.Event()
        self.thread = threading.Thread(target=self.run, name="O-resource-monitor")

    def run(self):
        this = psutil.Process()
        psutil.cpu_percent()
        while not self.stop.wait(.25):
            children = this.children(recursive=True)
            rss = this.memory_info().rss
            for child in children:
                try:
                    rss += child.memory_info().rss
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    pass
            explorers = [p.info["status"] for p in psutil.process_iter(["name","status"])
                         if p.info["name"] == "explorer.exe"]
            row = (utc(),"O",self.job,this.pid,psutil.cpu_percent(),psutil.virtual_memory().available,
                   rss,psutil.disk_usage(ROOT.anchor).free,len(children),len(native_processes()),
                   "|".join(explorers))
            self.samples.append(row)
            csv_append(ROOT/"resource_usage.csv", (
                "utc","stage","job","pid","host_cpu_percent","host_available_bytes","combined_rss_bytes",
                "disk_free_bytes","child_processes","native_solvers","explorer_status"),row)
            csv_append(PHASE/"resource_usage.csv", (
                "utc","stage","job","pid","host_cpu_percent","host_available_bytes",
                "process_rss_bytes","output_bytes"), (*row[:7],""))

    def __enter__(self):
        self.thread.start()
        return self

    def __exit__(self, *_):
        self.stop.set()
        self.thread.join()

    def summary(self):
        samples = self.samples
        return dict(sampling_seconds=.25,sample_count=len(samples),logical_cpus=psutil.cpu_count(),
                    host_cpu_mean_percent=statistics.mean(r[4] for r in samples) if samples else None,
                    host_cpu_max_percent=max((r[4] for r in samples),default=None),
                    samples_at_or_over_cpu_target=sum(r[4]>=80 for r in samples),
                    minimum_available_ram_bytes=min((r[5] for r in samples),default=None),
                    peak_combined_rss_bytes=max((r[6] for r in samples),default=None),
                    minimum_disk_free_bytes=min((r[7] for r in samples),default=None),
                    max_sampled_child_processes=max((r[8] for r in samples),default=0),
                    max_sampled_native_solvers=max((r[9] for r in samples),default=0),
                    explorer_observed_states=sorted({r[10] for r in samples if r[10]}),
                    desktop_interaction_timing=None,native_launches=0,license_requests=0)


UPSTREAM = (
    o.MATRICES/"E_HANDOFF.json",o.MATRICES/"basis_and_phase.json",
    o.D/"plan.json",o.D/"tracked_mode_indices.json",o.D/"analyze_d.py",o.D/"scheduler_d.py",
    o.D/"D_independent_verification.json",o.E/"vector_straight_beat.csv",o.E/"native_straight_mixed_beat.csv",
    o.E/"E_verification.json",o.K/"joint_comparison.csv",o.K/"native_queue_summary.json",
    o.K/"K_verification.json",o.N/"O_HANDOFF.json",o.N/"network_validation_cases/K_common_reference.csv",
    o.N/"N_verification.json",PHASE/"G_fullwave_power_normalization/G_verification.json",
    PHASE/"I_directional_crossing_crosstalk/J_HANDOFF.json",
    o.fem.ORIGINAL/"MANIFEST.json",
)


def manifest():
    parents = set(UPSTREAM) | set(o.MATRICES.glob("*_to_*.json")) | o.k_source_files()
    for variant in o.VARIANTS:
        parents |= o.fem_source_files(variant)
    files = {os.path.relpath(path, ROOT).replace("\\","/"):o.sha(path) for path in sorted(parents)}
    result = dict(source_git_head=PHASE5_HEAD, python=platform.python_version(), numpy=np.__version__,
                  scipy=scipy.__version__,psutil=psutil.__version__,rsoft_evidence_version="2020.03",
                  source_sha256=files,code_sha256={n:o.sha(ROOT/n) for n in ("run_o.py","coherent_o.py")})
    key = hashlib.sha256(json.dumps(result,sort_keys=True).encode()).hexdigest()
    return key, result


def check_control():
    request = o.read(CONTROL)["action"] if CONTROL.exists() else "run"
    if request in {"pause","stop"}:
        raise InterruptedError(request)
    if native_processes() or psutil.virtual_memory().available < GIB or psutil.disk_usage(ROOT.anchor).free < 5*GIB:
        raise RuntimeError("Native process active or resource headroom below O minimum.")


def cache_path(job, key):
    return CACHE / key / f"{job}.json"


def cached(job, key):
    path = cache_path(job,key)
    if path.is_file():
        v = o.read(path)
        actual = hashlib.sha256(json.dumps(v["result"],sort_keys=True).encode()).hexdigest()
        if v["input_key"] == key and v["payload_sha256"] == actual:
            return v["result"]
    return None


def commit_cache(job, key, payload):
    target = cache_path(job,key)
    target.parent.mkdir(parents=True,exist_ok=True)
    digest = hashlib.sha256(json.dumps(payload,sort_keys=True,allow_nan=False).encode()).hexdigest()
    safe_write(target,dict(input_key=key,payload_sha256=digest,result=payload))


def job_run(job, key, func, monitor, state, *args):
    check_control()
    monitor.job = job
    value = cached(job,key)
    state["job"] = job
    safe_write(STATE,state)
    if value is not None:
        journal(job,"cache_hit",key)
        return value
    for attempt in range(1,3):
        journal(job,"started",key,attempt)
        try:
            value = func(*args)
        except OSError as error:
            journal(job,"failed_attempt",key,attempt,str(error))
            check_control()
            if attempt == 2:
                raise
        else:
            commit_cache(job,key,value)
            journal(job,"completed",key,attempt)
            return value


def worker_probe(key, monitor, state):
    serial = {v:job_run(v,key,o.timed_variant,monitor,state,v) for v in ("grid","window")}
    probe = cached("concurrency",key)
    if probe is not None:
        return probe
    check_control()
    monitor.job = "two_worker_probe"
    before = len(monitor.samples)
    host_cpu = psutil.cpu_percent(interval=.25)
    ready = psutil.virtual_memory().available >= 3.5*GIB and host_cpu < 80
    if ready:
        journal("two_worker_probe","started",key,1)
        began = time.perf_counter()
        with ProcessPoolExecutor(max_workers=2) as pool:
            futures = {v:pool.submit(o.timed_variant,v) for v in serial}
            parallel = {v:f.result(timeout=120) for v,f in futures.items()}
        seconds_two = time.perf_counter()-began
        match = all(all(o.maxabs(o.matrix(row["aligned"])-o.matrix(parallel[v]["transfers"][pair]["aligned"])) < 1e-12
                        for pair,row in value["transfers"].items()) for v,value in serial.items())
        if not match:
            raise ValueError("Serial/parallel complex outputs differ")
        journal("two_worker_probe","completed",key,1,"same 2 independent reductions")
    else:
        seconds_two, match = None, None
    sample = monitor.samples[before:]
    seconds_one = sum(v["worker_seconds"] for v in serial.values())
    speedup = seconds_one / seconds_two if seconds_two else None
    selected = 2 if speedup and speedup >= 1.1 and max((x[4] for x in sample), default=0) < 85 else 1
    probe = dict(single_in_process_worker_seconds=seconds_one,two_process_wall_seconds_including_startup=seconds_two,
                 speedup_including_startup=speedup,complex_output_match=match,
                 selected_workers=selected,actual_tested_independent_workers=[1,2] if ready else [1],
                 start_cpu_percent=host_cpu,min_free_ram_bytes=min((x[5] for x in sample),default=None),
                 peak_host_cpu_percent=max((x[4] for x in sample),default=None),
                 peak_children=max((x[8] for x in sample),default=0))
    commit_cache("concurrency",key,probe)
    return probe


def remaining_basis(probe,key,monitor,state):
    names = ("pml","archive")
    if probe["selected_workers"] == 2 and psutil.virtual_memory().available >= 3.5*GIB:
        need = [n for n in names if cached(n,key) is None]
        if len(need) == len(names):
            check_control()
            monitor.job = "pml_and_archive"
            for n in need:
                journal(n,"started",key,1)
            with ProcessPoolExecutor(max_workers=2) as pool:
                future = {n:pool.submit(o.timed_variant,n) for n in need}
                for n,f in future.items():
                    commit_cache(n,key,f.result(timeout=120))
                    journal(n,"completed",key,1)
    return [job_run(n,key,o.timed_variant,monitor,state,n) for n in o.VARIANTS]


def update_global(state):
    path = PHASE / "checkpoint.json"
    global_state = o.read(path)
    if "task_P" in global_state or "task_Q" in global_state:
        raise ValueError("Unexpected Phase 5 later-stage state")
    global_state["task_O"] = state
    safe_write(path,global_state)


def accept(audit,basis,crossing,local):
    ac = [x for x in audit if x["projected_contraction_within_1e_6"]]
    candidates = {k:v for k,v in crossing["cases"].items() if "base" in k or "fine" in k}
    phase_span = max(x["phase_max_abs_rad"] or 0 for v in basis for x in v["transfers"].values())
    min_sigma = min(min(q["singular_values"]) for v in basis for p in v["basis"].values()
                    for q in p["basis_alignment"][:1])
    k_phase = [float(np.angle(o.matrix(candidates[f"pair417_{v}_fwd_m0"]["projections"]["18um_1.5"]
                                        ["coefficients"]["AB"]))) for v in ("base","fine")]
    k_forward_grid = abs(float(np.angle(np.exp(1j*(k_phase[0]-k_phase[1])))))
    gates = dict(local["tests"])
    gates.update(
        all_directed_D_pairs_and_metric_weighted_adjoint=len(audit)==100 and max(x["metric_adjoint_max"] for x in audit)<1e-10,
        D_fundamental_subspace_sigma_min_over_0p99=min_sigma>.99,
        D_resolved_overlap_phase_envelope_under_0p05_rad=phase_span<.05,
        K_independent_forward_grid_check_under_0p02_rad=k_forward_grid<.02,
        K_finite_raw_endpoint_ratio_diagnostics=len(crossing["cases"])==7 and
            all(np.isfinite(v["power_ratio_error_joint_db"]) for v in crossing["cases"].values()),
    )
    return dict(gates=gates, passed=sum(gates.values()),total=len(gates),diagnostics=dict(
        d_audit_rows=len(audit),d_projected_contractions_within_1e_6=len(ac),
        d_projected_operator_sigma_max=max(x["sigma_max"] for x in audit),
        d_projected_operator_over_tolerance=[f'{x["source"]}_to_{x["destination"]}' for x in audit if x not in ac],
        d_cross_adjoint_max=max(x["cross_adjoint_max"] for x in audit),
        d_metric_adjoint_max=max(x["metric_adjoint_max"] for x in audit),
        d_fundamental_variant_sigma_min=min_sigma,d_phase_variant_max_abs_rad=phase_span,
        d_fundamental_variant_max_abs_power_db=max(x["fund_power_diag_max_db"] for v in basis for x in v["transfers"].values()),
        k_forward_joint_base_fine_phase_difference_rad=k_forward_grid,
        k_forward_reverse_joint_relative_phase_difference_rad=crossing["forward_reverse_joint_relative_phase_delta_rad"],
    ),physical_reciprocity=None,complete_S_passivity=None,full_power_closure=None,
       cross_solver_absolute_phase=None,board_coherent_operator=None,new_v2_admitted_rows=0)


def execute():
    with queue_lock():
        global_state = o.read(PHASE/"checkpoint.json")
        upstream = global_state["task_N"]
        if upstream["status"] != "verified_scoped_partial_network" or upstream["executor_pid"] is not None:
            raise RuntimeError("N must be closed before O starts")
        if "task_P" in global_state or "task_Q" in global_state:
            raise RuntimeError("O requires an unstarted P and Q")
        check_control()
        state = dict(stage="O",status="running",queue_status="foreground_running",
                     executor_pid=os.getpid(),native_launches=0,solver_pids=[],P_started=False,Q_started=False)
        safe_write(STATE,state)
        update_global(state)
        try:
            with Monitor() as monitor:
                key, sources = manifest()
                state["input_key"] = key
                safe_write(ROOT/"source_manifest.json",dict(input_key=key,**sources))
                audit = job_run("D_projection_audit",key,o.audit,monitor,state)
                safe_write(ROOT/FILES[0],audit)
                local = job_run("O_local_validation",key,o.local_cases,monitor,state)
                safe_write(ROOT/FILES[3],local)
                probe = worker_probe(key,monitor,state)
                safe_write(ROOT/"concurrency_probe.json",probe)
                basis = remaining_basis(probe,key,monitor,state)
                safe_write(ROOT/FILES[1],basis)
                crossing = job_run("K_scalar_phase_candidates",key,o.crossing,monitor,state)
                safe_write(ROOT/FILES[2],crossing)
                verification = accept(audit,basis,crossing,local)
            safe_write(ROOT/"resource_summary.json",monitor.summary())
            safe_write(ROOT/FILES[4],verification)
            if not all(verification["gates"].values()):
                raise ValueError("One or more O checks failed. See O_verification.json.")
            handoff = dict(
                from_stage="O",target_stage="P",P_started=False,Q_started=False,
                data_scope=STATUS,new_v2_admitted_rows=0,
                P_available=["D/E local finite-difference and phase/length sensitivity baseline",
                             "declared modal gauge, reference planes and Gram normalization",
                             "K relative scalar endpoint phase grid/window/step/lead diagnostics"],
                Q_available=["Scoped B/D diagnostics with exact source window and calibration masks",
                             "N ordered topology and coverage only","Covariance and algebra validation fixtures"],
                blocked=["absolute phase bridge between solvers","matched two-sided flux waves",
                         "reflection and radiation closure","absolute directional cross coupling",
                         "validated bent higher modal columns","physical coherent junction/cascade and board ranking"],
                application_rule="Keep K joint event ownership exclusive. Store missing coefficients as null. Preserve v2.0 evidence grades.",
            )
            safe_write(ROOT/FILES[5],handoff)
            state.update(status=STATUS,job=None,remaining=[],resource_summary="resource_summary.json",
                         checks_passed=verification["passed"],checks_total=verification["total"],
                         v2_admitted_new_rows=0,report=f"{ROOT.name}/COHERENT_SCATTERING_NETWORK_REPORT.md",
                         verification=f"{ROOT.name}/{FILES[4]}",handoff=f"{ROOT.name}/{FILES[5]}",
                         output_sha256={n:o.sha(ROOT/n) for n in (*FILES,"source_manifest.json",
                                                                 "resource_summary.json","concurrency_probe.json")})
            journal("O","completed",key)
        except BaseException as error:
            if isinstance(error,InterruptedError):
                state.update(status="paused" if str(error)=="pause" else "stopped")
            else:
                state.update(status="failed",error=str(error))
            journal("O",state["status"],state.get("input_key",""),detail=str(error))
            raise
        finally:
            solvers = native_processes()
            state.update(queue_status="foreground_batch_closed",executor_pid=None,solver_pids=solvers,updated_utc=utc())
            safe_write(STATE,state)
            update_global(state)


def status():
    try:
        with queue_lock():
            lock = "free"
    except OSError as error:
        if getattr(error,"errno",None) not in (13,36):
            raise
        lock = "held_or_access_denied"
    data = o.read(STATE) if STATE.is_file() else {}
    this = Path(__file__).name
    live = []
    for p in psutil.process_iter(["pid","name","cmdline"]):
        if p.info["pid"] == os.getpid() or not (p.info["name"] or "").lower().startswith("python"):
            continue
        if any(Path(arg).name==this and arg.endswith(this) for arg in (p.info["cmdline"] or [])):
            live.append(p.info["pid"])
    print(json.dumps(dict(stage="O",status=data.get("status","unstarted"),
                          recorded_executor_pid=data.get("executor_pid"),
                          running_o_executor_pids=live,native_solver_processes=native_processes(),
                          global_queue_lock=lock,P_started=data.get("P_started",False),
                          Q_started=data.get("Q_started",False)),ensure_ascii=False))


if __name__ == "__main__":
    command = sys.argv[1] if len(sys.argv)>1 else "status"
    if command == "status":
        status()
    elif command in {"pause","stop"}:
        safe_write(CONTROL,dict(action=command,updated_utc=utc()))
    elif command in {"run","resume"}:
        if command == "resume":
            safe_write(CONTROL,dict(action="run",updated_utc=utc()))
        execute()
    else:
        raise ValueError(command)
