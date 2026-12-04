"""Run one measured coarse cohort inside the current P1 coordinator's slot."""

import ctypes
from ctypes import wintypes
from contextlib import contextmanager, ExitStack
from decimal import Decimal
import json
import math
import msvcrt
from pathlib import Path
import re
import statistics
import subprocess
import sys
import time
from types import SimpleNamespace

import psutil

from p1_prep import HERE, decks_for, file_digest, require, rs, verify_local_inputs
from p0_cpu_light_probe import commit_headroom_bytes
from p0_run import native_state, process_case
from p1_archive import archive
from p1_scope import CONTROL, P1_NATIVE, PINNED_COMPLETE, admitted, native_processes, now, read, write

RELEASE = CONTROL / "coarse_trial_release.json"
RESULT = CONTROL / "coarse_trial_result.json"
LICENCE_TOOL = Path("C:/Synopsys/SCL/2018.06/win32/bin/lmutil.exe")
FEATURES = ("RSOFT_FULLWAVE", "RSOFT_FULLWAVE_DIRECT")
CASES = ("a59_g0.24", "a61_g0.24")
MIB = 2**20
WINDOW = 1.1


def licence_evidence(install):
    licence = install / "licenses" / "rsoft.lic"
    observed = {}
    for feature in FEATURES:
        output = subprocess.check_output([str(LICENCE_TOOL), "lmstat", "-f", feature,
                                           "-c", str(licence)], encoding="utf-8", errors="replace",
                                          timeout=25, creationflags=subprocess.CREATE_NO_WINDOW)
        observed[feature] = bool(re.search(
            rf"(?im)^\s*Users of {feature}:\s*\(Uncounted,\s*node-locked\)", output))
    return dict(observed_utc=now(), checkout_model=observed, local_configuration=licence.is_file())


class Paging:
    class CounterValue(ctypes.Structure):
        _fields_ = [("status", wintypes.DWORD), ("value", ctypes.c_double)]

    def __init__(self):
        self.dll = ctypes.WinDLL("pdh")
        self.query = wintypes.HANDLE()
        self.dll.PdhOpenQueryW.argtypes = [wintypes.LPCWSTR, ctypes.c_size_t, ctypes.POINTER(wintypes.HANDLE)]
        self.dll.PdhCollectQueryData.argtypes = [wintypes.HANDLE]
        self.dll.PdhAddEnglishCounterW.argtypes = [
            wintypes.HANDLE, wintypes.LPCWSTR, ctypes.c_size_t, ctypes.POINTER(wintypes.HANDLE)]
        self.dll.PdhGetFormattedCounterValue.argtypes = [
            wintypes.HANDLE, wintypes.DWORD, ctypes.c_void_p, ctypes.POINTER(self.CounterValue)]
        self.dll.PdhCloseQuery.argtypes = [wintypes.HANDLE]
        self.counters = {}
        if self.dll.PdhOpenQueryW(None, 0, ctypes.byref(self.query)) == 0:
            for label in ("Page Reads/sec", "Page Writes/sec", "Pages Input/sec", "Pages Output/sec"):
                counter = wintypes.HANDLE()
                if self.dll.PdhAddEnglishCounterW(self.query, "\\Memory\\" + label, 0, ctypes.byref(counter)) == 0:
                    self.counters[label] = counter
            self.dll.PdhCollectQueryData(self.query)

    def sample(self):
        output = {}
        if self.query and self.dll.PdhCollectQueryData(self.query) == 0:
            for name, counter in self.counters.items():
                value = self.CounterValue()
                code = self.dll.PdhGetFormattedCounterValue(counter, 0x200, None, ctypes.byref(value))
                if code == 0 and value.status in (0, 1):
                    output[name] = value.value
        return output

    def close(self):
        if self.query:
            self.dll.PdhCloseQuery(self.query)


def capture(paging):
    memory = psutil.virtual_memory()
    ranks = {}
    for proc in psutil.process_iter(["name"]):
        if (proc.info["name"] or "").casefold() == "fullwave.exe":
            try:
                t = proc.cpu_times()
                ranks[str(proc.pid)] = t.user + t.system
            except (psutil.NoSuchProcess, psutil.AccessDenied):
                pass
    return dict(sample_clock=time.monotonic(),rank_cpu_seconds=ranks,timestamp_utc=now(), available=memory.available, total=memory.total, memory_pct=memory.percent,
                commit=commit_headroom_bytes(), pagefile_used=psutil.swap_memory().used,
                disk=psutil.disk_usage(str(P1_NATIVE)).free, host_cpu_pct=psutil.cpu_percent(),
                paging=paging.sample())


@contextmanager
def locked(path, must_be_held=False):
    mode = "r+b" if must_be_held else "a+b"
    with path.open(mode) as handle:
        if not must_be_held and not handle.tell():
            handle.write(b"0")
            handle.flush()
        handle.seek(0)
        try:
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            if not must_be_held:
                raise
            yield
        else:
            try:
                require(not must_be_held, f"{path.name} is not held by the coordinator")
                yield
            finally:
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)


def paging_pressure(samples):
    if len(samples) < 3:
        return False
    tail = samples[-3:]
    return (all(s["paging"].get("Pages Output/sec", 0) > 0 for s in tail)
            and tail[-1]["pagefile_used"] > tail[0]["pagefile_used"])


def admission(profile, estimate, paging):
    psutil.cpu_percent()
    samples = []
    for _ in range(3):
        time.sleep(WINDOW)
        samples.append(capture(paging))
    floor = math.ceil(samples[-1]["total"] * .25 + 2 * estimate)
    checks = dict(
        native_idle=not native_processes() and not (P1_NATIVE / "PAUSED").exists(),
        physical=min(s["available"] for s in samples) >= floor and max(s["memory_pct"] for s in samples) <= 75,
        commit=all(s["commit"] is not None and s["commit"] >= 2 * estimate for s in samples),
        disk=min(s["disk"] for s in samples) >= profile["disk_free_min_bytes"],
        cpu=max(s["host_cpu_pct"] for s in samples) < 85,
        paging_measured=all("Pages Output/sec" in s["paging"] for s in samples),
        no_sustained_paging=not paging_pressure(samples))
    return dict(eligible=all(checks.values()), checks=checks, min_physical_bytes=floor,
                min_commit_bytes=2 * estimate, samples=samples)


def role_root(case, role):
    return P1_NATIVE / "cpu_benchmark" / "coarse_pair_concurrency" / case / role


def approved_cases(rows, config, release):
    current = {row["case_id"]:row for row in rows}
    archived = {r["case_id"]:r for r in read(HERE/"p1_native_checkpoint.json")["cases"]}
    fp = config["input_fingerprint"]
    for cid in CASES:
        row = current[cid]
        require(admitted(row) and Decimal(row["grid_um"]) == Decimal(".24"), "Trial must be needed 0.24 work")
        require(archived[cid]["status"] not in PINNED_COMPLETE, f"{cid} already validated")
        require(not (P1_NATIVE/"state"/(cid+".json")).exists(), f"{cid} already has native state")
        _, variants = decks_for(row, fp)
        for role, d in variants.items():
            standard = P1_NATIVE/"runs"/f"{cid}_{role}"
            require(not standard.exists() and not role_root(cid,role).exists(), f"{cid}:{role} already has an attempt")
            require(release["variants"][cid][role] == d["input_sha256"], f"{cid}:{role} deck changed")
    return current


def run_cohort(args, release, role, estimate, paging):
    processes = {}
    samples = []
    logs = {}
    second_admission = None
    started = time.monotonic()
    with ExitStack() as stack:
        for cid, cpus in zip(CASES, release["cpu_groups"]):
            if processes:
                # Stagger MPI bootstrap, then admit the additional lane using
                # the live residual resources after the first launcher starts.
                time.sleep(6)
                residual = capture(paging)
                samples.append(residual)
                second_admission = dict(sample=residual, eligible=(
                    all(proc.poll() is None for proc in processes.values())
                    and residual["available"] >= .25 * residual["total"] + estimate
                    and residual["memory_pct"] <= 75
                    and residual["commit"] is not None and residual["commit"] >= estimate
                    and residual["host_cpu_pct"] < 85
                    and not (P1_NATIVE / "PAUSED").exists()))
                if not second_admission["eligible"]:
                    break
            path = CONTROL/f"coarse-trial-{cid}-{role}-{time.time_ns()}.log"
            log = stack.enter_context(path.open("xb"))
            cmd = [sys.executable, "-B", release["worker"], "--native-root", str(P1_NATIVE),
                   "--install", str(args.install), "--history", str(args.history), "--angle",
                   cid[1:].split("_")[0], "--grid", ".24", "--role", role, "--ranks", "4",
                   "--estimated-bytes", str(estimate), "--cpus", *map(str, cpus)]
            logs[cid] = path
            processes[cid] = stack.enter_context(subprocess.Popen(
                cmd, stdout=log, stderr=subprocess.STDOUT, cwd=HERE.parents[2],
                creationflags=subprocess.CREATE_NO_WINDOW))
            write(CONTROL/"coarse_trial_active.json",dict(
                role=role, timestamp_utc=now(), worker_pids={c:p.pid for c,p in processes.items()}))
        while any(proc.poll() is None for proc in processes.values()):
            samples.append(capture(paging))
            time.sleep(WINDOW)
        samples.append(capture(paging))
    members = {}
    for cid in processes:
        item = read(role_root(cid,role)/"result.json",{})
        if item.get("status") == "success":
            attempt = P1_NATIVE/item["root_relative_attempt"]
            expected = dict(release["input_fingerprint"],input_sha256=release["variants"][cid][role])
            path, _ = native_state(role_root(cid,role)/"runs",cid,"new_native",expected)
            require(path == attempt, f"{cid}:{role} failed strict native replay")
            require(item["logical_cpu_affinity"] == release["cpu_groups"][CASES.index(cid)],"CPU group drift")
        issues=[]
        for f in (role_root(cid,role)/"runs"/cid).glob("*/attempt-*/*"):
            if f.name not in ("log.txt","stderr.log","stdout.log"): continue
            issues.extend(line[:250] for line in f.read_text(errors="replace").splitlines()
                          if re.search(r"license checkout failed|licence.{0,20}denied|fatal|error:|10054",line,re.I))
        members[cid] = dict(worker_returncode=processes[cid].returncode,result=item,
                            diagnostic_lines=issues, log=logs[cid].name,log_sha256=file_digest(logs[cid]))
    instantaneous_job_cores = []
    for left,right in zip(samples,samples[1:]):
        old,new = left["rank_cpu_seconds"],right["rank_cpu_seconds"]
        elapsed = right["sample_clock"]-left["sample_clock"]
        instantaneous_job_cores.append(sum(new[pid]-old[pid] for pid in old.keys() & new.keys())/elapsed)
    return dict(role=role,elapsed_s=round(time.monotonic()-started,3),samples=samples,members=members,second_lane_admission=second_admission,
                max_rank_count=max(len(x["rank_cpu_seconds"]) for x in samples),
                solver_peak_sample_logical_cores=max(instantaneous_job_cores,default=0))


def accepted_cohort(cohort):
    return len(cohort["members"]) == 2 and cohort["max_rank_count"] == 8 and all(m["worker_returncode"] == 0 and m["result"].get("status") == "success"
               and not m["diagnostic_lines"] for m in cohort["members"].values())


def replay_completed(args, config, rows):
    fp = config["input_fingerprint"]
    inputs = {name:(args.fields/name).read_bytes() for name in fp["auxiliary_sha256"]}
    profile = SimpleNamespace(native_root=P1_NATIVE,history=args.history,install=args.install,
                              cpu_profile="legacy4",selected_ranks=4)
    for cid in CASES:
        row=rows[cid]
        process_case(profile, inputs, fp, float(row["angle_deg"]), .24, True)
        path=P1_NATIVE/"state"/(cid+".json")
        record=read(path)
        record.update(phase="P1",series=row["series"],p0_evidence_manifest_sha256=file_digest(args.p0_manifest))
        rs.write_json(path,record)
    require(archive(args)==0, "Independent P1 raw and optical archive rejected trial evidence")
    return {r["case_id"]:r["status"] for r in read(HERE/"p1_native_checkpoint.json")["cases"]
            if r["case_id"] in CASES}


def maybe_run_trial(args, rows, config):
    release = read(RELEASE)
    if not release or release.get("cases") != list(CASES):
        return
    prior = read(RESULT,{})
    if prior and prior.get("decision") != "resource_deferred":
        return
    parent = psutil.Process().parent()
    require(parent.pid == release["coordinator_pid"] and parent.create_time() == release["coordinator_created"],
            "The reviewed coordinator is no longer active")
    require(bool(file_digest(Path(release["worker"])) == release["worker_sha256"]), "Reviewed cohort worker changed")
    require(config["input_fingerprint"] == release["input_fingerprint"], "P1 input lock changed")
    require(release["cpu_groups"] == [list(range(16,24)),list(range(24,32))],"Cohort CPU allocation changed")
    require(set(range(16,32)) <= set(psutil.Process().cpu_affinity()), "Efficiency cores are unavailable")
    current = approved_cases(rows, config, release)
    verify_local_inputs(SimpleNamespace(install=args.install,
                       fields=args.history/"00_baseline_audit/orthogonal_reference_fields"),
                       config["input_fingerprint"])
    profile = config["dispatch_profile"]
    estimate = release["estimate_each_bytes"]
    paging = Paging()
    try:
        with locked(CONTROL/"native_coordinator.lock",True), locked(P1_NATIVE/"queue.lock",True), locked(P1_NATIVE/"p1.lock"):
            check = admission(profile,estimate,paging)
            record=dict(timestamp_utc=now(),decision="resource_deferred",admission=check,
                        cases=list(CASES),native_launches=0,cohorts=[])
            if not check["eligible"]:
                write(RESULT,record)
                return
            licence = licence_evidence(args.install)
            require(all(licence["checkout_model"].values()),"Local FullWAVE concurrency licence is unverified")
            record.update(decision="running",licence=licence,coarse_input=release["variants"])
            write(RESULT,record)
            begin=time.monotonic()
            for role in ("control","pair"):
                if role == "pair":
                    record["between_roles_admission"]=admission(profile,estimate,paging)
                    if not record["between_roles_admission"]["eligible"]:
                        record["decision"]="resource_deferred_after_control"
                        break
                cohort=run_cohort(args,release,role,estimate,paging)
                record["cohorts"].append(cohort)
                record["native_launches"] += len(cohort["members"])
                write(RESULT,record)
                if not accepted_cohort(cohort):
                    record["decision"]=("residual_headroom_drain_to_serial" if len(cohort["members"]) < 2
                                        else "native_failure_drain_to_serial")
                    break
                if paging_pressure(cohort["samples"]) or min(s["available"] for s in cohort["samples"]) < .25*cohort["samples"][-1]["total"]:
                    record["decision"]="capacity_pressure_drain_to_serial"
                    break
            wall=round(time.monotonic()-begin,3)
            record["wall_s"]=wall
            if record["decision"]=="running":
                verified=replay_completed(args,config,current)
                n=sum(s in PINNED_COMPLETE for s in verified.values())
                samples=[s for cohort in record["cohorts"] for s in cohort["samples"]]
                busy=sum(m["result"]["cpu_busy_seconds"] for c in record["cohorts"] for m in c["members"].values())
                record.update(accepted=verified, accepted_pairs_per_hour=n*3600/wall,
                              baseline_pairs_per_hour=release["baseline_pairs_per_hour"],
                              host_cpu_mean=statistics.mean(s["host_cpu_pct"] for s in samples),
                              host_cpu_peak=max(s["host_cpu_pct"] for s in samples),
                              avg_solver_job_logical_cores=busy/wall,
                              peak_solver_sample_logical_cores=max(c["solver_peak_sample_logical_cores"] for c in record["cohorts"]),
                              min_phys_bytes=min(s["available"] for s in samples),
                              min_commit_bytes=min(s["commit"] for s in samples if s["commit"] is not None))
                record["throughput_ratio"]=record["accepted_pairs_per_hour"]/release["baseline_pairs_per_hour"]
                record["decision"]=("verified_improved_throughput" if n==2 and record["throughput_ratio"]>1.05
                                    else "quality_or_throughput_gate_failed")
            write(RESULT,record)
            print(f"P1 coarse dual trial: {record['decision']}",flush=True)
    finally:
        paging.close()
