"""Verify L on disk and mirror only L's native ledger into the Phase 5 checkpoint."""
import argparse
import csv
import hashlib
import io
import json
import math
import msvcrt
import os
import statistics
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import psutil

L = Path(__file__).resolve().parent
PHASE = L.parent
FEM = L / "fem"
PUBLIC = ["INTERLAYER_AND_PROXIMITY_REPORT.md", "parallel_coupling_v2.csv",
          "vertical_crossing_coupling.csv", "transition_neighbour_coupling.csv",
          "multi_neighbour_coupling.csv", "board_proximity_events.csv"]
SOLVERS = {"femsim.exe", "femsimw32.exe", "fsimw32.exe", "bsimw32.exe", "fullwave.exe",
           "fwmpirun.exe", "fwmpirunw.exe", "brsimw32.exe", "beamprop.exe"}


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def write_json(path, obj):
    # Keep transient files in L, including when replacing the global checkpoint.
    tmp = L / (path.name + ".l-tmp")
    with tmp.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(obj, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(tmp, path)


def digest(path):
    total = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(2**20), b""):
            total.update(chunk)
    return total.hexdigest()


def live():
    return [p.info for p in psutil.process_iter(["name","pid"]) if (p.info["name"] or "").lower() in SOLVERS]


def summary(values):
    s = sorted(values)
    return {"min": min(s), "median": statistics.median(s), "p95": s[math.ceil(.95*len(s))-1], "max":max(s)}


def verify_native():
    logs = list(rows(FEM / "execution_index.csv"))
    samples = list(rows(FEM / "resource_usage.csv"))
    by_run = defaultdict(list)
    for x in logs:
        by_run[x["path"]].append(x)
    cases = []
    obs = []
    periods = []
    for directory, items in by_run.items():
        p = L / directory
        case, result, proc = [read(p / n) for n in ("case.json","result.json","process.json")]
        assert items[0]["state"]=="started" and items[-1]["state"]==result["status"], directory
        assert all(t["key"]==result["input_key"] for t in items) and case["input_key"]==result["input_key"], directory
        identity = {k:case[k] for k in ("version","executable_sha256","args","deck_sha256")}
        if "auxiliary_sha256" in case:
            identity["auxiliary_sha256"] = case["auxiliary_sha256"]
            assert all(digest(p/name)==h for name,h in case["auxiliary_sha256"].items())
        assert hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()==case["input_key"]
        assert digest(p/"design.ind")==case["deck_sha256"]
        assert all(digest(p / name)==expected for name,expected in result["sha256"].items()), directory
        raw_status=result["status"]
        if (p/"post_validation.json").is_file():
            post=read(p/"post_validation.json")
            assert post["input_key"]==result["input_key"] and post["usable"]
            rec=next(x for x in read(FEM/"triple_post_validation.json")["cases"] if x["path"]==directory)
            assert digest(p/"result.json")==rec["result_sha256"] and digest(p/"post_validation.json")==rec["post_validation_sha256"]
            assert all(digest(p/name)==val for name,val in post["sha256"].items())
            result=post
        solver = "BeamPROP" if "bpm_runs" in p.parts else "FemSIM"
        if result["usable"] and solver=="FemSIM":
            assert len(result["neff"])>=8 and len(result["fields"])==8
            assert len([n for n in result["sha256"] if n.startswith("out_")])==24, directory
        if result["usable"] and solver=="BeamPROP":
            assert result["return_code"]==0 and result["monitors"]
            assert {"out.fld","out.mon","basis0.dat","basis1.dat","basis2.dat"}.issubset(result["sha256"]), directory
        observed = [s for s in samples if int(s["pid"])==proc["pid"] and s["case"]==items[0]["case"] and int(s["solver_rss_bytes"])>0]
        assert observed, directory
        times = sorted(datetime.fromisoformat(s["utc"]).timestamp() for s in observed)
        assert times[0]>=proc["create_time"]-1
        periods.append((times[0],times[-1],proc["pid"],items[0]["case"]))
        cases.append({"job":items[0]["case"],"solver":solver,"original_status":raw_status,"path":directory,"status":result["status"],"usable":result["usable"],
                      "return_code":result["return_code"],"verified_native_files":len(result["sha256"]),
                      "input_key":result["input_key"],"seconds":result["elapsed_s"]})
    assert cases and samples
    for t in sorted(set(a for a,b,p,k in periods)):
        # Strict interior overlap avoids false concurrency from rounded UTC seconds.
        active = [(p,k) for a,b,p,k in periods if a<=t<b]
        if active and (not obs or len(active)>len(obs[-1][1])):
            obs.append((t,active))
    q=read(FEM/"queue.json")
    queues={f.name:read(f) for f in FEM.glob("*queue.json")}
    for name, state in queues.items():
        assert state["status"] in ("batch_exited","batch_exited_with_failures") and not state["running"] and not state["pending"] and state["scheduler_pid"] is None, name
    res = {"native_samples":len(samples),"host_cpu_pct":summary([float(x["host_cpu_pct"]) for x in samples]),
           "host_cpu_at_least_80_samples":sum(float(x["host_cpu_pct"])>=80 for x in samples),
           "host_available_gib":summary([float(x["host_available_bytes"])/2**30 for x in samples]),
           "free_disk_gib":summary([float(x["free_disk_bytes"])/2**30 for x in samples]),
           "peak_solver_rss_mib":max(float(x["solver_rss_bytes"]) for x in samples)/2**20,
           "sampling_period_s":summary([float(x["sample_period_seconds"]) for x in samples]),
           "observed_concurrency_order":[len(x[1]) for x in obs],"overlap_witness":obs,
           "logical_cpus":q["logical_cpus"],"fullwave_launches":0,
           "native_attempts_by_solver":dict(Counter(x["solver"] for x in cases)),
           "queue_closure":{n:s["status"] for n,s in queues.items()},
           "observed_solver_exit_codes":dict(Counter(str(x["return_code"]) for x in cases))}
    acceptance=read(FEM/"native_verification.json")
    assert acceptance["case_count"]==len(cases) and acceptance["samples"]==len(samples)
    assert dict(Counter(x["status"] for x in cases))==acceptance["status_counts"]
    assert not acceptance["active_native_solvers"] and acceptance["shared_queue_lock_available"]
    res["observed_seconds_cpu"] = {k:acceptance[k] for k in ("wall_seconds_with_samples","mean_host_cpu_pct",
        "median_host_cpu_pct","max_host_cpu_pct","host_seconds_at_or_above_80","cpu_rule")}
    res["license_denials"]=acceptance["license_denials"]
    return cases, res, logs, samples


def sync_ledger(path, incoming):
    # Existing rows, including all previous stages, stay byte-identical.
    with path.open(encoding="utf-8-sig", newline="") as stream:
        r = csv.reader(stream)
        header=next(r)
        past=[row for row in r if row[1]=="L"]
    assert incoming and len(header)==len(incoming[0]) and past==incoming[:len(past)], path
    if not incoming[len(past):]:
        return
    buff=io.StringIO(newline="")
    csv.writer(buff).writerows(incoming[len(past):])
    with path.open("r+b") as stream:
        stream.seek(-1,2)
        if stream.read(1) != b"\n":
            stream.write(b"\r\n")
        stream.write(buff.getvalue().encode("utf-8"))
        stream.flush()
        os.fsync(stream.fileno())


def run(final):
    with (PHASE/".phase5_queue.lock").open("r+b") as lock:
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        try:
            assert not live(), "native solver still running"
            cases,res,logs,samples = verify_native()
            v = {"stage":"L","status":"native_integrity_verified","source_commit":read(L/"source_audit.json")["repo_at_entry"],
                 "native_cases":cases,"resources":res,"checks":{"global_exclusive_queue_acquired":True,
                 "active_solvers_before":live()},"v2_admitted_rows":0}
            if final:
                from verify_geometry_power import check
                v["board_physics_reconciliation"] = check()
                geometry = read(L/"geometry/verification.json")
                assert geometry["validated"] and geometry["board_csv_sha256"]==digest(L/"board_proximity_events.csv")
                assert read(L/"mapping/mapping_verification.json")["source_event_sha256"]==geometry["board_csv_sha256"]
                assert read(FEM/"dual_core_verification.json")["sha256"]["parallel_coupling_v2.csv"]==digest(L/"parallel_coupling_v2.csv")
                assert read(L/"multi/verification.json")["result_sha256"]==digest(L/"multi_neighbour_coupling.csv")
                opt=read(L/"complex/L2_L4_verification.json")
                for name in ("vertical_crossing_coupling.csv","transition_neighbour_coupling.csv"):
                    assert digest(L/name)==opt["sha256"][name], name
                for name in PUBLIC:
                    assert (L/name).stat().st_size>30, name
                v["csv_data_rows"]={name:sum(1 for _ in rows(L/name)) for name in PUBLIC if name.endswith(".csv")}
                assert min(v["csv_data_rows"].values())>0
                v["output_sha256"]={name:digest(L/name) for name in PUBLIC}
                hand=read(L/"M_HANDOFF.json")
                assert hand["target_stage"]=="M" and hand["target_stage_started"] is False and hand["v2_admitted_rows"]==0
                assert hand["output_sha256"]==v["output_sha256"]
                v["checks"]["active_solvers_end"]=live()
                assert not v["checks"]["active_solvers_end"]
                v["status"]="verified_with_scoped_engineering_candidates"
                v["support_sha256"]={p.relative_to(L).as_posix():digest(p) for p in L.rglob("*")
                    if p.is_file() and len(p.relative_to(L).parts)<4 and p.suffix in (".py",".ps1",".csv",".json",".md")
                    and p.name not in PUBLIC + ["L_verification.json","resource_summary.json","checkpoint.json"]}
                write_json(L/"L_verification.json", v)
            else:
                write_json(L/"resource_summary.json",v)
            sync_ledger(PHASE/"execution_index.csv",[[x["utc"],"L",x["case"],x["state"],x["key"],Path(x["path"]).name,
                        L.name+"/"+x["path"]] for x in logs])
            sync_ledger(PHASE/"resource_usage.csv",[[x["utc"],"L",x["case"],x["pid"],x["host_cpu_pct"],
                        x["host_available_bytes"],x["solver_rss_bytes"],x["output_bytes"]] for x in samples])
            checkpoint=read(PHASE/"checkpoint.json")
            stage={"status":v["status"],"stage":"L","native_queue_status":"all_batches_closed","M_started":False,
                   "native_attempts":len(cases),"usable_native_attempts":sum(x["usable"] for x in cases),
                   "native_samples":len(samples),"solver_pids":[],
                   "peak_observed_native_concurrency":max(res["observed_concurrency_order"],default=0),
                   "v2_admitted_rows":0,"updated_utc":datetime.now(timezone.utc).isoformat(timespec="seconds")}
            if final:
                stage.update(report=L.name+"/"+PUBLIC[0],verification=L.name+"/L_verification.json",
                             handoff=L.name+"/M_HANDOFF.json",output_sha256=v["output_sha256"])
            checkpoint["task_L"]=stage
            write_json(PHASE/"checkpoint.json",checkpoint)
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)
    with (PHASE/".phase5_queue.lock").open("rb") as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBRLCK,1)
        msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)
    assert not live()
    print(json.dumps(stage))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final",action="store_true")
    run(p.parse_args().final)
