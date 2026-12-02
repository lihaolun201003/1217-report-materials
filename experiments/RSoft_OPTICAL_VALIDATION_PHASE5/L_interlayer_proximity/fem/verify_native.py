"""Verify retained native case inputs, output hashes, resource ledger and lock."""
import csv
import json
from collections import Counter, defaultdict
import msvcrt
from pathlib import Path
import numpy as np
import psutil
from native_l import HERE,L,PHASE,active_solvers,save,sha,utc

def verify():
    ledger=list(csv.DictReader((HERE/"execution_index.csv").open(newline="",encoding="utf-8")))
    resources=list(csv.DictReader((HERE/"resource_usage.csv").open(newline="",encoding="utf-8")))
    secs=defaultdict(list)
    running_by_second=defaultdict(set)
    for row in resources:
        secs[row["utc"]].append(float(row["host_cpu_pct"]))
        if int(row["solver_rss_bytes"])>0: running_by_second[row["utc"]].add(row["pid"])
    cpu=np.asarray([np.mean(v) for v in secs.values()])
    mem=np.asarray([int(r["host_available_bytes"])/2**30 for r in resources])
    disk=np.asarray([int(r["free_disk_bytes"])/2**30 for r in resources])
    initial=Counter();by_solver=Counter()
    counts=Counter(); rawpaths=[]; cases=[]; denied=[]
    checks=0
    for r in ledger:
        if r["state"]=="started": continue
        raw=L/r["path"]; item=json.loads((raw/"result.json").read_text())
        c=json.loads((raw/"case.json").read_text())
        assert item["input_key"]==c["input_key"]==r["key"]
        assert sha(raw/"design.ind")==c["deck_sha256"]
        assert all(sha(raw/name)==h for name,h in item["sha256"].items())
        initial[item["status"]]+=1
        post=raw/"post_validation.json"
        if post.is_file():
            after=json.loads(post.read_text())
            assert after["initial_result_sha256"]==sha(raw/"result.json") and after["input_key"]==item["input_key"]
            assert all(sha(raw/name)==h for name,h in after["sha256"].items())
            assert after["usable"] and len(after["neff"])==14 and len(after["fields"])==8
            item=after
        by_solver["BeamPROP" if raw.parent.parent.name=="bpm_runs" else "FemSIM"]+=1
        checks+=len(item["sha256"]); counts[item["status"]]+=1; rawpaths.append(r["path"])
        logs="\n".join((raw/k).read_text(errors="replace") for k in ("log.txt","stderr.log","stdout.log") if (raw/k).is_file())
        if "license" in logs.lower() and any(k in logs.lower() for k in ("denied","unavailable","checkout failed")): denied.append(r["path"])
        cases.append(dict(path=r["path"],input_key=r["key"],native_status=item["status"],exit_code=item["return_code"],
                          note=item["issue"],elapsed_s=item["elapsed_s"],input_sha=c["deck_sha256"]))
    assert len(set(rawpaths))==len(rawpaths)
    assert {r["path"] for r in ledger if r["state"]=="started"}==set(rawpaths)
    active=active_solvers()
    lock_free=False
    with (PHASE/".phase5_queue.lock").open("rb") as f:
        try:
            msvcrt.locking(f.fileno(),msvcrt.LK_NBRLCK,1);lock_free=True
        except OSError:
            pass
        if lock_free: f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_UNLCK,1)
    assert not active and lock_free
    summary=dict(utc=utc(),case_count=len(cases),status_counts=dict(counts),original_status_counts=dict(initial),solver_launches=dict(by_solver),checked_output_hashes=checks,
        active_native_solvers=active,shared_queue_lock_available=lock_free,license_denials=denied,
        cpu_logical=psutil.cpu_count(),samples=len(resources),wall_seconds_with_samples=len(cpu),
        min_host_cpu_pct=float(cpu.min()),median_host_cpu_pct=float(np.median(cpu)),mean_host_cpu_pct=float(cpu.mean()),
        max_host_cpu_pct=float(cpu.max()),host_seconds_at_or_above_80=int((cpu>=80).sum()),
        min_available_GiB=float(mem.min()),min_free_disk_GiB=float(disk.min()),
        peak_solver_rss_MiB=max(int(r["solver_rss_bytes"]) for r in resources)/2**20,
        longest_sample_period_s=max(float(r["sample_period_seconds"]) for r in resources),
        max_distinct_pids_observed_in_one_second=max(map(len,running_by_second.values())),
        peak_dispatched=max(json.loads(p.read_text())["peak_dispatched"] for p in HERE.glob("*queue.json")),
        cpu_rule="Mean of per-PID host samples within an observed UTC second; no interpolation across idle periods",
        resolution_note="Stored RSoft 0xC0000005 after normal FemSIM completion is retained only with verified eigenpairs and field-grid checks; no grade A.",
        cases=cases)
    save(HERE/"native_verification.json",summary)
    print(json.dumps({k:v for k,v in summary.items() if k!="cases"}))
if __name__=="__main__": verify()
