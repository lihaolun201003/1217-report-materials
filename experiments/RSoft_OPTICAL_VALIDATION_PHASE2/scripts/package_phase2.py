"""Index full local artifacts and optionally stage the reproducible repository subset."""
import argparse
from datetime import datetime,timezone,timedelta
import json
from pathlib import Path
import shutil

from convergence_runs import ROOT
import run_rsoft as rs
from summarize import csv_table


def published(rel):
    p=Path(rel)
    if p.parts[:2] in (("00_baseline_audit","reference_fields"),("00_baseline_audit","reference_geometry")):
        return True
    if p.name==".gitattributes" or p.suffix in (".md",".csv",".py",".ind",".pdf",".png",".mon",".tmn"):
        return True
    return p.suffix==".json" or p.name in {"log.txt","stdout.log","stderr.log","mpiexeclog.txt"}


def execution_index():
    items=[]
    for p in sorted(ROOT.rglob("execution.json")):
        data=json.loads(p.read_text(encoding="utf-8"))
        items.append(dict(record=p.relative_to(ROOT).as_posix(),success=data.get("success"),
                          returned=data.get("return_code"),duration_s=data.get("time_s"),
                          peak_launcher_or_process_bytes=data.get("peak_working_set_bytes"),
                          timeout=data.get("timed_out"),cancelled=data.get("cancelled"),
                          reason=data.get("cancellation_reason",""),errors=" | ".join(data.get("solver_errors",[]))))
    csv_table(ROOT/"logs"/"execution_index.csv",items)
    return items


def manifest():
    runs=execution_index()
    entries={}
    for n in sorted(ROOT.rglob("*")):
        if not n.is_file() or n.name=="MANIFEST.json" or "__pycache__" in n.parts or n.suffix==".tmp":
            continue
        rel=n.relative_to(ROOT).as_posix()
        a=n.stat()
        h=rs.digest(n)
        b=n.stat()
        if a.st_size!=b.st_size or a.st_mtime_ns!=b.st_mtime_ns:
            raise ValueError(f"Active file changed during publication inventory: {n}")
        entries[rel]={"bytes":a.st_size,"sha256":h,"in_repository":published(rel)}
    rs.write_json(ROOT/"MANIFEST.json",{
        "scope":"Phase 2 native RSoft 2020.03 and derived data",
        "date_local":datetime.now(timezone(timedelta(hours=8))).isoformat(),
        "executions":len(runs),"files":entries})
    return entries


def stage(repo,entries):
    dest=repo/"experiments"/ROOT.name
    dest.mkdir(parents=True,exist_ok=True)
    for rel,m in entries.items():
        if m["in_repository"]:
            source=ROOT/rel
            if rs.digest(source)!=m["sha256"]:
                raise ValueError(f"Artifact changed after inventory: {rel}")
            target=dest/rel
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(source,target)
    shutil.copyfile(ROOT/"MANIFEST.json",dest/"MANIFEST.json")
    entries=[m["bytes"] for m in entries.values() if m["in_repository"]]
    print(f"Staged {len(entries)+1} artifacts including manifest; payload {sum(entries)} bytes")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--checkout",type=Path)
    a=ap.parse_args()
    entries=manifest()
    if a.checkout:
        stage(a.checkout.resolve(),entries)
