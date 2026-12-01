"""Hash native and derived files, publish light data, and archive large raw fields locally."""
import argparse
from datetime import datetime,timezone,timedelta
import json
from pathlib import Path
import re
import shutil
from zipfile import ZipFile,ZIP_DEFLATED

from convergence_runs import ROOT
import run_rsoft as rs
from summarize import csv_table


def published(path):
    rel=path.relative_to(ROOT)
    if rel.parts[:2] in (("00_baseline_audit","reference_fields"),("00_baseline_audit","reference_geometry")):
        return True
    if rel.name in {".gitattributes","PAUSED"}:
        return True
    if (rel.parts[0] == "01_fullwave_solver_audit" and rel.parts[1].startswith("phasor_")
            and re.fullmatch(r"out_m\d+_f\d+_[eh][xyz]\.(?:dat|pcs)", rel.name)):
        return True
    if rel.suffix in {".md",".csv",".py",".ind",".pdf",".png",".mon",".tmn",".ptm",".json",".dataindex"}:
        return True
    return rel.name in {"log.txt","stdout.log","stderr.log","mpiexeclog.txt"}


def executions():
    rows=[]
    unfinished=set()
    for p in sorted(ROOT.rglob("execution.json")):
        data=json.loads(p.read_text(encoding="utf-8"))
        if "success" not in data:
            unfinished.add(p.parent)
        native = p.with_name("log.txt")
        log = native.read_text(errors="replace") if native.is_file() else ""
        grid=re.search(r"FDTD grid info: NX=(\d+) NY=(\d+) NZ=(\d+), NT=(\d+)",log)
        step=re.search(r"FDTD Auto Time Step = ([0-9.eE+-]+)",log)
        rank=[float(k) for k in re.findall(r"estimated simulation memory usage: ([0-9.]+) MB",log)]
        rows.append(dict(record=p.relative_to(ROOT).as_posix(),success=data.get("success"),
                         return_code=data.get("return_code"),duration_s=data.get("time_s"),
                         peak_launcher_or_process_bytes=data.get("peak_working_set_bytes"),
                         sampled_mpi_rank_aggregate_rss_bytes=data.get("sampled_mpi_rank_aggregate_rss_bytes"),
                         native_estimated_rank_memory_mb=sum(rank) if rank else None,
                         timed_out=data.get("timed_out"), nx=grid[1] if grid else None,
                         ny=grid[2] if grid else None,nz=grid[3] if grid else None,
                         nt=grid[4] if grid else None,auto_timestep_ct_um=step[1] if step else None,
                         errors=" | ".join(data.get("solver_errors",[]))))
    csv_table(ROOT/"logs"/"execution_index.csv",rows)
    return rows,unfinished


def inventory(exclude):
    records={}
    for path in sorted(ROOT.rglob("*")):
        if (not path.is_file() or path.name=="MANIFEST.json" or path.suffix in {".tmp",".lock"}
                or "__pycache__" in path.parts or path.parent in exclude and path.name!="design.ind"):
            continue
        if path.name=="success.json":
            attempt=json.loads(path.read_text(encoding="utf-8"))["attempt"]
            if path.parent/attempt in exclude:
                continue

        a=path.stat()
        digest=rs.digest(path)
        b=path.stat()
        if (a.st_size,a.st_mtime_ns)!=(b.st_size,b.st_mtime_ns):
            raise ValueError(f"File changed during inventory: {path}")
        rel=path.relative_to(ROOT).as_posix()
        public=published(path)
        if (path.parent/"INTERRUPTED.json").is_file() and path.name not in {"INTERRUPTED.json","execution.json","design.ind","log.txt","stdout.log","stderr.log","mpiexeclog.txt"}:
            public=False
        if public and a.st_size >= 95*2**20:
            public=False
        records[rel]=dict(bytes=a.st_size,sha256=digest,in_repository=public)
    return records


def archive(path, entries, inherited=None):
    inherited = inherited or {}
    fields=[rel for rel, m in entries.items() if not m["in_repository"] and m!=inherited.get(rel)]
    temp=path.with_suffix(".partial.zip")
    with ZipFile(temp,"w",compression=ZIP_DEFLATED,compresslevel=1,allowZip64=True) as z:
        for rel in fields:
            z.write(ROOT/rel,rel)
    with ZipFile(temp) as z:
        if set(z.namelist()) != set(fields) or z.testzip() is not None:
            raise ValueError("Raw optical archive did not pass verification")
    temp.replace(path)
    return dict(name=path.name,sha256=rs.digest(path),bytes=path.stat().st_size,members=len(fields))


def stage(repo,entries):
    checkout=repo/"experiments"/ROOT.name
    checkout.mkdir(parents=True,exist_ok=True)
    for rel,m in entries.items():
        if not m["in_repository"]:
            continue
        src=ROOT/rel
        if rs.digest(src)!=m["sha256"]:
            raise ValueError(f"File changed after indexing: {rel}")
        target=checkout/rel
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src,target)
    shutil.copyfile(ROOT/"MANIFEST.json",checkout/"MANIFEST.json")
    return sum(m["bytes"] for m in entries.values() if m["in_repository"])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--checkout",type=Path)
    p.add_argument("--archive",type=Path)
    p.add_argument("--archive-base-manifest",type=Path)
    args=p.parse_args()
    (ROOT/".gitattributes").write_bytes(b"* -text\n")
    runs,unfinished=executions()
    entries=inventory(unfinished)
    base=json.loads(args.archive_base_manifest.read_text(encoding="utf-8")) if args.archive_base_manifest else {}
    bundle=archive(args.archive,entries,base.get("files")) if args.archive else None
    if base and bundle:
        bundle={"base":base["archived_native_outputs"],"overlay":bundle,"order":"Extract base first and overlay second."}
    rs.write_json(ROOT/"MANIFEST.json",dict(scope="Phase 3 native RSoft 2020.03 and derived data",
                  date_local=datetime.now(timezone(timedelta(hours=8))).isoformat(),attempts=len(runs),
                  archived_native_outputs=bundle,
                  unfinished_without_raw_results=sorted(p.relative_to(ROOT).as_posix() for p in unfinished),
                  files=entries))
    if args.checkout:
        print(f"Staged {stage(args.checkout,entries)} bytes across {sum(m['in_repository'] for m in entries.values())} files.")


if __name__=="__main__":
    main()



