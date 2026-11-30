"""Record a time-stamped per-run aggregate process RSS sampling point."""
from collections import defaultdict
from datetime import datetime,timezone
from pathlib import Path
import time

import psutil

from convergence_runs import ROOT
from run_rsoft import write_json


def main():
    pids=defaultdict(list)
    for p in psutil.process_iter(["name"]):
        if p.info["name"].casefold() not in {"fullwave.exe","bsimw32.exe","fwmpirun.exe"}:
            continue
        try:
            c=Path(p.cwd()).resolve().relative_to(ROOT.resolve())
            pids[c.as_posix()].append(dict(pid=p.pid,program=p.name(),rss_bytes=p.memory_info().rss))
        except (psutil.AccessDenied,psutil.NoSuchProcess,ValueError):
            continue
    if pids:
        out=ROOT/"logs"/"resource_samples"
        out.mkdir(exist_ok=True)
        write_json(out/f"rss-{time.time_ns()}.json",
               dict(utc=datetime.now(timezone.utc).isoformat(),system_available_bytes=psutil.virtual_memory().available,
                    processes=pids,aggregate_rss_bytes={k:sum(p["rss_bytes"] for p in v) for k,v in pids.items()}))


if __name__=="__main__":
    main()

