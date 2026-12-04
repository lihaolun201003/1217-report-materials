import csv, ctypes, json, sys, time
from ctypes import wintypes
from datetime import datetime, timezone
from pathlib import Path
import psutil

class PerformanceInfo(ctypes.Structure):
    _fields_ = [("size", wintypes.DWORD)] + [(name, ctypes.c_size_t) for name in (
        "commit_total", "commit_limit", "commit_peak", "physical_total", "physical_available",
        "system_cache", "kernel_total", "kernel_paged", "kernel_nonpaged", "page_size"
    )] + [("handles", wintypes.DWORD), ("processes", wintypes.DWORD), ("threads", wintypes.DWORD)]

root = Path(sys.argv[1]).resolve(strict=True)
dest = root / "p0_shared_host.csv"
fields = ("snapshot_utc", "case_id", "variant", "cpu_percent", "phys_available_bytes",
          "system_commit_bytes", "system_commit_limit_bytes", "pagefile_used_bytes",
          "fullwave_processes", "fullwave_rss_bytes", "beamprop_processes", "beamprop_rss_bytes")
terminal = {"new_native", "strict_history", "mixed_native_strict_history", "resource_deferred",
            "failed_native", "failed_dispatch", "failed_trace", "failed_quality"}
had_samples = dest.is_file() and dest.stat().st_size > 0
with dest.open("a", newline="", encoding="utf-8") as stream:
    writer = csv.DictWriter(stream, fields)
    if not had_samples:
        writer.writeheader()
    stream.flush()
    while True:
        status = [json.loads(p.read_text(encoding="utf-8")) for p in (root/"state").glob("*.json")]
        jobs = dict(fullwave_exe=[0, 0], bsimw32_exe=[0, 0])
        for proc in psutil.process_iter(["name","memory_info"]):
            key = (proc.info["name"] or "").lower().replace(".", "_")
            if key in jobs:
                jobs[key][0] += 1
                item = proc.info["memory_info"]
                if item:
                    jobs[key][1] += item.rss
        if len(status) == 40 and all(x["status"] in terminal for x in status) and jobs["fullwave_exe"][0] == 0:
            break
        current = next((x for x in status if x["status"] == "running"), {})
        perf = PerformanceInfo()
        perf.size = ctypes.sizeof(perf)
        good = ctypes.windll.psapi.GetPerformanceInfo(ctypes.byref(perf), perf.size)
        writer.writerow(dict(snapshot_utc=datetime.now(timezone.utc).isoformat(),
                             case_id=current.get("case_id",""), variant=current.get("active_variant",""),
                             cpu_percent=psutil.cpu_percent(interval=1),
                             phys_available_bytes=psutil.virtual_memory().available,
                             system_commit_bytes=perf.commit_total*perf.page_size if good else None,
                             system_commit_limit_bytes=perf.commit_limit*perf.page_size if good else None,
                             pagefile_used_bytes=psutil.swap_memory().used,
                             fullwave_processes=jobs["fullwave_exe"][0], fullwave_rss_bytes=jobs["fullwave_exe"][1],
                             beamprop_processes=jobs["bsimw32_exe"][0], beamprop_rss_bytes=jobs["bsimw32_exe"][1]))
        stream.flush()
        time.sleep(14)
