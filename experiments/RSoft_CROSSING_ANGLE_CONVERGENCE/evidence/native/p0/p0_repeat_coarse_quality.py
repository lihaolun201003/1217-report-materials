"""Replay a representative rejected condition at each affected coarse spacing."""
import json
from pathlib import Path
import subprocess
import sys

import psutil

root, study, history, install = map(Path, sys.argv[1:])
scripts = study / "04_mesh_convergence"
sys.path.insert(0, str(scripts))
from p0_run import read_json, rs
from p0_verify import windows

active_names = {"fullwave.exe", "fwmpirun.exe", "mpiexec.exe"}
if any((p.info["name"] or "").lower() in active_names for p in psutil.process_iter(["name"])):
    raise SystemExit("FullWAVE is still active")
repeat = root / "quality-repeat"
for cid in ("a60_g0.30", "a60_g0.32"):
    if (root / "PAUSED").exists():
        raise SystemExit("P0 has a pause marker")
    ledger = root / "state" / f"{cid}.json"
    original = read_json(ledger)
    if original["status"] != "failed_quality":
        continue
    subprocess.run([sys.executable, "-B", str(scripts / "p0_run.py"), "--native-root", str(repeat),
                    "--history", str(history), "--install", str(install), "--cases", cid], check=True)
    diagnostic = read_json(repeat / "state" / f"{cid}.json")
    variants = {}
    for role, item in diagnostic["variants"].items():
        evidence = repeat / "runs" / item["evidence_path"]
        old = original["variants"][role]
        assert item["input_sha256"] == old["input_sha256"]
        assert item["mpi_ranks"] == old["mpi_ranks"] == 4
        assert item["logical_cpu_affinity"] == old["logical_cpu_affinity"]
        assert item["time_step_ct_um"] == old["time_step_ct_um"]
        meta = read_json(evidence / "execution.json")
        assert meta["success"]
        assert all(rs.digest(evidence / name) == sha for name, sha in item["output_sha256"].items())
        readings = windows(evidence / "out.tmn")
        variants[role] = dict(evidence_path=evidence.relative_to(root).as_posix(),
                              input_sha256=item["input_sha256"], output_sha256=item["output_sha256"],
                              mpi_ranks=item["mpi_ranks"], time_step_ct_um=item["time_step_ct_um"],
                              final_ct_um=item["final_ct_um"], execution_seconds=item["execution_seconds"],
                              center_incident_tail_early=[win[19] for win in readings],
                              monitor_sha_matches_original=item["output_sha256"]["out.tmn"] == old["output_sha256"]["out.tmn"])
    record = dict(status="native_quality_repeat", outcome=diagnostic["status"],
                  reason=diagnostic.get("reason", ""), variants=variants)
    if record not in original["attempt_history"]:
        original["attempt_history"].append(record)
        rs.write_json(ledger, original)
    print(cid, json.dumps(record), flush=True)

