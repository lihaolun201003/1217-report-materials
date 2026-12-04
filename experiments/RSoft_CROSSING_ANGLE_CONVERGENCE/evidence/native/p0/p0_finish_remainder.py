"""Continue only the outstanding P0 matrix once the priority fine queue drains."""
import json
import msvcrt
from pathlib import Path
import subprocess
import sys
import time

import psutil

root, history, install = map(Path,sys.argv[1:4])
worktree = Path(sys.argv[4])
study = worktree / "experiments/RSoft_CROSSING_ANGLE_CONVERGENCE"
tools = study / "04_mesh_convergence"
sys.path.insert(0, str(tools))
from p0_run import MATRIX, case_name

completed = {"new_native", "strict_history", "mixed_native_strict_history"}
priority = {"a60_g0.10", "a75_g0.10", "a60_g0.08", "a75_g0.08"}


def state(name):
    path = root / "state" / f"{name}.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}


def available():
    with (root / "p0.lock").open("r+b") as lock:
        lock.seek(0)
        try:
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            return False
        return not any((p.info["name"] or "").casefold() in ("fullwave.exe", "fwmpirun.exe")
                       for p in psutil.process_iter(["name"]))


print("Waiting for the priority P0 fine queue to drain", flush=True)
while not all(state(name).get("status") not in (None, "running", "not_run", "native_reference_only")
              for name in priority) or not available():
    if (root / "PAUSED").exists():
        raise SystemExit("P0 has a pause marker")
    time.sleep(10)
print("Priority P0 queue drained; continuing outstanding P0 cases", flush=True)
common = ["--native-root", str(root), "--history", str(history), "--install", str(install)]
run = [sys.executable, "-B", str(tools / "p0_run.py"), *common, "--measured-cpu-profile"]
coarse = [sys.executable, "-B", str(tools / "p0_cpu_light_probe.py"), *common]
export = [sys.executable, "-B", str(tools / "p0_export.py"), "--native-root", str(root)]
verify = [sys.executable, "-B", str(tools / "p0_verify.py"), "--native-root", str(root), "--history", str(history)]
probe = root / "cpu_benchmark/a45_g0.24_concurrency.json"
qualified = probe.is_file() and json.loads(probe.read_text())["decision"] == "improved_throughput"
for angle, grid in MATRIX:
    if (root / "PAUSED").exists():
        break
    name = case_name(angle, grid)
    if name in priority or state(name).get("status") in completed:
        continue
    if qualified and grid >= .24 and available():
        result = subprocess.run(coarse + ["--production", "--angle", str(angle), "--grid", str(grid)], cwd=worktree)
        outcome = root / "cpu_benchmark" / f"{name}_concurrency.json"
        if outcome.is_file() and json.loads(outcome.read_text())["decision"].endswith("under_memory_pressure"):
            qualified = False
    if state(name).get("status") not in completed:
        subprocess.run(run + ["--cases", name], cwd=worktree, check=True)
    subprocess.run(export, cwd=worktree, check=True)
    subprocess.run(verify, cwd=worktree, check=True)
print("P0 outstanding dispatches finished. Check the final ledger and resource conditions.", flush=True)
