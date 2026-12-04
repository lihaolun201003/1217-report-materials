"""Drain only the remaining regular P0 grid cases after the 90-degree retry."""
import json
import msvcrt
from pathlib import Path
import subprocess
import sys
import time

import psutil

root, study, history, install = map(Path, sys.argv[1:])
scripts = study / "04_mesh_convergence"
sys.path.insert(0, str(scripts))
from p0_run import MATRIX, case_name

complete = {"new_native", "strict_history", "mixed_native_strict_history"}


def paused():
    return (root / "PAUSED").exists()


def state(name):
    filename = root / "state" / f"{name}.json"
    return json.loads(filename.read_text(encoding="utf-8")) if filename.is_file() else {}


def idle():
    with (root / "p0.lock").open("r+b") as mutex:
        try:
            msvcrt.locking(mutex.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            return False
        return not any(
            (process.info["name"] or "").casefold() in {"fullwave.exe", "fwmpirun.exe", "mpiexec.exe"}
            for process in psutil.process_iter(["name"])
        )


def invoke(script, *args):
    subprocess.run([sys.executable, "-B", str(scripts / script), *map(str, args)], check=True)


print("Checking that the P0 solver slot is idle", flush=True)
while not idle():
    if paused():
        raise SystemExit("P0 has a pause marker")
    time.sleep(10)

for angle, grid in [(a, g) for a, g in MATRIX if g == .32]:
    if paused():
        raise SystemExit("P0 has a pause marker")
    name = case_name(angle, grid)
    # The separate 90-degree retry is audited here even if it was resource-limited.
    if grid != .10 and state(name).get("status") not in complete:
        while not idle():
            if paused():
                raise SystemExit("P0 has a pause marker")
            time.sleep(10)
        print(f"Dispatch {name}", flush=True)
        invoke("p0_run.py", "--native-root", root, "--history", history, "--install", install,
               "--measured-cpu-profile", "--cases", name)
    invoke("p0_export.py", "--native-root", root)
    invoke("p0_verify.py", "--native-root", root, "--history", history)
    print(f"Verified ledger for {name}: {state(name).get('status')}", flush=True)
print("Regular P0 queue drained", flush=True)
