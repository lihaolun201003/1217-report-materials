"""Serial B scheduler; preserve prior checkpoint fields and stop at attempt boundaries."""
import argparse
import csv
import json
import msvcrt
import os
import subprocess
import sys

from native_b import ROOT, PHASE, event, scheduler_signal, utc, write_json

SIGNAL = PHASE / "scheduler_B.signal"
JOBS = {
    "plan": ["geometry_b.py"],
    "native": ["native_b.py"],
    "calibration": ["calibrate_b.py"],
    "pilot": ["local_b.py", "pilot"],
    "refine": ["local_b.py", "refine"],
    "scan": ["local_b.py", "scan"],
    "field": ["field_check_b.py"],
    "aggregate": ["aggregate_b.py"],
}

def set_status(status, step, **details):
    path = PHASE / "checkpoint.json"
    state = json.loads(path.read_text(encoding="utf-8-sig"))
    task = state.setdefault("task_B", {})
    task.update({"status": status, "step": step, "updated_utc": utc(), **details})
    write_json(path, state)

def alive(pid):
    if pid is None:
        return False
    import psutil
    try:
        process = psutil.Process(pid)
        return process.is_running() and "scheduler_b.py" in " ".join(process.cmdline())
    except (psutil.Error, TypeError):
        # Another execution sandbox may not be able to inspect the saved PID.
        return None

def execute(group, restart):
    with (ROOT / ".scheduler.lock").open("a+b") as lock:
        lock.seek(0)
        try:
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            raise SystemExit("B scheduler already has a live lock")
        if restart and SIGNAL.exists():
            SIGNAL.unlink()
        steps = list(JOBS) if group == "all" else [group]
        for step in steps:
            signal = scheduler_signal()
            if signal:
                set_status(signal, step, scheduler_pid=None)
                return 75
            set_status("running", step, scheduler_pid=os.getpid())
            env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
                   "PYTHONDONTWRITEBYTECODE": "1"}
            code = subprocess.call([sys.executable, "-B", "-u", *JOBS[step]], cwd=ROOT, env=env)
            if code or scheduler_signal():
                status = scheduler_signal() or ("deferred" if code == 75 else "failed")
                set_status(status, step, scheduler_pid=None, last_exit_code=code)
                event("scheduler", status, detail=step)
                return code or 75
        details = {}
        if steps[-1] == "aggregate":
            result = json.loads((ROOT / "B_coverage_and_validation.json").read_text(encoding="utf-8"))
            details.update(scientific_status=result["scientific_status"],
                           evidence_counts=result["evidence_counts"],
                           summary="B_planar_single_arc/B_coverage_and_validation.json")
        set_status("finished" if steps[-1] == "aggregate" else "step_finished", steps[-1],
                   scheduler_pid=None, last_exit_code=0, **details)
        return 0

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "resume", "pause", "stop", "status"))
    parser.add_argument("group", nargs="?", choices=("all", *JOBS), default="all")
    args = parser.parse_args()
    if args.action in ("pause", "stop"):
        temp = SIGNAL.with_suffix(f".{os.getpid()}.tmp")
        temp.write_text(args.action, encoding="ascii")
        temp.replace(SIGNAL)
        print(f"{args.action} requested for B")
        return 0
    if args.action == "status":
        state = json.loads((PHASE / "checkpoint.json").read_text(encoding="utf-8-sig")).get("task_B", {})
        telemetry = PHASE / "resource_usage.csv"
        last = None
        if telemetry.is_file():
            with telemetry.open(encoding="utf-8", newline="") as stream:
                for item in csv.DictReader(stream):
                    if item["stage"] == "B":
                        last = item
        print(json.dumps({"checkpoint": state, "live_scheduler": alive(state.get("scheduler_pid")),
                          "signal": scheduler_signal(), "latest_recorded_resource_sample": last}, indent=2))
        return 0
    return execute(args.group, args.action == "resume")

if __name__ == "__main__":
    raise SystemExit(main())

