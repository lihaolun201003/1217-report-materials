"""Dispatch the revised P1 allowlist through the existing audited native pair engine."""

import argparse
from contextlib import contextmanager
from decimal import Decimal
import json
import msvcrt
from pathlib import Path
import subprocess
import sys
from threading import Event
import time

import psutil

from p1_batch import verify_and_publish
from p1_first_wave import native_preflight
from p1_prep import P0_STUDY, decks_for, file_digest, json_digest, matrix, require, verify_local_inputs
from p1_scope import (
    CONTROL, HERE, PAUSE, PAUSE_CONTENT, PINNED_COMPLETE,
    P1_NATIVE, REQUEST, native_processes, now, read, snapshot, write,
)

WORKTREE = HERE.parents[2]
WAIT = Event()
PROCESS_OPTIONS = {"creationflags": subprocess.CREATE_NO_WINDOW, "cwd": WORKTREE}
RETRY_AFTER = {"native_command_failed": 30 * 60, "failed_quality": 24 * 3600}


@contextmanager
def exclusive(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+b") as handle:
        if not handle.tell():
            handle.write(b"0")
            handle.flush()
        handle.seek(0)
        msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        try:
            yield
        finally:
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)


def wait_for_legacy():
    request = read(REQUEST)
    require(request is not None, "No recorded legacy handoff request")
    try:
        legacy = psutil.Process(request["legacy_pid"])
        if legacy.create_time() == request["legacy_created"]:
            print(f"Waiting for the legacy queue process {legacy.pid} to drain", flush=True)
            legacy.wait()
    except psutil.NoSuchProcess:
        pass


def release_takeover_marker():
    require(not native_processes(), "Another native process is present at takeover")
    # Queue and native locks are separately checked because a worker can have
    # exited before its parent finishes replaying and committing the pair.
    with exclusive(P1_NATIVE / "p1.lock"):
        if PAUSE.exists():
            boundary = read(CONTROL / "boundary.json", {})
            require(boundary.get("legacy_pid") == read(REQUEST)["legacy_pid"]
                    and PAUSE.read_text(encoding="utf-8") == PAUSE_CONTENT,
                    "An unrelated operator pause is present")
            PAUSE.unlink()


def queue_order(row):
    case = row["case_id"]
    prior = row["prior_dispatch"] or {}
    angle, grid = Decimal(row["angle_deg"]), Decimal(row["grid_um"])
    if row["status"] in {"failed_attempt", "interrupted"} and prior.get("returncode") != 75:
        priority = 0
    elif row["group"] == "fine":
        priority = 1
    elif angle == 40:
        priority = 2
    elif 55 <= angle <= 65:
        priority = 3
    elif row["stage"] == "integer_1":
        priority = 5
    else:
        priority = 4
    return priority, abs(angle - 60), -grid, row["order"], case


def candidates(report, ledger):
    def eligible(row):
        if row["phase"] != "P1" or row["scope"] != "current" or row["status"] in PINNED_COMPLETE:
            return False
        if row["status"] in {"running", "evidence_rejected", "native_complete_awaiting_archive"}:
            return False
        attempt = ledger.get(row["key"], {})
        if attempt.get("status") == "running" and native_processes():
            return False
        delay = RETRY_AFTER.get(attempt.get("status"), 0)
        return time.time() >= attempt.get("finished_epoch", 0) + delay
    return sorted(filter(eligible, report["queue"]), key=queue_order)


def case_identity(row, fingerprint, config):
    _, variants = decks_for(row, fingerprint)
    extraction = config["source_sha256_normalized_lf"]
    return json_digest(dict(solver=config["solver"], variants=variants, inputs=fingerprint,
        model=config["model"], extraction=extraction)), variants


def save_status(report, attempts, admission=None):
    report["coordinator"] = dict(
        pid=psutil.Process().pid,
        mode="exclusive_4_mpi_single_pair",
        native_concurrency_pilot="awaiting_measured_headroom_and_verified_concurrent_licence",
        measured_concurrent_licence=None,
        admission=admission,
    )
    report["attempts"] = attempts
    write(CONTROL / "status.json", report)


def dispatch(args, row, config, ledger, report):
    case, key = row["case_id"], row["key"]
    identity, variants = case_identity(row, config["input_fingerprint"], config)
    log_root = P1_NATIVE / "dispatch"
    log_root.mkdir(exist_ok=True)
    log = log_root / (f"{case}-coordinated-{time.time_ns()}.log")
    attempt = dict(
        status="running", fingerprint=identity, variants=variants,
        started_utc=now(), log=log.relative_to(P1_NATIVE).as_posix(),
    )
    prior = ledger.get(key)
    if prior:
        attempt["previous_attempt"] = {k: v for k, v in prior.items() if k != "previous_attempt"}
    argv = [sys.executable, "-B", str(HERE / "p1_first_wave.py"), "--case", case,
            "--dispatch", "--window-released", "--coordinated"]
    for name in ("p0_manifest", "p0_native", "history", "install", "fields"):
        argv += ["--" + name.replace("_", "-"), str(getattr(args, name))]
    with exclusive(CONTROL / "locks" / (identity + ".lock")), log.open("xb") as output:
        begin = time.monotonic()
        with subprocess.Popen(argv, stdout=output, stderr=subprocess.STDOUT, **PROCESS_OPTIONS) as worker:
            attempt["worker_pid"] = worker.pid
            ledger[key] = attempt
            write(CONTROL / "attempts.json", ledger)
            selected = next(item for item in report["queue"] if item["key"] == key)
            selected["status"] = "running"
            report["stages"]["P1"]["current_dispatch"] = dict(
                case_id=case, worker_pid=worker.pid, started_utc=attempt["started_utc"])
            save_status(report, ledger)
            print(f"{case}: paired native worker PID {worker.pid}", flush=True)
            returncode = worker.wait()
        observed = read(P1_NATIVE / "state" / (case + ".json"), {})
        attempt.update(status="native_pair_returned" if returncode == 0 else
                       "failed_quality" if observed.get("status") == "failed_quality" else
                       "native_command_failed",
                       finished_utc=now(), finished_epoch=time.time(), elapsed_s=round(time.monotonic() - begin, 3),
                       returncode=returncode, log_sha256=file_digest(log),
                       native_status=observed.get("status"), native_reason=observed.get("reason"))
        write(CONTROL / "attempts.json", ledger)
    result = verify_and_publish(args)
    attempt["archive_status"] = result[case]
    archived = next(row for row in read(HERE / "p1_native_checkpoint.json")["cases"]
                    if row["case_id"] == case)
    attempt["native_role_seconds_including_reuse"] = {
        role: evidence.get("execution", {}).get("time_s")
        for role, evidence in archived.get("variants", {}).items()
    }
    write(CONTROL / "attempts.json", ledger)
    print(f"{case}: {attempt['archive_status']} worker elapsed {attempt['elapsed_s']:.1f} s", flush=True)


def run(args):
    config = read(HERE / "p1_config_lock.json")
    verify_local_inputs(args, config["input_fingerprint"])
    with exclusive(CONTROL / "native_coordinator.lock"):
        wait_for_legacy()
        with exclusive(P1_NATIVE / "queue.lock"):
            release_takeover_marker()
            ready_for_cases(args, config)


def ready_for_cases(args, config):
    ledger = read(CONTROL / "attempts.json", {})
    verify_and_publish(args)
    backoff = 30
    while True:
        report = snapshot()
        plan = candidates(report, ledger)
        if not plan:
            save_status(report, ledger)
            print("No admitted P1 work is currently available", flush=True)
            if not args.watch or all(r["status"] in PINNED_COMPLETE or r["scope"] != "current"
                                     for r in report["queue"] if r["phase"] == "P1"):
                return
        if not report["native_processes"] and not PAUSE.exists():
            admissions = {}
            for row in plan:
                grid = row["grid_um"]
                if grid not in admissions:
                    admissions[grid] = native_preflight(Decimal(grid), config["dispatch_profile"])
                if admissions[grid]["ready"]:
                    dispatch(args, row, config, ledger, report)
                    save_status(snapshot(), ledger)
                    if not args.watch:
                        return
                    backoff = 30
                    break
            else:
                save_status(report, ledger, admissions)
                if not args.watch:
                    return
                WAIT.wait(backoff)
                backoff = min(300, 2 * backoff)
        elif args.watch:
            save_status(report, ledger)
            WAIT.wait(backoff)
            backoff = min(300, 2 * backoff)
        else:
            save_status(report, ledger)
            return


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--p0-manifest", type=Path, default=P0_STUDY / "simulation_manifest.json")
    for name in ("p0-native", "history", "install", "fields"):
        ap.add_argument("--" + name, type=Path)
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--watch", action="store_true")
    ap.add_argument("--commit", action="store_true")
    args = ap.parse_args()
    args.publish = False
    if args.run:
        if any(getattr(args, key) is None for key in ("p0_native", "history", "install", "fields")):
            ap.error("A running coordinator needs the same evidence, install and field roots as the legacy queue")
        run(args)
    else:
        report = snapshot()
        plan = candidates(report, {})
        allowed = {row["case_id"]: row for row in matrix()}
        require(all(item["case_id"] in allowed for item in plan), "Dispatch outside the historical matrix")
        lock = read(HERE / "p1_config_lock.json")
        first = [dict(case_id=row["case_id"], fingerprint=case_identity(row, lock["input_fingerprint"], lock)[0])
                 for row in plan[:6]]
        print(json.dumps(dict(dry_run=True, native_launches=0, queued=len(plan), first=first,
                              stages=report["stages"]), indent=2))


if __name__ == "__main__":
    main()
