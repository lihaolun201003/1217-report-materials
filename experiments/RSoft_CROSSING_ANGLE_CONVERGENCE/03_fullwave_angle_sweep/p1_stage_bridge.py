"""Release explicitly selected P3 roles under the coordinator's existing slot."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import time

import psutil

from p1_scope import CONTROL, HERE, native_processes, now, other_study, read, write

P3_STUDY = other_study("P3")
P3_FOLDER = P3_STUDY / "06_boundary_time_port_controls"
P3_ENVELOPE = P3_FOLDER / "p3_coordinator_envelope.json"
RELEASE = CONTROL / "p3_release.json"
P3_PROGRESS = CONTROL / "p3_runtime.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def assert_coordinator_parent():
    parent = psutil.Process().parent()
    command = parent.cmdline()
    dispatcher = HERE / "p1_dispatch.py"
    if "--run" not in command or not any(
            Path(arg).resolve() == dispatcher for arg in command if arg.endswith("p1_dispatch.py")):
        raise ValueError("P3 release requires the live P1 coordinator parent")


def maybe_dispatch_p3(args):
    release = read(RELEASE)
    if not release:
        return
    expected = release["envelope_sha256"]
    if digest(P3_ENVELOPE) != expected:
        print("P3 envelope changed; coordinator review required", flush=True)
        return
    envelope = read(P3_ENVELOPE)
    cid = release["case_id"]
    if cid not in envelope["queue"]["light_first_wave"]:
        raise ValueError("P3 release is outside the approved first wave")
    row = envelope["cases"][cid]
    if row["readiness"] != "candidate_ready":
        raise ValueError("P3 case prerequisites changed")
    interface = envelope["release_interface"]
    worker = P3_STUDY / interface["script"]
    if worker.parent != P3_FOLDER or digest(worker) != release["worker_sha256"]:
        raise ValueError("P3 worker differs from its reviewed release")
    phase_root = P3_STUDY / envelope["native_root_from_study"]
    progress = read(P3_PROGRESS, {})
    for role in ("control", "pair"):
        if row["roles"][role]["disposition"] != "needs_native":
            continue
        key = f"{cid}:{role}"
        state = read(phase_root / "state" / (cid + ".json"), {})
        prior = progress.get(key, {})
        if key in progress and prior.get("status") not in {"resource_deferred"}:
            if prior["status"] == "worker_returned" and prior["returncode"] == 0:
                continue
            if prior["status"] == "running" and state.get("variants", {}).get(role):
                continue
            print(f"{key}: prior incomplete or failed release needs evidence review", flush=True)
            return
        if native_processes():
            return
        command = [sys.executable, "-B", str(worker), "--case", cid, "--role", role,
                   "--install", str(args.install), "--history", str(args.history)]
        options = dict(cwd=P3_STUDY.parents[1], creationflags=subprocess.CREATE_NO_WINDOW)
        probe = subprocess.run(command, capture_output=True, encoding="utf-8", timeout=90, **options)
        if probe.returncode != 0:
            print(f"{key}: dry-run rejected {probe.stderr[-1200:]}", flush=True)
            return
        sample = json.loads(probe.stdout)
        if not sample["case_dependencies_met"] or not sample["admission"]["eligible"]:
            progress[key] = dict(status="resource_deferred", observed_utc=now(), preflight=sample)
            write(P3_PROGRESS, progress)
            return
        if native_processes():
            return
        if interface["launch_flag"] != "--coordinator-release":
            raise ValueError("P3 launch interface changed")
        log = CONTROL / f"p3-{cid}-{role}-{time.time_ns()}.log"
        start = time.monotonic()
        item = dict(status="running", started_utc=now(), log=str(log.relative_to(CONTROL)),
                    envelope_sha256=expected, input_sha256=row["roles"][role]["input_sha256"],
                    preflight=sample["admission"])
        with log.open("xb") as output, subprocess.Popen(command + [interface["launch_flag"]],
                                                        stdout=output, stderr=subprocess.STDOUT,
                                                        **options) as proc:
            item["worker_pid"] = proc.pid
            progress[key] = item
            write(P3_PROGRESS, progress)
            print(f"P3 {cid} {role}: coordinator released worker PID {proc.pid}", flush=True)
            code = proc.wait()
        state = read(phase_root / "state" / (cid + ".json"), {})
        item.update(status="worker_returned", finished_utc=now(), returncode=code,
                    elapsed_s=round(time.monotonic() - start, 3), log_sha256=digest(log),
                    result_status=state.get("status"), evidence=state.get("variants", {}).get(role))
        write(P3_PROGRESS, progress)
        if code:
            return
