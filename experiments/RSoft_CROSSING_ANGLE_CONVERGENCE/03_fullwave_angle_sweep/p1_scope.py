"""Current research admission and lossless reconciliation with the historical matrices."""

from collections import Counter
import csv
from datetime import datetime, timezone
from decimal import Decimal
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import sys

import psutil

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
HOST = STUDY.parents[2]
P1_NATIVE = HERE / "_p1_generated" / "native"
CONTROL = HERE / "_p1_generated" / "coordinator"
REQUEST = P1_NATIVE / "coordinator_takeover.json"
PAUSE = P1_NATIVE / "PAUSED"
PAUSE_CONTENT = "P1 coordinator boundary takeover\n"
NATIVE_NAMES = {
    "fullwave.exe", "fwmpirun.exe", "bsimw32.exe", "beamprop.exe", "femsim.exe",
    "mpiexec.exe", "hydra_service.exe",
}
PINNED_COMPLETE = {"p1_matched_verified", "p0_reuse_verified"}
P0_COMPLETE = {"new_native", "strict_history", "mixed_native_strict_history"}
ANCHORS = {45, 60, 75, 90}
NEIGHBORHOOD = {Decimal(a) / 2 for a in (110, 115, 120, 125, 130)}
MAIN = {"baseline_2p5", "neighborhood_2p5", "integer_1"}


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path, default=None):
    return json.loads(path.read_text(encoding="utf-8-sig")) if path.is_file() else default


def write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    temp.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    os.replace(temp, path)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def other_study(phase):
    return HOST / f"rsoft-crossing-{phase.lower()}" / STUDY.parent.name / STUDY.name


def tier(grid):
    return "coarse" if grid >= Decimal(".24") else "medium" if grid >= Decimal(".15") else "fine"


def admitted(row):
    angle, grid = (Decimal(row[key]) for key in ("angle_deg", "grid_um"))
    if grid in (Decimal(".24"), Decimal(".18")):
        return row["stage"] in MAIN
    if grid == Decimal(".15"):
        return angle % 5 == 0
    if grid == Decimal(".12"):
        return angle % 10 == 0 or angle in NEIGHBORHOOD
    return grid == Decimal(".10") and angle in ANCHORS


def native_processes():
    found = []
    for proc in psutil.process_iter(["pid", "name", "create_time", "cmdline"]):
        name = (proc.info["name"] or "").lower()
        if name not in NATIVE_NAMES:
            continue
        args = proc.info["cmdline"] or []
        attempt = next((arg for arg in args if re.search(r"[/\\]attempt-\d+$", arg)), None)
        found.append(dict(pid=proc.pid, name=name, created_utc=datetime.fromtimestamp(
            proc.info["create_time"], timezone.utc).isoformat(), attempt=attempt))
    return found


def stop_legacy_worker(case_id):
    request = read(REQUEST)
    parent = psutil.Process(os.getppid())
    if (parent.pid != request["legacy_pid"] or parent.create_time() != request["legacy_created"]
            or native_processes()):
        raise ValueError("Takeover marker was found without a verified idle legacy boundary")
    # The old batch will finish its archive and see PAUSED before launching another
    # child. The previous worker has returned and this worker has never launched.
    try:
        with PAUSE.open("x", encoding="utf-8") as stream:
            stream.write(PAUSE_CONTENT)
    except FileExistsError:
        if PAUSE.read_text(encoding="utf-8") != PAUSE_CONTENT:
            raise
    write(CONTROL / "boundary.json", dict(
        timestamp_utc=now(), legacy_pid=parent.pid, intercepted_case=case_id,
        native_processes=[], status="stopped_before_native_launch",
    ))
    print(f"Coordinator boundary intercepted {case_id} before any native launch", file=sys.stderr)
    return 75


def compact_evidence(entry):
    variants = {}
    for role, item in entry.get("variants", {}).items():
        variants[role] = {key: item[key] for key in (
            "evidence_path", "input_sha256", "execution_sha256", "output_sha256",
            "execution_seconds", "execution", "final_ct_um",
        ) if key in item}
    return variants


def p1_inventory(active=None):
    index = {item["case_id"]: item for item in read(HERE / "p1_native_checkpoint.json")["cases"]}
    queue = read(P1_NATIVE / "queue_state.json", {})
    boundary = read(CONTROL / "boundary.json", {})
    live_case = None
    if active:
        for proc in active:
            if proc["attempt"]:
                match = re.search(r"[/\\](a[\d.]+_g[\d.]+)_(control|pair)[/\\]", proc["attempt"])
                if match:
                    live_case = match.group(1)
                    break
    result = []
    for row in rows(HERE / "p1_matrix.csv"):
        case = row["case_id"]
        item = index[case]
        raw_host = read(P1_NATIVE / "state" / (case + ".json"), {})
        scope = "current" if admitted(row) else "superseded"
        status = item["status"]
        if status not in PINNED_COMPLETE:
            attempt = queue.get(case, {})
            if case == live_case:
                status = "running"
            elif case == boundary.get("intercepted_case") and attempt.get("returncode") == 75:
                status = "pending"
            elif raw_host.get("status") in P0_COMPLETE:
                status = "native_complete_awaiting_archive"
            elif attempt.get("status") == "native_command_failed":
                status = "failed_attempt"
            elif status in {"running", "p1_running_second_variant"}:
                status = "interrupted" if raw_host.get("status") == "running" else "pending"
        result.append(dict(
            phase="P1", key="P1:" + case, case_id=case, group=tier(Decimal(row["grid_um"])),
            scope=scope, status=status, angle_deg=row["angle_deg"], grid_um=row["grid_um"],
            stage=row["stage"], order=int(row["order"]), source=item["source"],
            evidence=compact_evidence(item), prior_dispatch=queue.get(case),
            archived_status=item["status"], reason=item.get("reason"),
        ))
    sizes = Counter(row["grid_um"] for row in result if row["scope"] == "current")
    if sizes != {"0.24": 61, "0.18": 61, "0.15": 11, "0.12": 10, "0.10": 4}:
        raise ValueError(f"Unexpected current P1 coverage: {sizes}")
    return result


def study_inventory(p1):
    p0_path = HOST / "rsoft-crossing-p0-native/coordination/p0_case_dependency_handoff.json"
    p0 = read(p0_path)
    manifest_sha256 = sha256(p0_path.read_bytes()).hexdigest()
    output = []
    p0_cases = p0["accepted_cases"] + p0["coarse_diagnostic_candidates"] + p0["critical_fine_candidates"]
    for row in p0_cases:
        grid = Decimal(str(row["grid_um"]))
        status = row["canonical_status"]
        scope = "conditional" if grid == Decimal(".08") else "current"
        output.append(dict(phase="P0", key="P0:" + row["case_id"], case_id=row["case_id"],
            group=tier(grid), grid_um=str(grid), angle_deg=str(row["angle_deg"]), scope=scope,
            status="verified" if status in P0_COMPLETE else status, reason=row.get("reason"),
            evidence=compact_evidence(row), manifest_sha256=manifest_sha256,
            detailed_handoff=row if status not in P0_COMPLETE else None))
    output.extend(p1)

    p3 = other_study("P3") / "06_boundary_time_port_controls/p3_coordinator_envelope.json"
    p3_doc = read(p3)
    p3_runtime = read(CONTROL / "p3_runtime.json", {})
    for case, row in p3_doc["cases"].items():
        grid, status = Decimal(row["grid_um"]), row["readiness"]
        if grid >= Decimal(".18"):
            scope = "current"
        elif grid == Decimal(".08"):
            scope = "conditional_p0_dedup"
        else:
            scope = "targeted_baseline_reuse" if status == "verified_reuse" else "evidence_targeted_control"
        attempts = {role: p3_runtime[case + ":" + role] for role in ("control", "pair")
                    if case + ":" + role in p3_runtime}
        if any(v.get("status") == "running" for v in attempts.values()):
            status = "running_native_role"
        elif attempts.get("pair", {}).get("result_status") == "paired_native_trace_verified":
            status = "paired_trace_verified_control_acceptance_pending"
        elif attempts.get("pair", {}).get("result_status") == "paired_native_quality_rejected":
            status = "paired_native_quality_rejected"
        elif attempts.get("control", {}).get("returncode") == 0:
            status = "native_reference_only"
        elif status == "verified_reuse":
            status = "verified"
        output.append(dict(phase="P3", key="P3:" + case, case_id=case,
            group=tier(grid), grid_um=str(grid), angle_deg=str(row["angle_deg"]),
            scope=scope, status=status, priority=row["priority"], dependencies=row["dependencies"],
            evidence=row["roles"], attempts=attempts))
    p4 = other_study("P4") / "07_solver_comparison/p4_candidate_envelope.json"
    p4_doc = read(p4)
    jobs = {job["job_id"]: job for job in p4_doc["jobs"]}
    for row in p4_doc["fullwave_conditions"]:
        case = row["condition_id"]
        status = "awaiting_native_executor"
        variants = {key: jobs[key] for key in row["variants"]}
        if all(job["dispatch_state"] == "resource_deferred_estimate" for job in variants.values()):
            status = "resource_deferred_estimate"
        output.append(dict(phase="P4", key="P4:" + case, case_id=case,
            group=tier(Decimal(str(row["grid_um"]))), grid_um=str(row["grid_um"]),
            angle_deg=str(row["angle_deg"]), scope="current" if row["included_in_current_denominator"]
            else row["scope"], status=status, evidence=variants))
    for job_id, job in jobs.items():
        if job["dispatch_state"] not in {"reuse_only", "external_p1_owned_pending"} and job["kind"] != "native_beamprop":
            continue
        scope = ("archived_reuse" if job["dispatch_state"] == "reuse_only" else "external_read_only"
                 if job["kind"] != "native_beamprop" else "exploratory_beamprop")
        output.append(dict(phase="P4", key="P4:" + job_id, case_id=job_id,
            group="beamprop" if "beamprop" in job["kind"] else "external",
            scope=scope, status=job["dispatch_state"], evidence=job))
    return output


def summarize(inventory):
    merged = {}
    accepted = PINNED_COMPLETE | {"verified", "verified_anchor"}
    for phase in ("P0", "P1", "P3", "P4"):
        candidates = [r for r in inventory if r["phase"] == phase]
        current = [r for r in candidates if r["scope"] == "current"]
        verified = sum(r["status"] in accepted for r in current)
        merged[phase] = dict(
            registered_rows=len(candidates), target=len(current), verified=verified, complete_pct=round(100 * verified / len(current), 2),
            remaining=len(current) - verified, statuses=dict(Counter(r["status"] for r in current)),
            extra=dict(Counter(r["scope"] for r in candidates if r["scope"] != "current")),
        )
    for grid in ("0.24", "0.18", "0.15", "0.12", "0.10"):
        sub = [r for r in inventory if r["phase"] == "P1" and r["grid_um"] == grid]
        current = [r for r in sub if r["scope"] == "current"]
        merged["P1"].setdefault("per_grid", {})[grid] = dict(
            target=len(current), verified=sum(r["status"] in accepted for r in current),
            superseded=len(sub) - len(current),
            retained_verified_outside_scope=sum(r["status"] in accepted and r["scope"] != "current" for r in sub),
        )
    p2 = other_study("P2") / "02_beamprop_angle_sweep/p2_status.json"
    readout = read(p2)
    merged["P2"] = {
        group: dict(target=readout[group + "_pairs_planned"], verified=readout[group + "_pairs_done"],
                    remaining=readout[group + "_pairs_planned"] - readout[group + "_pairs_done"])
        for group in ("baseline", "peak_followup", "control")
    }
    merged["P2"]["historical_failed_attempts"] = len(readout["failed_attempts"])
    return merged


def snapshot():
    live = native_processes()
    inventory = study_inventory(p1_inventory(live))
    if len({row["key"] for row in inventory}) != len(inventory):
        raise ValueError("Duplicate study queue key")
    return dict(timestamp_utc=now(), native_processes=live, stages=summarize(inventory), queue=inventory)


if __name__ == "__main__":
    report = snapshot()
    if sys.argv[1:] == ["--persist"]:
        write(CONTROL / "latest_observation.json", report)
    elif sys.argv[1:]:
        raise SystemExit("Use no argument for a read-only snapshot, or --persist for the local checkpoint")
    print(json.dumps({key: report[key] for key in ("timestamp_utc", "native_processes", "stages")}, indent=2))
