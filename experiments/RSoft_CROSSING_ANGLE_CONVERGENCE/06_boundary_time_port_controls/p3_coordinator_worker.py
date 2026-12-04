"""Admit or run one P3 role when called by the P1 coordinator."""
import argparse
from contextlib import contextmanager
import json
import math
import msvcrt
from pathlib import Path
import re
import sys

import numpy as np
import psutil

from p3_coordinator_envelope import NATIVE, OUTPUT, load_json, require
from p3_coordinator_envelope import prep
from p0_cpu_light_probe import commit_headroom_bytes
from p0_run import native_state, optical_results, rs
from reduce_crossings import native_tmn
from p3_trace_audit import deembed, read_trace, trace_windows

NATIVE_NAMES = {"fullwave.exe", "fwmpirun.exe", "bsimw32.exe", "femsim.exe", "bandsolve.exe",
                "mpiexec.exe", "hydra_service.exe"}


def preflight(row):
    resource = row["estimate"]
    estimate = resource["estimated_role_peak_commit_bytes"]
    memory = psutil.virtual_memory()
    commit = commit_headroom_bytes()
    disk = psutil.disk_usage(str(NATIVE.parent)).free
    allowed = psutil.Process().cpu_affinity()
    affinity = allowed[-max(1, len(allowed)//2):]
    native = sorted({(p.info["name"] or "").casefold() for p in
                     psutil.process_iter(["name"])} & NATIVE_NAMES)
    cpu = psutil.cpu_percent(interval=1)
    floor = math.ceil(memory.total * resource["reserve_fraction"] + estimate)
    checks = dict(native_slot_clear=not native, cpu_affinity=affinity == resource["required_affinity"],
                  available_physical=memory.percent <= 75 and memory.available >= floor,
                  available_commit=commit is not None and commit >= estimate,
                  available_disk=disk >= resource["minimum_free_disk_bytes"], cpu_below_cap=cpu < 85,
                  p3_not_paused=not (NATIVE / "PAUSED").exists())
    return dict(eligible=all(checks.values()), checks=checks, native_processes=native, cpu_percent=cpu,
                logical_cpu_affinity=affinity, estimated_job_bytes=estimate,
                available_physical_bytes=memory.available, physical_floor_bytes=floor,
                commit_headroom_bytes=commit, disk_free_bytes=disk)


@contextmanager
def local_variant_lock():
    NATIVE.mkdir(parents=True, exist_ok=True)
    with (NATIVE / "p3_variant.lock").open("a+b") as stream:
        if not stream.tell():
            stream.write(b"0")
            stream.flush()
        stream.seek(0)
        msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
        try:
            yield
        finally:
            stream.seek(0)
            msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)


def allowed_trigger(row, reason):
    if row["readiness"] == "candidate_ready":
        return True
    if row["readiness"] != "waiting_case_trigger" or not reason or not reason.strip():
        return False
    for dep in row["dependencies"]:
        if dep["require"] != "verified_control_with_fine_followup_trigger":
            continue
        result = NATIVE / "state" / f"{dep['case_id']}.json"
        if not result.is_file():
            return False
        value = load_json(result)
        if value.get("status") != "paired_native_trace_verified" or value.get("case_id") != dep["case_id"]:
            return False
    return True


def inspect_attempt(path, record, duration):
    if path is None:
        return None
    trace, raw = read_trace(path / "out.tmn")
    require({(i, 1024) for i in range(31, 61)} <= raw.keys(), f"Expected six-mode and incident banks: {path}")
    log = (path / "log.txt").read_bytes()
    dt = re.search(rb"FDTD Auto Time Step = ([\d.eE+-]+)", log)
    require(dt is not None and duration - .6 <= trace[-1] <= duration+.6,
            f"Time step or termination does not match envelope at {path}")
    native_grid = re.search(rb"FDTD grid info: NX=(\d+) NY=(\d+) NZ=(\d+), NT=(\d+)", log)
    meta = load_json(path / "execution.json")
    require(meta["success"] and meta["return_code"] == 0 and meta["mpi_ranks"] == 4
            and meta["threads_per_rank"] == 1, f"Native execution not verified at {path}")
    return dict(**record, achieved_ct_um=float(trace[-1]), achieved_cdt_um=float(dt[1]),
                native_grid_dimensions=[int(v) for v in native_grid.groups()] if native_grid else None,
                native_log_sha256=prep.digest(log), trace_samples=len(trace), time_axis=trace, path=path)


def success(row, role, common_fingerprint):
    expected = dict(common_fingerprint, input_sha256=row["roles"][role]["input_sha256"])
    path, item = native_state(NATIVE / "runs", f"{row['case_id']}_{role}", "new_native", expected)
    return inspect_attempt(path, item, row["estimate"]["stop_ct_um"])


def summarize_pair(row, variants):
    left, right = variants["pair"], variants["control"]
    require(np.array_equal(left["time_axis"], right["time_axis"])
            and left["achieved_cdt_um"] == right["achieved_cdt_um"], "Pair times must match")
    if left["native_grid_dimensions"] and right["native_grid_dimensions"]:
        require(left["native_grid_dimensions"] == right["native_grid_dimensions"], "Pair grid dimensions differ")
    duration = row["estimate"]["stop_ct_um"]
    distance = int(row["level"]) if row["factor"] == "monitor_distance_um" else 10
    native = optical_results(native_tmn(left["path"]), native_tmn(right["path"]))
    if distance != 10:
        native = [r for r in native if r["scope"] != "guided_relative_only"]
    timed = [trace_windows(variants[role]["path"] / "out.tmn", duration) for role in ("pair", "control")]
    fixed = [dict(window_ct_um=p["window_ct_um"], **deembed(p, c, distance))
             for p, c in zip(*timed, strict=True)]
    fields = {}
    if row["factor"] == "complex_field_capture":
        fields = {role: sorted(p.name for p in variant["path"].glob("out_m*_f1_*.dat")
                               if re.search(r"_[eh][xyz]\.dat$", p.name))
                  for role, variant in variants.items()}
        require(all(len(files) == 24 for files in fields.values()), "Complex port capture incomplete")
        fields = {role: {f: prep.digest((variants[role]["path"] / f).read_bytes()) for f in files}
                  for role, files in fields.items()}
    return dict(
        status=("paired_native_trace_verified" if all(i["status"] == "relative_candidate" for i in fixed)
                else "paired_native_quality_rejected"), absolute_six_mode_calibration="open",
        p3_control_validation="pending_native_geometry_and_control_acceptance",
        actual_guided_monitor_distance_um=distance, relative_tail_observations=native,
        fixed_window_center_results=fixed, complex_field_sha256=fields,
    )


def checkpoint(row, fingerprint, trigger_reason):
    variants = {role: success(row, role, fingerprint) for role in ("pair", "control")}
    complete = all(variants.values())
    info = dict(case_id=row["case_id"], status="await_matching_role",
                coarse_followup_reason=trigger_reason, envelope_sha256=prep.digest(OUTPUT.read_bytes()),
                variants={role: {k: v for k, v in variant.items() if k not in {"path", "time_axis"}}
                          for role, variant in variants.items() if variant})
    if complete:
        info.update(summarize_pair(row, variants))
    destination = NATIVE / "state" / f"{row['case_id']}.json"
    rs.write_json(destination, info)
    return info


def native_launch(args, row, data, deck, fields):
    common = data["shared_input_fingerprint"]
    cid, role = args.case, args.role
    with local_variant_lock():
        for name in ("logs", "state"):
            (NATIVE / name).mkdir(exist_ok=True)
        existing = success(row, role, common)
        if existing:
            print(json.dumps(dict(status="role_already_verified", case_id=cid, role=role), indent=2))
            checkpoint(row, common, args.trigger_reason)
            return 0
        admission = preflight(row)
        print(json.dumps(dict(case_id=cid, role=role, admission=admission), indent=2), flush=True)
        if not admission["eligible"]:
            return 3
        old_root, old_wait = rs.ROOT, rs.budget.await_headroom
        rs.ROOT = NATIVE

        def admit_without_wait(root, estimated_bytes, solver):
            sample = preflight(row)
            require(sample["eligible"], "Headroom changed after the P1 release; defer this role")
            return sample

        rs.budget.await_headroom = admit_without_wait
        try:
            outcome = rs.run(args.install, "runs", f"{cid}_{role}", "fullwave", deck,
                             common["expected"], 0, timeout=row["estimate"]["timeout_seconds"],
                             inputs=fields, mpi=4, estimated_bytes=row["estimate"]["estimated_role_peak_commit_bytes"])
        finally:
            rs.ROOT, rs.budget.await_headroom = old_root, old_wait
        if not outcome or success(row, role, common) is None:
            return 4
        result = checkpoint(row, common, args.trigger_reason)
        print(json.dumps(result, indent=2), flush=True)
        return int(result["status"] == "paired_native_quality_rejected")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True)
    parser.add_argument("--role", choices=("control", "pair"), required=True)
    parser.add_argument("--install", type=Path, required=True)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--coordinator-release", action="store_true",
                        help="P1 coordinator holds its global slot and releases this exact role")
    parser.add_argument("--trigger-reason", help="Coordinator's evidence-based reason for fine follow-up")
    args = parser.parse_args()
    data = load_json(OUTPUT)
    require(data["schema"] == "p3.fullwave.case-envelope.v1", "Envelope schema mismatch")
    row = data["cases"][args.case]
    require(row["roles"].get(args.role, {}).get("disposition") == "needs_native",
            "Role is an unverified candidate or already covered by strict reuse")
    common = data["shared_input_fingerprint"]
    locals_ = prep.locked_inputs()
    require(locals_["input_fingerprint"] == common, "Native input fingerprint changed")
    prep.verify_files(locals_, args.install, args.history)
    deck = prep.deck_for(row, args.role == "pair")
    require(prep.digest(deck) == row["roles"][args.role]["input_sha256"], "Worker input differs from envelope")
    case_is_eligible = allowed_trigger(row, args.trigger_reason)
    if args.coordinator_release:
        require(case_is_eligible, "Case-specific prerequisite or trigger is still missing")
        folder = args.history / "00_baseline_audit" / "orthogonal_reference_fields"
        fields = {name: (folder / name).read_bytes() for name in common["auxiliary_sha256"]}
        require({name: prep.digest(data) for name, data in fields.items()} == common["auxiliary_sha256"],
                "Reference fields changed during worker preparation")
        return native_launch(args, row, data, deck, fields)
    print(json.dumps(dict(case_id=args.case, role=args.role, native_launch=False,
                             case_dependencies_met=case_is_eligible, admission=preflight(row)), indent=2))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, KeyError, ValueError) as error:
        sys.exit(f"P3 role error: {error}")
