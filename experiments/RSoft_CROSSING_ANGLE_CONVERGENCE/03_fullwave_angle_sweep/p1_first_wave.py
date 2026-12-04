"""Preflight or dispatch one P1 matrix case under an exclusive native window."""
import argparse
from decimal import Decimal
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
import msvcrt
from pathlib import Path
import subprocess
import sys

import psutil

from p1_prep import (
    ANCHORS, HERE, P0_STUDY, audit_anchor, decks_for, file_digest, matrix, persist_decks,
    read_json, read_official_manifest, require, rs, verify_local_inputs, verify_matrix,
)
from p0_cpu_light_probe import commit_headroom_bytes

NATIVE_ROOT = HERE / "_p1_generated" / "native"
TAKEOVER_REQUEST = NATIVE_ROOT / "coordinator_takeover.json"
NATIVE_SOLVERS = {"fullwave.exe", "fwmpirun.exe", "bsimw32.exe", "femsim.exe", "mpiexec.exe", "hydra_service.exe"}
MIB = 2**20


def native_preflight(grid, profile):
    cells = math.ceil(Decimal(40) / grid)**2 * math.ceil(Decimal(12) / grid)
    estimate = max(130 * cells + 420 * MIB, profile["p0_peak_commit_bytes_by_grid"][str(grid)])
    memory = psutil.virtual_memory()
    reserve = .21 if estimate >= 800 * MIB else .25
    physical_floor = math.ceil(memory.total * reserve + estimate)
    commit = commit_headroom_bytes()
    disk = psutil.disk_usage(str(HERE)).free
    cpu = psutil.cpu_percent(interval=2)
    names = sorted({(p.info["name"] or "").casefold()
                    for p in psutil.process_iter(["name"])} & NATIVE_SOLVERS)
    allowed = psutil.Process().cpu_affinity()
    affinity = allowed[-max(1, len(allowed) // 2):]
    checks = {
        "verified_efficiency_core_range": affinity == profile["logical_cpu_affinity"],
        "no_other_native_solver": not names,
        "physical_capacity": memory.percent <= 75 and memory.available >= physical_floor,
        "system_commit_capacity": commit is not None and commit >= estimate,
        "disk_capacity": disk >= profile["disk_free_min_bytes"],
        "cpu_capacity": cpu < 85,
        "native_root_not_paused": not (NATIVE_ROOT / "PAUSED").exists(),
    }
    return dict(ready=all(checks.values()), checks=checks, active_native_names=names,
                logical_cpu_affinity=affinity, estimated_job_bytes=estimate,
                available_phys_bytes=memory.available, physical_floor_bytes=physical_floor,
                host_memory_percent=memory.percent, commit_headroom_bytes=commit,
                min_commit_headroom_bytes=estimate,
                disk_free_bytes=disk, cpu_percent=cpu)


def handle_case(args, row, lock, manifest):
    fingerprint = lock["input_fingerprint"]
    profile = lock["dispatch_profile"]
    require(profile["mpi_ranks"] == fingerprint["mpi"] == 4 and profile["threads_per_rank"] == 1
            and profile["simultaneous_native_variants"] == 1, "Unexpected P0/P1 native dispatch profile")
    decks, variants = decks_for(row, fingerprint)
    persist_decks(row, decks, variants, write=args.dispatch)
    if Decimal(row["angle_deg"]) in ANCHORS:
        evidence = next((case for case in manifest["cases"] if case["case_id"] == row["case_id"]), None)
        reuse = audit_anchor(evidence, variants, args, fingerprint)
        require(reuse["status"] == "p0_matched_evidence_verified", "P0 anchor needs evidence review")
        print(json.dumps(dict(case_id=row["case_id"], action="reuse_verified_p0_pair",
                              native_dispatch=False, p0_reuse=reuse), indent=2))
        return 0

    grid = Decimal(row["grid_um"])
    sample = native_preflight(grid, profile)
    print(json.dumps(dict(case_id=row["case_id"], series=row["series"],
                          p0_handoff=lock["p0_handoff_at_pin"], native_dispatch_requested=args.dispatch,
                          window_released=args.window_released,
                          next_action="dispatch_serial" if args.dispatch and sample["ready"]
                          else "await_window_release" if sample["ready"] else "resource_deferred",
                          resources=sample), indent=2), flush=True)
    if not args.dispatch:
        return 0
    require(sample["ready"], "The current host did not pass native resource admission")
    return dispatch_case(args, row, grid, profile, fingerprint)


def dispatch_case(args, row, grid, profile, fingerprint):
    # Use the verified official P0 case engine while keeping every P1 output isolated.
    path = args.p0_manifest.parent / "04_mesh_convergence/p0_run.py"
    spec = spec_from_file_location("p0_official_case_engine", path)
    engine = module_from_spec(spec)
    spec.loader.exec_module(engine)
    require(NATIVE_ROOT.resolve().is_relative_to(HERE), "P1 native root escaped the P1 worktree")
    for folder in (NATIVE_ROOT / "state", NATIVE_ROOT / "logs"):
        folder.mkdir(parents=True, exist_ok=True)
    inputs = {name: (args.fields / name).read_bytes() for name in fingerprint["auxiliary_sha256"]}
    require(engine.parameters(args.install, inputs) == fingerprint, "Loaded inputs differ from P0")
    args.native_root = NATIVE_ROOT
    args.cpu_profile = "legacy4"
    args.selected_ranks = 4
    args.use_physical_placement = False
    args.verified_performance4 = False
    args.retries = 0
    args.timeout = 10800

    with (NATIVE_ROOT / "p1.lock").open("a+b") as lock_file:
        if not lock_file.tell():
            lock_file.write(b"0")
            lock_file.flush()
        lock_file.seek(0)
        msvcrt.locking(lock_file.fileno(), msvcrt.LK_NBLCK, 1)
        runner = engine.rs.run
        previous_root = engine.rs.ROOT
        engine.rs.ROOT = NATIVE_ROOT

        def admitted_run(*run_args, **kwargs):
            admission = native_preflight(grid, profile)
            print(json.dumps(admission), flush=True)
            require(admission["ready"], "Native preflight blocked this P1 variant")
            kwargs["estimated_bytes"] = admission["estimated_job_bytes"]
            return runner(*run_args, **kwargs)

        engine.rs.run = admitted_run
        try:
            engine.process_case(args, inputs, fingerprint, float(row["angle_deg"]), float(grid), False)
        finally:
            engine.rs.run = runner
            engine.rs.ROOT = previous_root

        state_path = NATIVE_ROOT / "state" / (row["case_id"] + ".json")
        state = read_json(state_path)
        state.update(phase="P1", series=row["series"], p0_evidence_manifest_sha256=file_digest(args.p0_manifest))
        rs.write_json(state_path, state)

    print(json.dumps(dict(case_id=row["case_id"], native_state=state["status"]), indent=2))
    return int(state["status"] not in ("new_native", "strict_history", "mixed_native_strict_history"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, help="A case from the pinned P1 matrix")
    parser.add_argument("--p0-manifest", type=Path, default=P0_STUDY / "simulation_manifest.json")
    parser.add_argument("--p0-native", type=Path, required=True)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--install", type=Path, required=True)
    parser.add_argument("--fields", type=Path, required=True)
    parser.add_argument("--dispatch", action="store_true", help="Run at most one case, its variants in order")
    parser.add_argument("--window-released", action="store_true",
                        help="Assert the coordinator confirmed P2 exit and released the exclusive native window")
    parser.add_argument("--coordinated", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    drain = NATIVE_ROOT / "coordinator_drain_requested.json"
    if args.dispatch and args.coordinated and drain.is_file():
        from p1_drain import stop_at_boundary
        return stop_at_boundary(args.case, drain)
    if args.dispatch and TAKEOVER_REQUEST.is_file() and not args.coordinated:
        # A legacy queue waits for its previous pair before creating this worker.
        # This guard runs at worker entry, before any preflight or native launch.
        from p1_scope import stop_legacy_worker
        return stop_legacy_worker(args.case)
    if args.dispatch and not args.window_released:
        parser.error("Native dispatch requires explicit release of the exclusive window")
    rows = matrix()
    verify_matrix(rows)
    row = next((r for r in rows if r["case_id"] == args.case), None)
    require(row is not None, "The requested case is outside the P1 matrix")
    lock = read_json(HERE / "p1_config_lock.json")
    manifest = read_official_manifest(lock, args.p0_manifest)
    verify_local_inputs(args, lock["input_fingerprint"])
    if args.dispatch and args.coordinated:
        from p1_stage_bridge import assert_coordinator_parent, maybe_dispatch_p3
        assert_coordinator_parent()
        try:
            maybe_dispatch_p3(args)
        except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
            print(f"P3 release deferred: {exc}", file=sys.stderr, flush=True)
    return handle_case(args, row, lock, manifest)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, KeyError) as error:
        sys.exit(f"P1 check failed: {error}")
