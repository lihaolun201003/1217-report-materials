"""Build a local, solver-free P0 candidate handoff for the P1 coordinator."""
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import psutil

worktree, native, history, install, p1 = (Path(arg).resolve(strict=True) for arg in sys.argv[1:])
study_rel = Path("experiments/RSoft_CROSSING_ANGLE_CONVERGENCE")
study = worktree / study_rel
scripts = study / "04_mesh_convergence"
sys.path.insert(0, str(scripts))
from p0_run import design_for, legacy_name, native_state, parameters, signature, symbols
from p0_cpu_light_probe import commit_headroom_bytes

COMPLETE = {"new_native", "strict_history", "mixed_native_strict_history"}
P0_PIN = "a126185ffbc610d494368a7a914739bc673230d7"
REF_FIELDS_REL = Path("00_baseline_audit/orthogonal_reference_fields")
P1_LOCK_REL = study_rel / "03_fullwave_angle_sweep/p1_config_lock.json"
RUNNER_REL = study_rel / "04_mesh_convergence/p0_run.py"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def evidence(root, path):
    return dict(root=root, path=path.as_posix(), sha256=signature(path_for(root, path).read_bytes()))


def path_for(role, path):
    return {"p0_worktree": worktree, "p0_native": native, "phase3_history": history,
            "p1_worktree": p1}[role] / path


def csv_rows(name):
    with (study / name).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def native_variant(item):
    root = "phase3_history" if item["source"] == "strict_history" else "p0_native"
    base = "02_fullwave_convergence" if root == "phase3_history" else item.get("evidence_root", "runs")
    return dict(root=root, path=(Path(base) / item["evidence_path"]).as_posix(),
                source=item["source"], input_sha256=item["input_sha256"], output_sha256=item["output_sha256"],
                native_execution_s=item["execution_seconds"], time_step_ct_um=item["time_step_ct_um"],
                peak_job_commit_bytes=item["job_peak_commit_bytes"])


def verified_existing(variants):
    result = {role: native_variant(item) for role, item in variants.items()}
    for item in result.values():
        base = path_for(item["root"], Path(item["path"]))
        assert signature((base / "design.ind").read_bytes()) == item["input_sha256"]
        assert all(signature((base / name).read_bytes()) == sha for name, sha in item["output_sha256"].items())
    return result


def with_timing(variants):
    times = [item["native_execution_s"] for item in variants.values()]
    assert len(times) == 2 and all(time is not None and time > 0 for time in times)
    return dict(control_s=variants["control"]["native_execution_s"], crossing_s=variants["pair"]["native_execution_s"],
                native_variant_seconds_sum=round(sum(times), 3),
                basis="recorded per native variant; sum is not wall time where variants overlapped")


manifest = read(study / "simulation_manifest.json")
profiles = read(p1 / P1_LOCK_REL)["dispatch_profile"]
basis = {f.name: f.read_bytes() for f in sorted((history / REF_FIELDS_REL).glob("mode_*"))}
assert len(basis) == 36 and parameters(install, basis) == manifest["input_fingerprint"]
assert profiles["mpi_ranks"] == manifest["baseline_mpi_ranks"] == 4
matrix = csv_rows("experiment_matrix.csv")
native_obs = csv_rows("04_mesh_convergence/p0_native_observables.csv")
adjacent = csv_rows("04_mesh_convergence/p0_adjacent_mesh_checks.csv")
through = csv_rows("04_mesh_convergence/p0_through_plane_diagnostics.csv")
indexed = {case["case_id"]: case for case in manifest["cases"]}
preflight_rel = Path("p0_final_idle_preflight.json")
preflight = read(native / preflight_rel)
job_estimate = 95 * 37_500_000 + 250 * 2**20
assert job_estimate == preflight["estimated_job_bytes"]
memory = psutil.virtual_memory()
host_reserve_for_fine = .21
p1_job_estimate = max(130 * 37_500_000 + 420 * 2**20, profiles["p0_peak_commit_bytes_by_grid"].get("0.08", 0))
p1_phys_floor = math.ceil(p1_job_estimate + host_reserve_for_fine * memory.total)
original_floor = math.ceil(job_estimate + host_reserve_for_fine * memory.total)
assert original_floor == preflight["native_physical_floor_bytes"]
required_ram = max(original_floor, p1_phys_floor)
host_commit = commit_headroom_bytes()
host_now = dict(physical_total_bytes=memory.total, physical_available_bytes=memory.available,
                commit_headroom_bytes=host_commit, disk_free_bytes=psutil.disk_usage(str(native)).free,
                physical_and_commit_thresholds_met=memory.available >= required_ram
                and host_commit is not None and host_commit >= p1_job_estimate,
                semantics="point-in-time snapshot, requires repeat preflight and coordinator clearance")
thresholds = dict(original_p0_physical_floor_bytes=original_floor,
                  original_p0_estimated_job_bytes=job_estimate,
                  original_p0_dispatch_window_s=600, host_memory_max_percent=75, host_cpu_max_exclusive_percent=85,
                  original_p0_in_run_memory_guard=dict(physical_available_fraction=.15, duration_seconds=20),
                  p1_preflight_estimated_job_bytes=p1_job_estimate, p1_phys_floor_bytes=p1_phys_floor,
                  p1_min_commit_headroom_bytes=p1_job_estimate, disk_free_min_bytes=profiles["disk_free_min_bytes"],
                  require_recheck_before_each_variant=True, physical_reserve_fraction=host_reserve_for_fine,
                  p1_formula="max(130 * estimated_cells + 420 * 2**20, measured same-grid peak when available)",
                  estimated_cells=37_500_000, actual_0p08_peak_job_commit_bytes=None,
                  actual_0p08_success_requirement_measured=False)

accepted, fine, diagnostics = [], [], []
for row in matrix:
    cid = row["case_id"]
    angle, grid = float(row["angle_deg"]), float(row["grid_um"])
    record = indexed[cid]
    state_rel = Path("state") / f"{cid}.json"
    state = read(native / state_rel)
    assert row["status"] == state["status"] == record["status"]
    info = dict(case_id=cid, angle_deg=angle, grid_um=grid, canonical_status=row["status"],
                canonical_state=evidence("p0_native", state_rel))
    if row["status"] in COMPLETE:
        variants = verified_existing(record["variants"])
        accepted.append(dict(info, dispatch=False, variants=variants, timing=with_timing(variants)))
        continue
    if grid == .08:
        assert row["status"] == "resource_deferred" and not state["variants"]
        variants = {}
        for role in ("control", "pair"):
            tag = f"{cid}_{role}"
            digest = signature(design_for(angle, grid, role == "pair"))
            expected = dict(manifest["input_fingerprint"], input_sha256=digest)
            key = signature(json.dumps(expected, sort_keys=True).encode())[:16]
            assert native_state(native / "runs", tag, "new_native", expected)[0] is None
            assert native_state(history / "02_fullwave_convergence", legacy_name(angle, grid, role),
                                "strict_history", expected)[0] is None
            variants[role] = dict(run_role=role, input_sha256=digest, parameter_key=key,
                                  case_dir=(Path("runs") / tag / key).as_posix(), evidence_root="p0_native",
                                  valid_native_output=False, observed_native_execution_s=None)
        deferred_rel = Path(variants["control"]["case_dir"]) / "deferred.json"
        deferred = read(native / deferred_rel)
        assert deferred["estimated_bytes"] == job_estimate
        assert state["attempt_history"][-1]["expected_input_sha256"] == variants["control"]["input_sha256"]
        last_available = int(re.search(r"'available_bytes': (\d+)", deferred["reason"])[1])
        anchor = indexed[f"a{int(angle)}_g0.10"]
        anchor_variants = verified_existing(anchor["variants"])
        planning_scale = (.10 / .08) ** 4
        eta = round(with_timing(anchor_variants)["native_variant_seconds_sum"] * planning_scale)
        finest_checks = [row for row in adjacent if float(row["angle_deg"]) == angle
                         and float(row["fine_grid_um"]) == .10 and float(row["coarse_grid_um"]) == .12]
        assert len(finest_checks) == 4
        span = float(next(row["span_db"] for row in through if row["case_id"] == anchor["case_id"]))
        if angle in (45, 75):
            scientific_status = "unresolved_p3_grid_sensitivity_requires_relevance_review"
        elif angle == 90:
            scientific_status = "p3_p4_resolution_limited_requires_relevance_review"
        else:
            scientific_status = "adjacent_comparable_metrics_pass_recheck_after_neighbor_and_independent_controls"
        fine.append(dict(info, candidate_state="conditional_critical_fine_candidate",
                         existing_queue_disposition="superseded_as_routine",
                         in_current_routine_denominator=False, dispatch_owner="P1",
                         required_scientific_trigger="P1 confirms the angle is critical and relevant metrics remain unconverged",
                         scientific_trigger_status=scientific_status, finest_mesh_checks=finest_checks,
                         finest_p2_through_plane_span_db=span,
                         solver="FullWAVE 2020.03", exclusive_solver_window=True, allow_user_handoff_auto_dispatch=False,
                         mpi_ranks=4, threads_per_rank=1, variant_order=["control", "pair"],
                         variants=variants, argv=["python", "-B", RUNNER_REL.as_posix(),
                                                  "--native-root", "{p0_native}", "--history", "{phase3_history}",
                                                  "--install", "{rsoft_install}", "--measured-cpu-profile",
                                                  "--cases", cid], workdir="p0_worktree",
                         original_deferral=dict(evidence=evidence("p0_native", deferred_rel),
                                                final_phys_available_bytes=last_available,
                                                waited_without_native_execution=True, detail=deferred["reason"]),
                         timing=dict(source_analog_case=anchor["case_id"], analog_timing=with_timing(anchor_variants),
                                     rough_pair_planning_s=eta, scale=planning_scale,
                                     semantics="only a cell-volume times time-step-count planning heuristic; no observed 0.08 timing")))
        continue
    assert grid in (.30, .32) and row["status"] == "failed_quality"
    variants = verified_existing(record["variants"])
    center = next(r for r in native_obs if r["case_id"] == cid and r["port"] == "P2" and r["scope"] == "fund"
                  and r["distance_um"] == "10.0")
    overlap = float(center["native_input_overlap_min"])
    assert overlap < .01 and center["status"] == "invalid_incident" and not center["excess_il_db"]
    candidate_ts = dict(fdtd_time_step_auto=0, fdtd_time_step=0.109167)
    candidate_variants = {
        role: dict(input_sha256=signature(symbols(design_for(angle, grid, role == "pair"), candidate_ts)),
                   isolated_case_dir=f"coarse_dt_fixed/{cid}/{role}",
                   roles_in_dispatch_order=0 if role == "control" else 1)
        for role in ("control", "pair")
    }
    repeat = []
    for attempt in record["attempts"]:
        if attempt["status"] == "native_quality_repeat":
            for role, item in attempt["variants"].items():
                path = native / item["evidence_path"]
                assert signature((path / "out.tmn").read_bytes()) == item["output_sha256"]["out.tmn"]
                assert item["monitor_sha_matches_original"]
            repeat.append(attempt)
    diagnostics.append(dict(info, candidate_state="independent_diagnostic_pending", dispatch_owner="P1",
                            eligible_for_original_acceptance=False, preserve_original_files=True,
                            original_diagnostic_status=center["status"], center_native_input_overlap_min=overlap,
                            required_min_input_overlap=.01, original_variants=variants,
                            timing=with_timing(variants), identical_native_diagnostic_repeats=repeat,
                            independent_candidate=dict(
                                isolated_root=dict(root="p0_native", path="coordination/diagnostic-native"),
                                diagnostic_id=f"{cid}_fixed_cdt_straight_diagnostic",
                                changes=candidate_ts, baseline_time_step_ct_um=variants["control"]["time_step_ct_um"],
                                only_change="time-step control; keep the original grid, geometry, domain, cT, ports, source and reference",
                                expected_variants=candidate_variants,
                                method_status="deck hashes generated without invoking solver; P1/P3 may plan separate diagnostic invocation",
                                dependencies=[] if angle == 60 else [f"a60_g{grid:.2f}_fixed_cdt_straight_diagnostic"],
                                order=["straight control first; inspect all incident monitors",
                                       "matched crossing only after valid control",
                                       "if low overlap persists, inspect sampling/source in a distinct diagnostic"]),
                            diagnostic_observed_execution_s=None))

assert len(matrix) == 40 and len(accepted) == 28 and len(fine) == 4 and len(diagnostics) == 8
assert len({item["case_id"] for item in accepted + fine + diagnostics}) == len(matrix)
assert all(sum(1 for x in fine if x["angle_deg"] == a) == 1 for a in (45, 60, 75, 90))
assert sum(bool(x["identical_native_diagnostic_repeats"]) for x in diagnostics) == 2
denominator = dict(
    archival_original_matrix=dict(total=40, accepted=28, remaining_unaccepted=12,
        new_native=sum(x["canonical_status"] == "new_native" for x in accepted),
        strict_historical=sum(x["canonical_status"] == "strict_history" for x in accepted),
        resource_deferred_fine=4, native_coarse_quality_failures=8),
    current_nonconditional_original_scope=dict(total=36, accepted=28, unresolved=8,
        unresolved_coarse_diagnostics=8, unstarted_routine_native_pairs=0),
    excluded_from_routine_denominator=dict(conditional_0p08=4, cancelled_0p06=0),
)
bundle = dict(schema_version=1, created_utc=datetime.now(timezone.utc).isoformat(), last_published_p0_pin=P0_PIN,
              scope_policy=dict(ordinary_0p08="superseded; four archival cases remain conditional candidates",
                  conditional_0p08_gate="P1 confirms a critical unconverged angle and unchanged memory gates pass",
                  exploratory_0p06="cancelled; zero rows existed in the historical P0 denominator",
                  coarse_quality_failures="preserved archival evidence; independent diagnostic candidates, not valid curve nodes",
                  active_legacy_jobs="allow normal completion and archive; never stop for the scope change"),
              dispatch_owner="P1", state_semantics="handoff candidates only; canonical P0 matrix statuses unchanged",
              path_roots=dict(p0_worktree=dict(base="windows_user_profile", path="rsoft-crossing-p0"),
                              p0_native=dict(base="windows_user_profile", path="rsoft-crossing-p0-native"),
                              phase3_history=dict(base="windows_user_profile",
                                  path="Desktop/Graduation Project/experiments/RSoft_OPTICAL_VALIDATION_PHASE3"),
                              p1_worktree=dict(base="windows_user_profile", path="rsoft-crossing-p1"),
                              rsoft_install=dict(base="coordinator_configured_licensed_install", path=".")),
              denominator=denominator, model=manifest["model"],
              governance=dict(handoff_is_not_dispatch_authority=True, no_stopping_active_jobs=True,
                              one_fullwave_native_variant_at_a_time=True,
                              before_dispatch=["P1 validates exclusive solver window and current global leases",
                                               "P1 rechecks P0 state and any new matching success markers",
                                               "For 0.08, P1 records unresolved metrics and scientific relevance for the specific angle",
                                               "P1 validates original P0 and coordinator resource gates before each variant"],
                              never_lower_scientific_or_resource_thresholds=True),
              threshold_sources=[evidence("p0_worktree", Path("experiments/RSoft_OPTICAL_VALIDATION_PHASE3/scripts/windows_budget.py")),
                                 evidence("p1_worktree", P1_LOCK_REL),
                                 evidence("p0_worktree", RUNNER_REL)],
              critical_fine_thresholds=thresholds, observed_host_snapshot=host_now,
              original_preflight=dict(evidence=evidence("p0_native", preflight_rel), observations=preflight),
              previous_0p10_memory_protection=dict(
                  retry_check=evidence("p0_native", Path("p0_90_g0.10_retry_preflight.json")),
                  native_attempts=evidence("p0_worktree", study_rel / "04_mesh_convergence/p0_native_attempts.csv"),
                  scope="90 degrees at 0.10 microns only, not a memory measurement for 0.08"),
              reference=dict(root="phase3_history", directory=REF_FIELDS_REL.as_posix(), sha256=manifest["input_fingerprint"]["auxiliary_sha256"]),
              solver_fingerprint=manifest["input_fingerprint"],
              critical_fine_candidates=fine, coarse_diagnostic_candidates=diagnostics,
              accepted_cases=accepted)
output = native / "coordination" / "p0_case_dependency_handoff.json"
output.parent.mkdir(exist_ok=True)
temp = output.with_suffix(".json.tmp")
text = json.dumps(bundle, indent=2, ensure_ascii=False) + "\n"
assert not re.search(r"[A-Za-z]:[\\/]", text)
temp.write_text(text, encoding="utf-8", newline="\n")
assert read(temp) == bundle
temp.replace(output)
print(json.dumps(dict(output=output.relative_to(native).as_posix(), sha256=signature(output.read_bytes()),
                      denominator=denominator, critical_fine_thresholds=thresholds, host_snapshot=host_now), indent=2))

