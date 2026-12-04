"""Build and verify the P4 per-variant candidate envelope without native dispatch."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import re

from p4_evidence import HERE, P0, P1_DIR, P2, P2_DIR, PHASE3, ROOT, STUDY, blob, csv_rows, pair_record, require, sha
from p4_prepare import GRIDS, P1_LOCK, build_deck, case_plan, put, snapshots
from beamprop_normal_core import normal_width, remove_phase
from convergence_runs import symbols
from crossing import bpm_cross

P4_BASE = "d596b15b8b2d7bee1f5358555d9426ae77ce5278"
P1_EVIDENCE = "64992e0abcab663f110cfdd4883c2fff465450f9"
P4_DIR = f"{STUDY}/{HERE.name}"
WIDE = (45, 50, 55, 60)
PRIMARY = (.24, .18)
HOST_PHYSICAL_UPPER_BYTES = 16_900_000_000
PENDING_PEAK_012_P1_ANGLES = (57.5, 62.5, 65)
ROLES = ("control", "pair")
NATIVE_READY = "coordinator_admission_required"
NATIVE_BLOCKED = "dependencies_then_coordinator_admission"
FW_GATES = ["live_native_seat_and_license", "fullwave_memory_commit_disk_cpu", "isolated_attempt_directory",
            "input_fingerprint", "physical_7um_width_separated_port_and_margin_preflight"]
BPM_GATES = ["live_beamprop_seat_and_license", "beamprop_memory_commit_disk_cpu",
             "isolated_attempt_directory", "input_fingerprint", "wide_angle_geometry_preflight"]


def canonical(obj):
    return json.dumps(obj, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode()


def dependency(job, event="quality_pass"):
    return dict(job_id=job, required_event=event)


def array_bytes(obj):
    return (json.dumps(obj, indent=2, ensure_ascii=False) + "\n").encode()


def registry():
    payload = json.loads(blob(P1_EVIDENCE, f"{P1_DIR}/p1_native_checkpoint.json"))
    return {r["case_id"]: r for r in payload["cases"]}


def resource_anchors():
    manifest = json.loads(blob(P0, f"{STUDY}/simulation_manifest.json"))
    return {float(row["case_id"].split("_g")[1]): row for row in manifest["cases"]
            if row["case_id"].startswith("a45_g") and row["status"] == "new_native"}


def fw_resource(plan, anchor, role):
    observed = anchor["variants"][role]
    nx, ny, nz, nt = observed["nx_ny_nz_nt"]
    anchor_grid = float(anchor["case_id"].split("_g")[1])
    cdt = observed["time_step_ct_um"] * plan["grid_um"] / anchor_grid
    nt_proposed = math.ceil(plan["requested_stop_ct_um"] / cdt)
    work = plan["estimated_cells"] * nt_proposed
    seconds = math.ceil(observed["execution_seconds"] * work / (nx * ny * nz * nt))
    return dict(estimated_job_bytes=plan["planning_job_bytes"], estimated_wall_seconds=seconds,
                estimated_cells=plan["estimated_cells"], estimated_time_steps=nt_proposed,
                estimated_cell_steps=work, basis=f"P0 {anchor['case_id']} {role} 4-MPI cell-step scaling",
                measured_on_this_condition=False, reserves_are_separate=True)


def recovered_wide50():
    pin = json.loads((HERE / "p4_bpm_wide50_pin.json").read_bytes())
    angle = 50
    require(pin["angle_deg"] == angle and pin["matched_native"], "50-degree historical pairing invalid")
    grid, step, pad, pade, boundary, shift = pin["configuration"]
    row = dict(angle_deg=angle, stage="phase3_wide50_context", grid_um=grid, step_um=step,
               pad_um=pad, pade_order=pade, boundary=boundary, grid_shift_fraction_xy=shift,
               length_um=52/math.tan(math.radians(angle)))
    for role, archived in pin["members"].items():
        row.update({f"{role}_evidence": archived["path"], f"{role}_design_sha256": archived["input_sha256"],
                    f"{role}_monitor_sha256": archived["out_mon_sha256"],
                    f"{role}_log_sha256": archived["log_sha256"]})
    result = pair_record(row)
    for role, archived in pin["members"].items():
        require(result[f"{role}_solver_sha256"] == archived["solver_sha256"]
                and json.loads(result[f"{role}_basis_sha256"]) == archived["auxiliary_sha256"]
                and json.loads(result[f"{role}_options"]) == archived["options"], "50-degree fingerprint differs")
    require(math.isclose(result["fund_il_db"], pin["metrics"]["fund_extra_il_db"], abs_tol=1e-12)
            and result["fund_p3_status"] == "insufficient_tail", "50-degree historical scopes disagree")
    return result


def historical_bpm(queue):
    options = {}
    for row in queue:
        tag = f"bpm_archive_{row['angle_deg']}_{row['stage']}"
        options[tag] = row
    angles = range(1, 31)
    for row in csv_rows(P2, f"{P2_DIR}/beamprop_baseline_native.csv"):
        if float(row["angle_deg"]) in angles:
            a = row["angle_deg"]
            options.setdefault(f"bpm_archive_{a}_baseline", row)
    options["bpm_archive_50_phase3_wide50_context"] = recovered_wide50()
    return options


def bpm_geometry(angle, grid, step, pade, pair):
    raw = normal_width(bpm_cross(angle, grid, step, 24, pair, 0, True), angle)
    deck = symbols(remove_phase(raw), {"pade_order": pade, "pade_order_denominator": pade})
    text = deck.decode("ascii")
    tilted = text.split("segment 2", 1)[1].split("end segment", 1)[0]
    for end in ("begin", "end"):
        width = float(re.search(rf"{end}\.width = ([\d.]+)", tilted)[1])
        require(math.isclose(width * math.cos(math.radians(angle)), 7, abs_tol=1e-10), "bad tilted width")
    require(("PROF_STEPINDEX" in tilted) == pair and "launch_file = basis0.dat" in text,
            "wrong wide BPM source or geometry")
    return deck


def archived_rows(ctx):
    evidence, jobs = ctx["evidence"], ctx["jobs"]
    p1 = registry()
    for angle in (30, 35, 40, *WIDE, *PENDING_PEAK_012_P1_ANGLES):
        for grid in (.24, .18, .15, .12, .10):
            cid = f"a{angle:g}_g{grid:.2f}"
            if cid not in p1:
                continue
            row = p1[cid]
            prefix = f"fw_p1short_{cid}"
            matched = row["status"] in ("p1_matched_verified", "p0_reuse_verified")
            variants = row.get("variants", {})
            evidence[prefix] = dict(commit=P1_EVIDENCE, checkpoint=f"{P1_DIR}/p1_native_checkpoint.json",
                case_id=cid, status=row["status"], role_hashes={k: {
                    "evidence_path":v.get("evidence_path"), "input_sha256":v.get("input_sha256"),
                    "monitor_sha256":v.get("output_sha256", {}).get("out.tmn")}
                    for k,v in variants.items()})
            jobs.append(dict(job_id=prefix, kind="external_fullwave_pair", dispatch_state="reuse_only"
                             if matched else "external_p1_owned_pending", native_variants_to_dispatch=0,
                             depends_on=[], evidence_id=prefix, purpose="P1 short-domain context"))
    for tag, row in ctx["bpm_archives"].items():
        is_wide50 = row["stage"] == "phase3_wide50_context"
        table_commit = None if is_wide50 else (P4_BASE if "output_z_native_um" in row else P2)
        evidence[tag] = dict(table_commit=table_commit,
            local_pin="p4_bpm_wide50_pin.json" if is_wide50 else None,
            evidence_commit=row.get("evidence_commit", P0 if row["pair_evidence"].startswith(PHASE3) else P2),
            scope="wide_angle_through_only" if row["stage"] == "phase3_wide50_context" else "native_forward_BPM",
            fundamental_relative_il_db=row.get("fund_il_db", row.get("fund_extra_il_db")),
            p3_status=row.get("fund_p3_status"),
            output_z_native_um=float(row.get("output_z_native_um", row.get("output_monitor_z_um"))),
            output_separation_um=float(row.get("output_center_separation_x_um",
                                               row.get("output_monitor_separation_um"))),
            roles={r: {k: row[f"{r}_{k}"] for k in
                   ("evidence", "design_sha256", "monitor_sha256", "log_sha256")} for r in ROLES})
        jobs.append(dict(job_id=tag, kind="archived_beamprop_pair", dispatch_state="reuse_only",
                         depends_on=[], native_variants_to_dispatch=0, evidence_id=tag,
                         purpose="native forward baseline, relative observables and configuration resolution"))


def scope(angle, grid):
    if grid in PRIMARY:
        return "current_primary"
    if grid == .15 and angle % 5 == 0:
        return "current_support"
    if grid == .12 and (angle % 10 == 0 or angle == 55):
        return "current_support"
    if grid == .10 and angle in (45, 60):
        return "current_key_angle"
    if grid == .10 and angle == 7.5 or grid == .08 and angle in (7.5, 45, 60):
        return "conditional_key_validation"
    return "superseded"


def case_id(angle, grid):
    return f"a{angle:g}_g{grid:.2f}"


def bpm_plan_row(row):
    if "output_z_centered_um" in row:
        return row
    return dict(stage=row["stage"], source_z_centered_um=-float(row["length_um"])/2,
                output_z_centered_um=float(row["output_monitor_z_um"])-float(row["length_um"])/2)


def fullwave_plans(ctx, original):
    anchors = ctx["anchors"]
    peaks = dict((float(key), value) for key, value in
                 P1_LOCK["dispatch_profile"]["p0_peak_commit_bytes_by_grid"].items())
    peaks[.08] = math.ceil(peaks[.10] * (.10/.08)**3)
    plans = dict(original)
    for angle in range(1, 31):
        for grid in PRIMARY:
            cid = case_id(angle, grid)
            if cid not in plans or angle <= 4:
                tag = f"bpm_archive_{angle}_baseline"
                plan = case_plan(angle, grid, bpm_plan_row(ctx["bpm_archives"][tag]), peaks)
                decks = {r: build_deck(plan, r == "pair") for r in ROLES}
                plan["deck_sha256"] = {r: sha(raw) for r, raw in decks.items()}
                plans[cid] = (plan, decks)
    ref_50 = ctx["bpm_archives"]["bpm_archive_50_phase3_wide50_context"]
    for grid in GRIDS:
        if scope(50, grid) != "superseded":
            plan = case_plan(50, grid, ref_50, peaks)
            decks = {r: build_deck(plan, r == "pair") for r in ROLES}
            plan["deck_sha256"] = {r: sha(raw) for r, raw in decks.items()}
            plans[case_id(50, grid)] = (plan, decks)
    for angle in (7.5, 45, 60):
        fine_base = plans[case_id(angle, .24)][0]
        row = dict(stage=fine_base["matched_bpm_stage"],
                   source_z_centered_um=fine_base["input_reference_z_um"],
                   output_z_centered_um=fine_base["distances_um"][1])
        plan = case_plan(angle, .08, row, peaks)
        decks = {r: build_deck(plan, r == "pair") for r in ROLES}
        plan["deck_sha256"] = {r: sha(raw) for r, raw in decks.items()}
        plans[case_id(angle, .08)] = (plan, decks)
    require(set(GRIDS).issubset(anchors), "incomplete runtime anchors")
    return plans


def native_job(ctx, job, kind, purpose, state, priority, requirements, ref, deck, resource, gates, quality):
    fingerprint = dict(ctx["fingerprints"][ref], deck_sha256=sha(deck))
    work_key = sha(canonical(fingerprint))
    role = job.rsplit("_", 1)[-1]
    ctx["jobs"].append(dict(job_id=job, kind=kind, role=role, priority=priority,
        dispatch_state=state, purpose=purpose, depends_on=requirements, native_variants_to_dispatch=1,
        reference_fingerprint_id=ref, input_sha256=fingerprint["deck_sha256"], stable_work_key=work_key,
        solver_expected_output=fingerprint["expected_outputs"], resource_estimate=resource,
        admission_gates=gates, quality_gates=quality))
    ctx["decks"][job] = deck


def fw_requirements(angle, grid):
    if grid == .24 and angle in (30, 35, 40):
        return []
    if grid == .24:
        pilot = 40 if angle >= 45 else 30
        return [dependency(f"fw_long_{case_id(pilot, .24)}_pair")]
    parent = .24 if grid == .18 else .18
    if grid in (.10, .08):
        parent = next(v for v in (.12, .15, .18) if scope(angle, v) != "superseded") if grid == .10 else .10
    return [dependency(f"fw_long_{case_id(angle, parent)}_pair")]


def schedule_fullwave(ctx, plans, original):
    conditions = []
    for cid, (plan, decks) in plans.items():
        a, g = plan["angle_deg"], plan["grid_um"]
        category = scope(a, g)
        resource = fw_resource(plan, ctx["anchors"][g if g != .08 else .10], "control")
        estimated_over_capacity = resource["estimated_job_bytes"] > .79 * HOST_PHYSICAL_UPPER_BYTES
        output = dict(condition_id=cid, grid_um=g, angle_deg=a,
                      original_90=cid in original, scope=category,
                      included_in_current_denominator=category.startswith("current_"),
                      requested_port_z_um=plan["distances_um"][1],
                      aperture_other_core_clearance_um=plan["minimum_aperture_clearance_to_other_core_um"],
                      source_normal_separation_um=plan["source_normal_separation_um"],
                      source_to_input_reference_um=plan["source_to_reference_um"],
                      conditions_estimated_beyond_host=estimated_over_capacity,
                      archived_preparation_sha256=original[cid][0]["deck_sha256"] if cid in original else None,
                      current_plan_sha256=plan["deck_sha256"], variants=[])
        conditions.append(output)
        if category == "superseded":
            continue
        control_dependencies = fw_requirements(a, g)
        if category == "conditional_key_validation":
            threshold_id = f"peak_refinement_{cid}"
            ctx["jobs"].append(dict(job_id=threshold_id, kind="scientific_decision",
                dispatch_state="evidence_review_required", native_variants_to_dispatch=0,
                depends_on=control_dependencies, purpose="confirm key angle remains unresolved at prior grid"))
            control_dependencies = [dependency(threshold_id, "finer_grid_justified")]
        for role in ROLES:
            job = f"fw_long_{cid}_{role}"
            output["variants"].append(job)
            req = control_dependencies if role == "control" else [dependency(f"fw_long_{cid}_control")]
            status = ("resource_deferred_estimate" if estimated_over_capacity
                      else NATIVE_BLOCKED if req else NATIVE_READY)
            priority = "first_wave" if a in (30, 35, 40) and g == .24 else "grid_tier"
            quality = ["complete_original_native_output", "TM_input_overlap_and_flux_sign",
                       "monitor_center_normal_aperture_actual_grid", "late_time_windows"]
            if role == "pair":
                quality += ["matched_straight_same_deck_settings", "oblique_input_rejection",
                            "directional_resolution_floor"]
            native_job(ctx, job, "native_fullwave", "independent long-domain registered-port pair", status,
                priority, req, "fullwave_legacy4", decks[role],
                fw_resource(plan, ctx["anchors"][g if g != .08 else .10], role), FW_GATES, quality)
    return conditions


def schedule_wide(ctx):
    runtimes = csv_rows(P2, f"{P2_DIR}/beamprop_runtime_resources.csv")
    for a in (45, 55, 60):
        for label, grid, step, pade in (("base", .25, .35, 2), ("fine", .125, .175, 2),
                                         ("pade3", .25, .35, 3)):
            geometry = dict(angle_deg=a, transverse_grid_um=grid, propagation_step_um=step,
                pade_order=pade, core_width_normal_um=7, core_projected_width_um=7/math.cos(math.radians(a)),
                length_um=52/math.tan(math.radians(a)), nominal_exit_center_separation_um=26,
                reference_input_normal_separation_um=26*math.cos(math.radians(a)))
            prefix = f"bpm_wide_a{a}_{label}"
            ctx["wide_geometry"][prefix] = geometry
            for role in ROLES:
                if role == "pair":
                    req = [dependency(f"{prefix}_control")]
                elif label != "base":
                    req = [dependency(f"bpm_wide_a{a}_base_pair")]
                elif a > 45:
                    req = [dependency("bpm_wide_a45_base_pair")]
                else:
                    req = []
                profile = "pa2_BC_STBC_s0.25" if label == "base" else f"pa{pade}"
                name = f"a40_g{grid:g}_z{step:g}_p24_{profile}_{role}"
                rows = [r for r in runtimes if r["case"] == name and r["status"] == "success"]
                measured_wall = max(float(r["wall_s"]) for r in rows)
                estimated_job = math.ceil(45 * 2**20 * (.25/grid)**2)
                duration = max(5, math.ceil(2 * measured_wall * math.tan(math.radians(40)) /
                                            math.tan(math.radians(a))))
                native_job(ctx, f"{prefix}_{role}", "native_beamprop", "exploratory forward wide angle",
                    NATIVE_BLOCKED if req else NATIVE_READY, "wide_angle_conditional", req, "beamprop_wide",
                    bpm_geometry(a, grid, step, pade, role == "pair"),
                    dict(estimated_job_bytes=estimated_job, estimated_wall_seconds=duration,
                         basis=f"P2 {name} wall time scaled by length with 2x planning margin",
                         measured_on_this_condition=False, reserves_are_separate=True),
                    BPM_GATES, ["native_monitor_and_propagation_complete", "resolved_independent_output_samples",
                                "oblique_entrance_overlap_check", "forward_only_P3_floor"])


def analysis_nodes(ctx, conditions):
    ctx["jobs"].extend([
        dict(job_id="p4_40_existing_alignment_evidence", kind="archive_review", dispatch_state="reuse_only",
             depends_on=[dependency(f"fw_p1short_a40_g{g:.2f}", "evidence_verified") for g in PRIMARY],
             native_variants_to_dispatch=0, evidence_id="p4_40_existing_alignment_evidence",
             purpose="existing base mesh and polarization shape fits; no native relaunch"),
        dict(job_id="p4_40_phasor_contract", kind="offline", dispatch_state="offline_ready",
             depends_on=[dependency("p4_40_existing_alignment_evidence", "evidence_verified")],
             native_variants_to_dispatch=0, purpose="verify complex E/H export settings and power Gram on references",
             acceptance=["native_reference_for_complex_E_H_export", "half_domain_parity_and_sign",
                         "archive_new_decks_and_resource_fingerprint_before_native_request"]),
        dict(job_id="p4_40_common_mode_power", kind="analysis", dispatch_state="inputs_not_yet_acquired",
             depends_on=[dependency("p4_40_phasor_contract", "phase_preserving_export_verified"),
                         dependency("fw_long_a40_g0.24_pair")],
             native_variants_to_dispatch=0, purpose="common three-mode power requires separate calibrated phasor acquisition",
             acceptance=["calibrated_complex_E_H_available", "common_TM_Gram_and_power", "matching_native_ports"]),
    ])
    ctx["evidence"]["p4_40_existing_alignment_evidence"] = dict(
        commit=P4_BASE, files=["p4_40_mesh_evidence.json", "p4_40_mesh_comparison.csv",
                              "p4_40_evidence.json"])
    for row in conditions:
        if not row["variants"]:
            continue
        a, cid = row["angle_deg"], row["condition_id"]
        if a >= 55:
            bpm = dependency(f"bpm_wide_a{a:g}_base_pair")
        else:
            matching = [tag for tag, value in ctx["bpm_archives"].items() if float(value["angle_deg"]) == a]
            require(matching, f"missing BPM dependency at {a}")
            tag = next((key for key in matching if key.endswith("fine_grid_and_step")), matching[0])
            bpm = dependency(tag, "evidence_verified")
        ctx["jobs"].append(dict(job_id=f"compare_{cid}", kind="analysis",
            dispatch_state="dependencies_and_native_alignment_required",
            native_variants_to_dispatch=0, purpose="compare qualified same ports and common solver observables",
            depends_on=[dependency(f"fw_long_{cid}_pair"), bpm],
            acceptance=["actual_port_centers_normals_matched", "TM_fundamental_source_and_reference",
                        "use_qualified_common_modes_only", "censored_XT_values_remain_absent",
                        "wide_angles_exploratory_until_same_plane_and_refinement_controls"]))


def validate(ctx, conditions):
    jobs = {j["job_id"]: j for j in ctx["jobs"]}
    require(len(jobs) == len(ctx["jobs"]), "duplicate job ids")
    keys = [job["stable_work_key"] for job in jobs.values() if job["native_variants_to_dispatch"]]
    require(len(keys) == len(set(keys)), "duplicate native work fingerprints")
    visited, visiting = set(), set()

    def visit(job_id):
        require(job_id not in visiting, f"dependency cycle at {job_id}")
        if job_id in visited:
            return
        visiting.add(job_id)
        for edge in jobs[job_id]["depends_on"]:
            require(edge["job_id"] in jobs, f"unknown dependency in {job_id}: {edge['job_id']}")
            visit(edge["job_id"])
        visiting.remove(job_id)
        visited.add(job_id)

    for job in jobs:
        visit(job)
    require(sum(row["original_90"] for row in conditions) == 90, "history coverage was lost")
    for row in conditions:
        if row["scope"] == "superseded":
            require(not row["variants"] and not row["included_in_current_denominator"], "superseded dispatch")
    for grid in PRIMARY:
        require(all(any(row["angle_deg"] == a and row["grid_um"] == grid
                        and row["included_in_current_denominator"] for row in conditions)
                    for a in range(1, 31)), "missing low-angle primary target")
    for g in PRIMARY:
        item = jobs[f"fw_p1short_a40_g{g:.2f}"]
        require(item["dispatch_state"] == "reuse_only" and item["native_variants_to_dispatch"] == 0,
                "archived short-domain 40 degree case would rerun")
    require(all("0.06" not in job["job_id"] and not job["job_id"].startswith("bpm_wide_a50_")
                for job in jobs.values()), "0.06 or redundant 50-degree candidate")


def build():
    _, original = snapshots()
    csv_path = f"{P4_DIR}/p4_bpm_evidence.csv"
    archives = historical_bpm(csv_rows(P4_BASE, csv_path))
    base = next(row for row in archives.values()
                if float(row["angle_deg"]) == 40 and row["stage"] == "baseline")
    fingerprints = {
        "fullwave_legacy4": dict(P1_LOCK["input_fingerprint"],
                                 expected_outputs=["out.tmn", "log.txt", "execution.json"]),
        "beamprop_wide": dict(solver_sha256=base["control_solver_sha256"],
                             auxiliary_sha256=json.loads(base["control_basis_sha256"]),
                             options=dict(monitor_step_size=1, num_threads=2),
                             expected_outputs=["out.mon", "log.txt", "execution.json"]),
    }
    ctx = dict(native_dispatch_owner="P1 original coordinator", jobs=[], evidence={}, decks={},
               bpm_archives=archives, fingerprints=fingerprints, anchors=resource_anchors(), wide_geometry={})
    archived_rows(ctx)
    conditions = schedule_fullwave(ctx, fullwave_plans(ctx, original), original)
    schedule_wide(ctx)
    analysis_nodes(ctx, conditions)
    validate(ctx, conditions)
    count = Counter(r["scope"] for r in conditions)
    latest = dict(schema_version=1, owner=ctx["native_dispatch_owner"],
        requires_coordinator_admission=True, solver_launch_in_this_envelope=False,
        current_fullwave_pair_denominator=sum(r["included_in_current_denominator"] for r in conditions),
        fullwave_pair_scope_counts=dict(count),
        native_candidates_by_state=dict(Counter(j["dispatch_state"] for j in ctx["jobs"]
                                                 if j["native_variants_to_dispatch"])),
        original_conditions=90, retained_original_current=sum(r["original_90"] and
            r["included_in_current_denominator"] for r in conditions),
        original_superseded=sum(r["original_90"] and r["scope"] == "superseded" for r in conditions),
        original_conditional=sum(r["original_90"] and r["scope"] == "conditional_key_validation"
                                 for r in conditions),
        source_pins=dict(p0=P0, p1=P1_EVIDENCE, p2=P2, p4=P4_BASE),
        state_rules=dict(coordinator_admission_required="dependencies declared satisfied; live gates still apply",
                         dependencies_then_coordinator_admission="only release after exact parent event and live gates",
                         resource_deferred_estimate="leave queued; coordinator may reconsider with measured capacity",
                         reuse_only="verified archive, do not dispatch", external_p1_owned_pending="read P1 only",
                         superseded="historical inventory; outside active denominator; do not launch",
                         running="allow normal completion and archive even when a new scope excludes the condition"),
        excluded=dict(zero_degree="coincident cores have no independent optical ports",
                      sub_one_degree_fullwave="outside 1–30 degree target; keep BPM only",
                      grid_006="cancelled", speculative_008="only explicit key-angle conditional records",
                      bpm_50="reuse strictly verified Phase 3 through evidence; P3 lacks qualifying tail",
                      p1_peak_neighborhood_012="57.5, 62.5 and 65 use P1-owned short-domain evidence"),
        admission=dict(fullwave_profile=P1_LOCK["dispatch_profile"]["profile"],
            fullwave_mpi_ranks=4, fullwave_threads_per_rank=1, fullwave_efficiency_core_range=[16, 31],
            fullwave_disk_min_bytes=2**30, fullwave_large_job_physical_reserve_fraction_from_p0=.21,
            beamprop_default_physical_gib_min=2.75, beamprop_default_commit_gib_min=3.5,
            beamprop_default_disk_gib_min=10, beamprop_threads=2,
            resource_state="candidate estimates plus existing coordinator protections; check live before launch",
            reattach_retry="check complete native output and matching fingerprint before dispatching missing roles",
            exclusive_owner="global coordinator selects slots and enforces existing locks"),
        fingerprints=fingerprints, evidence=ctx["evidence"], wide_geometry=ctx["wide_geometry"],
        fullwave_conditions=conditions, jobs=ctx["jobs"])
    return latest, ctx["decks"]


def materialize(envelope, decks, job_id, fields):
    require(job_id in decks, "unknown native variant or condition superseded")
    job = next(j for j in envelope["jobs"] if j["job_id"] == job_id)
    fp = envelope["fingerprints"][job["reference_fingerprint_id"]]
    refs = {}
    for name, digest in fp["auxiliary_sha256"].items():
        if job["kind"] == "native_fullwave":
            require(fields is not None, "FullWAVE materialization requires --fields P0 orthogonal directory")
            raw = (fields / name).read_bytes()
        else:
            raw = blob(P0, f"{PHASE3}/00_baseline_audit/reference_fields/{name}")
            if sha(raw) != digest:
                raw = raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        require(sha(raw) == digest, f"reference field differs: {name}")
        refs[name] = raw
    path = HERE / "prepared" / "dispatch" / job_id
    require(path.resolve().is_relative_to(HERE), "preparation path leaves P4")
    require(sha(decks[job_id]) == job["input_sha256"], "materialized deck differs")
    put(path / "design.ind", decks[job_id])
    for name, raw in refs.items():
        put(path / name, raw)
    put(path / "candidate.json", array_bytes(dict(job=job, fingerprint=fp)))
    print(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--write", action="store_true")
    actions.add_argument("--verify", action="store_true")
    actions.add_argument("--materialize", metavar="JOB_ID")
    parser.add_argument("--fields", type=Path)
    args = parser.parse_args()
    if args.materialize or args.write:
        parser.error("P4 closeout: the former candidate plan is archived")
    envelope, _ = build()
    path = HERE / "p4_candidate_envelope.json"
    payload = array_bytes(envelope)
    archived = blob("a4ce7897e00c131f89647658a4ec8a0934ed9784", path.relative_to(ROOT).as_posix())
    require(archived == payload, "historical candidate envelope drift")
    print("Verified historical plan only. Current native dispatch remains closed.")
    print(json.dumps({k: envelope[k] for k in ("current_fullwave_pair_denominator",
        "fullwave_pair_scope_counts", "native_candidates_by_state", "original_superseded")}, indent=2))


if __name__ == "__main__":
    main()
