"""Compile the complete P3 case envelope for the sole FullWAVE coordinator."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "05_grid_shift_rotation"))
import p3_prepare as prep

SOURCE_P1 = "64992e0abcab663f110cfdd4883c2fff465450f9"
ARCHIVED_PORT = "95426ed9a9a0cbebaf5cdffb7883d7f504d39c73"
OUTPUT = HERE / "p3_coordinator_envelope.json"
NATIVE = prep.HERE / "_p3_native"
FIRST_ORDER = ("time_1.5", "shift_x0.5_z0", "shift_x0_z0.5", "shift_x0.5_z0.5",
               "pml_4", "domain_1.25")
FINE = {
    45: ("port_8", "port_12", "aperture_14"),
    60: ("shift_x0.5_z0.5", "time_1.5"),
    75: ("port_12", "aperture_14"),
    90: ("shift_x0.5_z0.5", "full_y"),
}
MIB = 2**20


def load_json(path):
    return json.loads(path.read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def evidence_root(info):
    return {"strict_history": "p0-history", "cpu_benchmark": "p0-benchmark",
            "new_native": "p0-runs"}[info.get("evidence_root", info["source"])]


def verified_anchors(manifest, roots):
    evidence = {}
    eligible = {"new_native", "strict_history", "mixed_native_strict_history"}
    for angle in prep.ANGLES:
        for grid in (.24, .18, .15, .12, .10):
            cid = prep.identifier(angle, grid)
            record = next(r for r in manifest["cases"] if r["case_id"] == cid)
            require(record["status"] in eligible, f"Unqualified anchor {cid}")
            evidence[cid] = {}
            for role, paired in (("control", False), ("pair", True)):
                info = record["variants"][role]
                root = evidence_root(info)
                rel = Path(info["evidence_path"])
                require(not rel.is_absolute() and ".." not in rel.parts, f"Invalid archive path {rel}")
                folder = roots[root] / rel
                sha = prep.digest(prep.design_for(angle, grid, paired))
                require(sha == info["input_sha256"], f"Anchor deck mismatch {cid}/{role}")
                files = {**info["output_sha256"], "design.ind": sha,
                         "log.txt": info["native_log_sha256"]}
                for name, expected in files.items():
                    require(prep.digest((folder / name).read_bytes()) == expected,
                            f"Archive hash mismatch {cid}/{role}/{name}")
                for name, expected in manifest["input_fingerprint"]["auxiliary_sha256"].items():
                    require(prep.digest((folder / name).read_bytes()) == expected,
                            f"Archived mode hash mismatch {cid}/{role}/{name}")
                execution = load_json(folder / "execution.json")
                expected = dict(manifest["input_fingerprint"], input_sha256=sha)
                require(execution["success"] and execution["return_code"] == 0
                        and execution["parameters"] == expected,
                        f"Archive fingerprint mismatch {cid}/{role}")
                evidence[cid][role] = dict(
                    root=root, attempt=rel.as_posix(), files_sha256=files,
                    execution_sha256=prep.digest((folder / "execution.json").read_bytes()),
                    achieved_ct_um=info["final_ct_um"], achieved_cdt_um=info["time_step_ct_um"],
                    execution_seconds=info.get("execution_seconds"),
                    peak_commit_bytes=info.get("job_peak_commit_bytes"))
    return evidence


def proposed_rows():
    for row in prep.matrix():
        yield row, "original_328", []
    by_label = {label: (factor, level, state) for factor, level, label, state in prep.conditions()}
    for angle, labels in FINE.items():
        for grid in (.15, .12, .10):
            base = prep.identifier(angle, grid)
            baselines = "priority_anchor_reuse"
            for label in ("baseline", *labels):
                factor, level, state = by_label[label]
                deps = []
                if label != "baseline":
                    if grid == .15 and angle in (60, 90):
                        coarse = prep.identifier(angle, .18)
                        deps.append({"case_id": f"{coarse}_{label}", "require": "verified_control_with_fine_followup_trigger"})
                    elif grid != .15:
                        previous = {.12: .15, .10: .12}[grid]
                        deps.append({"case_id": f"{prep.identifier(angle, previous)}_{label}",
                                     "require": "verified_control_with_fine_followup_trigger"})
                yield dict(case_id=f"{base}_{label}", baseline_id=base, angle_deg=angle,
                           grid_um=f"{grid:.2f}", factor=factor, level=level,
                           priority=baselines if label == "baseline" else "fine_targeted",
                           prep_status=state, required_check=prep.CHECKS[factor]), "fine_targeted", deps
        base = prep.identifier(angle, .08)
        row = dict(case_id=f"{base}_baseline", baseline_id=base, angle_deg=angle,
                   grid_um="0.08", factor="baseline", level="0", priority="conditional_008",
                   prep_status="pending_p0_anchor", required_check="P0 owns priority 0.08 evidence")
        yield row, "conditional_008", [{"case_id": base, "require": "P0_unresolved_key_angle_and_resource_admission"}]


def config_number(deck, name, default=None):
    match = re.search(rb"(?m)^" + name.encode() + rb" = ([^\r\n]+)", deck)
    if match:
        return float(match[1])
    if default is not None:
        return default
    raise ValueError(f"Missing deck parameter {name}")


def estimate(row, deck, anchor, profile):
    grid = float(row["grid_um"])
    pml = [config_number(deck, f"fdtd_pml_width_{axis}") for axis in "xyz"]
    xrange = config_number(deck, "boundary_max") - config_number(deck, "boundary_min")
    ymin, ymax = (config_number(deck, f"boundary_{bound}_y") for bound in ("min", "max"))
    zrange = config_number(deck, "domain_max") - config_number(deck, "domain_min")
    span = (xrange + 2*pml[0], ymax-ymin + pml[1]*(1 if ymin == 0 else 2),
            zrange + 2*pml[2])
    def cells(lengths):
        return math.prod(math.ceil(size / grid) for size in lengths)
    baseline_cells = cells((40, 12, 40))
    actual_cells = cells(span)
    ratio = actual_cells / baseline_cells
    historical = max((a.get("peak_commit_bytes") or 0 for a in anchor.values()), default=0)
    baseline_bytes = max(profile["p0_peak_commit_bytes_by_grid"].get(row["grid_um"], 0), historical)
    estimated = max(math.ceil(baseline_bytes * ratio), 130 * actual_cells + 420*MIB)
    stop = config_number(deck, "fdtd_stop_time")
    observed_seconds = max((a.get("execution_seconds") or 0 for a in anchor.values()), default=0)
    seconds = math.ceil(max(observed_seconds, 60) * ratio * stop / 150) if anchor else None
    extra = 256*MIB if row["factor"] == "complex_field_capture" else 0
    return dict(cells_estimate=actual_cells, active_span_with_pml_um=span, stop_ct_um=stop,
                estimated_role_peak_commit_bytes=estimated,
                estimated_role_seconds=seconds, minimum_free_disk_bytes=profile["disk_free_min_bytes"]+extra,
                reserve_fraction=.21 if estimated >= 800*MIB else .25, mpi_ranks=4, threads_per_rank=1,
                required_affinity=profile["logical_cpu_affinity"],
                timeout_seconds=max(1200, 3*seconds) if seconds is not None else None)


def envelope(manifest, profile, evidence):
    stamp = prep.digest(prep.study_blob(ARCHIVED_PORT, "06_boundary_time_port_controls/p3_archived_port_evidence.json"))
    archived = json.loads(prep.study_blob(ARCHIVED_PORT, "06_boundary_time_port_controls/p3_archived_port_evidence.json"))
    rows = []
    for row, population, deps in proposed_rows():
        cid, base = row["case_id"], row["baseline_id"]
        anchor, flags = evidence.get(base), row["prep_status"]
        established = ({"case_id": base, "require": "p0_matched_baseline_sha256_verified"}
                       if anchor else None)
        reference = "new_matched_control_required"
        evidence_state, resources, roles = "independent_control_unmeasured", None, {}
        dependencies = ([established] if established else []) + deps
        if flags in ("pinned_baseline", "deck_prepared"):
            decks = {role: prep.deck_for(row, role == "pair") for role in ("control", "pair")}
            resources = estimate(row, decks["pair"], anchor, profile)
            for role, deck in decks.items():
                sha = prep.digest(deck)
                old = anchor.get(role)
                reuse = old if old and old["files_sha256"]["design.ind"] == sha else None
                roles[role] = dict(input_sha256=sha, disposition="strict_archive_reuse" if reuse else "needs_native",
                                   archived_attempt=reuse)
            if all(v["archived_attempt"] for v in roles.values()):
                require(flags == "pinned_baseline", f"Unexpected alias of an independent control: {cid}")
                state, queue = "verified_reuse", "evidence_only"
                reference, evidence_state = "strict_matched_pair_reuse", "verified_p0_baseline"
            elif deps:
                state, queue = "waiting_case_trigger", "conditional"
            elif row["priority"] in {"first_024", "confirm_018"}:
                state = "candidate_ready"
                queue = "light_first_wave" if row["priority"] == "first_024" else "light_confirmation"
            else:
                state = "candidate_ready"
                queue = ("heavy_priority" if population == "fine_targeted" or
                         resources["estimated_role_peak_commit_bytes"] >= 1600*MIB else "regular")
        elif flags == "pending_p0_anchor":
            state, queue = "await_p0_key_angle_admission", "conditional_008"
            row_for_estimate = {**row, "prep_status": "pinned_baseline"}
            resources = estimate(row, prep.deck_for(row_for_estimate, True), {}, profile)
            reference = "pending_p0_pair_and_direct_evidence"
        else:
            state, queue = flags, "technical_dependency"
            reference = "await_technical_dependency"
            if flags == "offline_after_phasors":
                dependencies.append({"case_id": f"{base}_phasors", "require": "verified_complete_complex_ports"})
            else:
                capability = {
                    "rotation_port_unverified": "verified_rotated_TM_launch_monitor_and_reference",
                    "disable_switch_unverified": "documented_2020_03_disable_control_and_readback",
                    "export_pending": "registered_native_index_export_with_grid_and_provenance",
                }[flags]
                dependencies.append({"require": capability})
        summary = None
        if base in archived["native_pairs"]:
            summary = dict(index_commit=ARCHIVED_PORT, source_case=base, coverage="original_planes_only",
                           usable_as_new_control=False)
        rows.append(dict(**row, population=population, readiness=state, queue=queue,
                         dependencies=dependencies, estimate=resources, roles=roles,
                         reference_policy=reference, existing_native_status=evidence_state,
                         archived_port_diagnostic=summary))
    original = [row for row in rows if row["population"] == "original_328"]
    require(len(original) == 328 and len({r["case_id"] for r in rows}) == len(rows), "Case coverage changed")
    index = {r["case_id"]: r for r in rows}
    ordered = {}
    for name in ("light_first_wave", "light_confirmation", "heavy_priority", "regular", "conditional",
                 "conditional_008", "technical_dependency", "evidence_only"):
        selected = [r for r in rows if r["queue"] == name]
        if name.startswith("light"):
            selected.sort(key=lambda r: FIRST_ORDER.index(r["case_id"].split("_", 2)[2]))
        elif name == "heavy_priority":
            selected.sort(key=lambda r: (r["population"] != "fine_targeted", -float(r["grid_um"]),
                                         (45, 60, 75, 90).index(r["angle_deg"]), r["case_id"]))
        ordered[name] = [r["case_id"] for r in selected]
    require(sum(map(len, ordered.values())) == len(index), "Queue identities do not partition envelope")
    return dict(
        schema="p3.fullwave.case-envelope.v1", authorizing_coordinator="P1",
        base_commit=prep.P0, resource_profile_pin=SOURCE_P1, archived_port_evidence_sha256=stamp,
        shared_input_fingerprint=manifest["input_fingerprint"],
        native_single_variant=True, native_dispatches_performed=0,
        native_root_from_study="05_grid_shift_rotation/_p3_native",
        release_interface={"script": "06_boundary_time_port_controls/p3_coordinator_worker.py",
                           "parameters": ["--case", "--role", "--install", "--history"],
                           "launch_flag": "--coordinator-release",
                           "local_lock_from_native_root": "p3_variant.lock",
                           "global_slot_owner": "P1; P3 holds no P1 lock"},
        scope={"original_conditions": len(original), "additional_evidence_targeted": len(rows)-len(original),
               "all_rows": len(rows), "strict_p0_unique_pairs": len(evidence),
               "archived_port_diagnostic_only": len(archived["native_pairs"]),
               "superseded_routine_fine_grid_scan": True},
        counts=dict(sorted(Counter(r["readiness"] for r in rows).items())),
        queue=ordered, cases=index,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p0-native", type=Path, required=True)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    manifest = json.loads(prep.study_blob(prep.P0, "simulation_manifest.json"))
    locked = json.loads(prep.study_blob(SOURCE_P1, "03_fullwave_angle_sweep/p1_config_lock.json"))
    profile = locked["dispatch_profile"]
    require(locked["input_fingerprint"] == manifest["input_fingerprint"], "P0/P1 fingerprint mismatch")
    roots = {"p0-runs": args.p0_native / "runs", "p0-benchmark": args.p0_native / "cpu_benchmark",
             "p0-history": args.history / "02_fullwave_convergence"}
    archive = verified_anchors(manifest, roots)
    data = envelope(manifest, profile, archive)
    encoded = json.dumps(data, indent=2) + "\n"
    if args.write:
        OUTPUT.write_bytes(encoded.encode("utf-8"))
    else:
        require(OUTPUT.read_text(encoding="utf-8") == encoded, "Stored coordinator envelope differs")
    print(json.dumps(dict(scope=data["scope"], counts=data["counts"],
                          queues={q: len(ids) for q, ids in data["queue"].items()}), indent=2))


if __name__ == "__main__":
    main()
