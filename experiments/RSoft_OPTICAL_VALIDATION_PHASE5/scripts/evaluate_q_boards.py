"""Reproduce Q board ledgers from frozen geometry and upstream evidence, without an optical solver."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys

PHASE = Path(__file__).resolve().parents[1]
ROOT = PHASE.parents[1]
sys.path[:0] = [str(PHASE / subdir) for subdir in ("00_audit", "M_single_channel_budget")]

from audit_geometry import crossing_items, primitives
from budget_model import ANGLE_EPS, Geometry, Library, SCENARIOS, SCALAR_FUND, rows, sha
from build_budget import h_candidate, ledger, route_index, route_summary
import numpy as np

A = "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv"
A_INDEX = "00_audit/geometry_evidence.json"
M = "M_single_channel_budget/"
P = "P_material_fabrication_sensitivity/"
N = "N_incoherent_multimode_network/"
H = "H_crossing_loss_convergence/crossing_loss_final_v2.csv"
I = "I_directional_crossing_crosstalk/crossing_crosstalk_final_v2.csv"
K = "K_multiple_crossing/optical_coverage.csv"
L = "L_interlayer_proximity/mapping/board_optical_coverage.csv"
J = "J_real_geometry_crossing/"
I_LEGACY = "I_directional_crossing_crosstalk/g4_coverage_vs_frozen.json"
LEGACY_EVENT_MAP = "experiments/RSoft_FINAL/board_results/crossing_event_mapping.csv"
SOURCE_ANCHORS = {
    A: "1e953f6fdaa940b15e70693625e14a47572b0fea1c4c0510b8218fb59a28813b",
    A_INDEX: "a64dd9c1dbe769247669ff888341493f3b426163df8f799bfc1e0ff0923868b1",
    M + "board_per_route_loss_v2.csv": "aae7df075c073b51fdc88b02e2e70e614b4d06b83418698ff64004b58dc3e2a8",
    M + "route_component_intervals.csv": "289e0da6f36ac55477cf3afeb995dc1b3272928674bd72125ad3e67500bdcc85",
}
V = "experiments/variable_bend_radius_1024/"
REAL512 = "REAL512_TOPOLOGY_MIGRATION_20H_R15"
EXPERIMENTS512 = ROOT / REAL512 / "03_experiments"
CROSSINGS = dict(G4=1283, variable_radius=1266, G5=4136, G6=4578, G7=4353)
OUTPUTS = (
    "Q_scheme_inventory.csv", "Q_board_summary.csv", "Q_route_loss.csv",
    "Q_loss_component_coverage.csv", "Q_crossing_coverage.csv", "Q_crosstalk_coverage.csv",
    "Q_sensitivity.csv", "Q_crosstalk_route_mask.csv", "Q_engineering_diagnostics.csv",
    "Q_BOARD_COMPARISON_REPORT.md", "Q_board_verification.json",
)
MEASURES = {
    "nominal_propagation_db": "nominal_coefficient",
    "A_lift_db": "local_A_m0_launch",
    "A_crossing_db": "local_A_m0_launch",
    "A_local_subtotal_db": "local_A_m0_launch",
    "nominal_plus_A_scoped_subtotal_db": "nominal_plus_local_A",
    "B_arc_candidate_db": "B_engineering_candidate",
    "B_compound_candidate_db": "B_engineering_candidate",
    "B_crossing_candidate_db": "B_engineering_candidate",
    "B_candidate_subtotal_db": "B_engineering_candidate",
    "complete_budget_db": "missing_complete_route",
    "direct_crosstalk_linear": "missing_complete_route",
    "multistage_crosstalk_linear": "missing_complete_route",
}
ARCHIVED_INPUTS = (
    A, A_INDEX, "00_audit/audit_geometry.py", H, I, I_LEGACY, K, L,
    "H_crossing_loss_convergence/off_grid_validation.csv",
    J + "independent_model_validation.csv",
    J + "curvature_effect_validation.csv", J + "J_verification.json",
    M + "budget_model.py", M + "build_budget.py", M + "board_per_route_loss_v2.csv",
    M + "loss_component_coverage.csv", M + "loss_uncertainty_budget.csv",
    M + "route_component_intervals.csv", M + "engineering_diagnostics.csv",
    P + "Q_HANDOFF.json", P + "propagation_per_route.csv",
    N + "network_validity_mask.npz", N + "board_multistage_crosstalk.csv",
    "G_fullwave_power_normalization/G_verification.json",
    "H_crossing_loss_convergence/H_verification.json",
    "I_directional_crossing_crosstalk/I_verification.json",
    "K_multiple_crossing/K_verification.json", "L_interlayer_proximity/L_verification.json",
    "O_coherent_scattering_network/P_Q_HANDOFF.json",
    "F_s_bend_extension/frozen_A_raw_power.csv", "F_s_bend_extension/F_verification.json",
    "B_planar_single_arc/planar_single_arc_loss.csv",
    "C_planar_composite_arc/planar_composite_arc_loss.csv",
)


def table(name):
    return rows(PHASE / name)


def read_json(path):
    return json.loads(path.read_bytes())


def paths_for_inputs():
    paths = [PHASE / name for name in ARCHIVED_INPUTS]
    b_table = PHASE / "B_planar_single_arc/planar_single_arc_loss.csv"
    paths.extend(b_table.parent / row["source"] for _, row in rows(b_table)
                 if row["evidence_grade"] == "B")
    paths.extend([ROOT / "experiments/RSoft_OPTICAL_VALIDATION_PHASE4/scripts/analytic_geometry.py",
                  ROOT / REAL512 / "comparison.csv", ROOT / V / "comparison.csv",
                  ROOT / V / "00_baseline_frozen/routes_l3d.json", ROOT / V / "routes_l3d.json",
                  ROOT / REAL512 / "04_best_valid/routes_l3d.json", ROOT / LEGACY_EVENT_MAP, Path(__file__)])
    paths.extend(EXPERIMENTS512.glob("**/routes_l3d.json"))
    paths.extend(EXPERIMENTS512.glob("**/repaired_routes.json"))
    return sorted({path.relative_to(ROOT).as_posix() for path in paths})


def provenance_hashes(portable_manifest):
    original, portable = {}, {}
    substitutions = {r["restore_as"]: r for _, r in rows(portable_manifest)
                     if r["transformation"] == "portable_workspace_provenance"} if portable_manifest else {}
    for name in paths_for_inputs():
        actual = sha(ROOT / name)
        path = ROOT / name
        phase_name = path.relative_to(PHASE).as_posix() if path.is_relative_to(PHASE) else None
        expected = SOURCE_ANCHORS.get(phase_name)
        rule = substitutions.get(phase_name)
        if rule:
            if not expected or expected != rule["source_sha256"] or actual != rule["restored_sha256"]:
                raise ValueError(f"{phase_name}: portable provenance or frozen original SHA mismatch")
            portable[name] = actual
            original[name] = expected
        else:
            if expected and actual != expected:
                raise ValueError(f"{phase_name}: frozen original SHA mismatch")
            original[name] = actual
    return original, portable


def write_csv(out, name, records):
    if not records:
        raise ValueError(f"{name} must include coverage or missing-state rows")
    columns = list(dict.fromkeys(k for row in records for k in row))
    path = out / name
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    temporary.replace(path)


def write_text(out, name, text):
    path = out / name
    temporary = path.with_suffix(".tmp")
    temporary.write_text(text, encoding="utf-8", newline="\n")
    temporary.replace(path)


def number(value):
    return float(value) if value not in ("", None) else None


def stats(values):
    result = dict.fromkeys(("mean", "median", "population_sd", "p90", "p95", "p99", "min", "max", "span"))
    if values:
        ordered = sorted(values)

        def percentile(p):
            i = (len(ordered) - 1) * p
            lo = math.floor(i)
            return ordered[lo] + (ordered[math.ceil(i)] - ordered[lo]) * (i - lo)

        result.update(mean=statistics.fmean(ordered), median=statistics.median(ordered),
                      population_sd=statistics.pstdev(ordered), p90=percentile(0.90),
                      p95=percentile(0.95), p99=percentile(0.99), min=ordered[0],
                      max=ordered[-1], span=ordered[-1] - ordered[0])
    return result


def source_class(path):
    folder = path.parent
    if folder.name in {"E4-A", "E4-B"}:
        return f"512_{folder.name}", "released_comparison_arm"
    if folder.parent.name == "seeds":
        suffix = "_pre_repair" if path.name == "routes_l3d.json" else "_repaired"
        return f"512_E2_seed_{folder.name}{suffix}", "full_intermediate_export"
    if folder.parent == EXPERIMENTS512:
        return f"512_{folder.name.split('_')[0]}", "released_scheme"
    return f"512_E1_{folder.relative_to(EXPERIMENTS512).as_posix().replace('/', '_')}", "plane_fragment"


def public_source(scheme, original):
    if scheme in {"G5", "G6", "G7"}:
        return "phase3:09_scheme_comparison/frozen_geometry_evidence.csv::" + scheme
    return original.replace("\\", "/")


def geometry_key(routes):
    return hashlib.sha256(json.dumps(sorted(routes, key=lambda r: r["route_id"]),
                                     sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def collect_inventory():
    schemes = read_json(PHASE / A_INDEX)["schemes"]
    inventories = {}
    typed_source_keys = {}
    supplementary = {}
    for scheme, meta in schemes.items():
        is_missing = scheme == "512_E0"
        expected = 512 if scheme.startswith("512_") else 1024
        counts = meta.get("records", {})
        inventories[scheme] = dict(scheme=scheme, expected_routes=expected, typed_routes=counts.get("route", 0),
                                   status=meta["status"], source_class="released_scheme",
                                   same_layer_events=counts.get("crossing"),
                                   projected_events_A_80um=counts.get("projected_crossing", 0) if counts else None,
                                   published_crossing_count=meta.get("released_crossing_count"),
                                   source=public_source(scheme, meta["source"]), source_sha256=meta["sha256"],
                                   geometry_evidence=A_INDEX, alias_of=meta.get("alias_of"))
        if not is_missing and not counts and not meta.get("alias_of"):
            raise ValueError(f"{scheme}: absent frozen geometry and alias")
        if scheme not in {"G5", "G6", "G7"}:
            path = ROOT / inventories[scheme]["source"]
            if sha(path) != meta["sha256"]:
                raise ValueError(f"{scheme}: source geometry SHA mismatch")
            if counts:
                typed_source_keys[geometry_key(read_json(path)["routes"])] = scheme
    for _, row in rows(ROOT / REAL512 / "comparison.csv"):
        scheme = f"512_{row['stage']}"
        if scheme in inventories:
            inventories[scheme]["published_crossing_count"] = int(row["same_height_crossings"])
    for path in sorted([*EXPERIMENTS512.glob("**/routes_l3d.json"),
                        *EXPERIMENTS512.glob("**/repaired_routes.json")],
                       key=lambda p: (p.name != "repaired_routes.json", p.as_posix())):
        scheme, kind = source_class(path)
        if scheme in inventories:
            continue
        doc = read_json(path)
        routes = doc.get("routes", [])
        typed = sum(bool(r.get("parts")) and r.get("status") not in {"failed", "unrouted"} for r in routes)
        alias = None
        if typed == 512:
            alias = typed_source_keys.get(geometry_key(routes))
            if alias is None:
                typed_source_keys[geometry_key(routes)] = scheme
                supplementary[scheme] = routes
        status = "identical_source_alias" if alias else "parsed" if typed == 512 else "plane_fragment_only"
        inventories[scheme] = dict(scheme=scheme, expected_routes=512, typed_routes=typed, status=status,
                                   source_class=kind, source=path.relative_to(ROOT).as_posix(), source_sha256=sha(path),
                                   geometry_evidence="Q_typed_centerline_reconstruction" if not alias and typed == 512 else "",
                                   alias_of=alias)
    for _, row in rows(ROOT / REAL512 / "comparison.csv"):
        scheme = f"512_{row['stage']}"
        inventories[scheme]["published_crossing_count"] = int(row["same_height_crossings"])
    for line, row in rows(ROOT / V / "comparison.csv"):
        if row["routed_all"] != "True" or not row["crossings_3d_repaired"]:
            continue
        if row["experiment"] == "E2_variable_radius" and row["arm"] == "E0_frozen_baseline":
            continue
        inventories[f"variable_attempt_line_{line}"] = dict(
            scheme=f"variable_attempt_line_{line}", expected_routes=1024, typed_routes=0,
            status="summary_only_no_typed_route_export", source_class="historical_experiment_record",
            published_crossing_count=int(row["crossings_3d_repaired"]),
            source=f"{V}comparison.csv:{line}", detail=f"{row['experiment']}/{row['arm']}/seed {row['seed']}")
    return inventories, supplementary


def extra_geometry(scheme, route_docs, source):
    geo = Geometry()
    flat = []
    profile_rows = defaultdict(list)
    for doc in route_docs:
        rid = str(doc["route_id"])
        key = scheme, rid

        def emit(kind, route_id, **entry):
            row = dict.fromkeys(("radius_mm", "height_um", "signed_angle_deg", "members", "segment_b"), "")
            row.update(scheme=scheme, route_a=rid, record_type=kind, source=source,
                       audit_line=f"route-{route_id}", **entry)
            if kind == "route":
                geo.routes[key] = row
            if kind in {"line", "arc", "transition"}:
                geo.primitive[key][row["segment_a"]] = row
                profile_rows[key].append(row)
            if kind in {"single_arc", "compound_arc", "transition"}:
                geo.structures[key].append(row)

        entries, error = primitives(doc, emit, [])
        if error is not None and error > 1e-6:
            raise ValueError(f"{scheme}/{rid}: 3-D length differs by {error} mm")
        geo.validate_route(key)
        flat.extend(entries)
    no_frozen_event_table = PHASE / "board_results" / "unavailable_for_intermediate_export"
    raw_events, _, _, overlaps = crossing_items(flat, no_frozen_event_table)
    events = []
    projected = 0
    for row in raw_events:
        if row["record_type"] != "crossing":
            projected += 1
            continue
        row.update(scheme=scheme, source=source, audit_line=row["id"],
                   route_a=str(row["route_a"]), route_b=str(row["route_b"]))
        events.append(row)
        geo.pair_events[scheme] += 1
        for side in ("a", "b"):
            geo.crossings[(scheme, row[f"route_{side}"])].append((row, side))
    if len(geo.routes) != 512:
        raise ValueError(f"{scheme}: unexpected distinct route count")
    return geo, profile_rows, events, projected, overlaps


def canonical_geometry():
    geo = Geometry()
    profiles = defaultdict(list)
    events = []
    for ln, row in table(A):
        kind = row["record_type"]
        key = row["scheme"], row["route_a"]
        row["audit_line"] = ln
        if kind == "route":
            geo.routes[key] = row
        if kind in {"line", "arc", "transition"}:
            geo.primitive[key][row["segment_a"]] = row
            profiles[key].append(row)
            if kind == "transition":
                geo.structures[key].append(row)
        if kind in {"single_arc", "compound_arc"}:
            geo.structures[key].append(row)
        if kind == "crossing":
            events.append(row)
            geo.pair_events[key[0]] += 1
            for side in ("a", "b"):
                geo.crossings[(row["scheme"], row[f"route_{side}"])].append((row, side))
    for scheme, n in CROSSINGS.items():
        if geo.pair_events[scheme] != n:
            raise ValueError(f"{scheme}: same-layer geometry count disagrees with frozen record")
    return geo, profiles, events


def profile_summary(geo, key, profile):
    lifts = [float(r["height_um"]) for r in profile if r["record_type"] == "transition"]
    arc_radii = [float(r["radius_mm"]) for r in profile if r["record_type"] == "arc"]
    cross = [r for r, _ in geo.crossings[key]]
    return dict(
        planar_arc_count=len(arc_radii), minimum_planar_radius_mm=min(arc_radii, default=None),
        planar_arc_R15_count=sum(abs(r - 15.0) < 1e-7 for r in arc_radii),
        single_arc_count=sum(r["record_type"] == "single_arc" for r in geo.structures[key]),
        compound_arc_count=sum(r["record_type"] == "compound_arc" for r in geo.structures[key]),
        lift_count=len(lifts), lift_up_count=sum(h > 0 for h in lifts), lift_down_count=sum(h < 0 for h in lifts),
        lift_absolute_height_sum_um=math.fsum(map(abs, lifts)), max_lift_abs_height_um=max(map(abs, lifts), default=None),
        same_layer_cross_event_incidence=len(cross),
        same_layer_distinct_counterparts=len({r["route_b"] if r["route_a"] == key[1] else r["route_a"] for r in cross}),
        cross_lt_45_count=sum(float(r["angle_deg"]) < 45 for r in cross),
        cross_min_angle_deg=min((float(r["angle_deg"]) for r in cross), default=None),
    )


def lift_crossing_masks(geo, events, lib, m_event_grades, sources):
    output = []
    index = {key: route_index(geo, key) for key in geo.routes}
    for row in events:
        scheme, event = row["scheme"], row["id"]
        theta = float(row["angle_deg"])
        reason = h_candidate(geo, index, row)
        match = [lib.cross(row, scope)[0] if reason is None else None for scope in ("fund", "guided")]
        if reason is None:
            reason = lib.cross(row, "fund")[1]
        grades = [v.grade if v else "E" for v in match]
        if (scheme, event) in m_event_grades and m_event_grades[scheme, event] != {grades[0]}:
            raise ValueError(f"{scheme}/{event}: H projection and M ledger grade mismatch")
        exact_angle = next((angle for angle in lib.crossing["fund"] if abs(theta - angle) <= ANGLE_EPS), None)
        source = f"{A}:{row['audit_line']}" if isinstance(row["audit_line"], int) else sources[scheme]
        output.append(dict(scheme=scheme, event_id=event, route_a=row["route_a"], route_b=row["route_b"],
                           station_a_mm=row["s_a_mm"], station_b_mm=row["s_b_mm"], angle_deg=theta,
                           structure=row["structure"], z_a_mm=row["z_a_mm"], z_b_mm=row["z_b_mm"],
                           H_exact_A_angle_candidate_deg=exact_angle, H_geometry_and_port_pass=match[0] is not None,
                           H_reason=reason, scalar_fund_grade=grades[0], scalar_guided_grade=grades[1],
                           scalar_fund_A_db=match[0].loss_db if grades[0] == "A" else None,
                           scalar_guided_A_db=match[1].loss_db if grades[1] == "A" else None,
                           scalar_fund_B_db=match[0].loss_db if grades[0] == "B" else None,
                           scalar_guided_B_db=match[1].loss_db if grades[1] == "B" else None,
                           observed_fund_numeric_db=match[0].numerical_db if match[0] else None,
                           observed_guided_numeric_db=match[1].numerical_db if match[1] else None,
                           K_exclusive_group="G4/417/341;342" if scheme == "G4" and event in {"341", "342"} else "",
                           board_direct_absolute_grade="E", source=source))
    return output


def route_loss_row(row, unc, route_geometry):
    result = {k: row[k] for k in (
        "scheme", "route_id", "scenario", "path_length_3d_mm", "local_owner_denominator",
        "local_owner_A_count", "local_owner_B_count", "local_owner_uncovered_count", "near_interval_incidence",
        "near_absolute_qualified", "near_conditional_pair_B_incidence", "near_without_screened_third_incidence",
        "mode_chain_denominator", "mode_chain_qualified", "unsupported_reason",
    )}
    result.update(route_geometry)
    for key in MEASURES:
        result[key] = number(row.get(key)) if key != "nominal_plus_A_scoped_subtotal_db" or row["scenario"] in SCALAR_FUND else None
    result.update(A_observed_numerical_linear_sum_db=number(unc.get("A_observed_linear_sum_db")),
                  A_numeric_covered=unc.get("A_with_numerical_observation"),
                  pressure_groups=unc.get("stress_groups"), pressure_union_mm=unc.get("stress_union_mm"),
                  hypothetical_pressure_increment_low_db=number(unc.get("stress_low_increment_db")),
                  hypothetical_pressure_increment_high_db=number(unc.get("stress_high_increment_db")),
                  complete_loss_valid=False,
                  geometry_source=row["geometry_source"].split("::")[0])
    return result


def component_coverage(coverage, route_rows, crossings, inventories):
    supplied = {r["scheme"] for r in coverage}
    for scheme, meta in inventories.items():
        if meta["status"] not in {"parsed", "physical_routes_unavailable"} or scheme in supplied:
            continue
        for scenario in SCENARIOS:
            selected = [r for r in route_rows if r["scheme"] == scheme and r["scenario"] == scenario]
            for component, field, unit in (
                ("single_arc", "single_arc_count", "route_incidence"),
                ("compound_arc", "compound_arc_count", "route_incidence"),
                ("lift", "lift_count", "route_incidence"),
                ("same_layer_crossing", "same_layer_cross_event_incidence", "route_incidence"),
                ("multistage_mode_evolution", "mode_chain_denominator", "route_count_with_multiple_events"),
                ("nominal_propagation_geometry", None, "physical_routes"),
                ("proximity_transfer", None, "unavailable"),
                ("complete_board_budget", None, "physical_routes"),
            ):
                n = sum(int(r[field]) for r in selected) if field else len(selected) if unit == "physical_routes" else None
                local = {"single_arc": "B_arc_candidate_db", "compound_arc": "B_compound_candidate_db"}.get(component)
                a_count = (sum(int(r.get("lift_A_count", 0)) for r in selected)
                           if component == "lift" else len(selected) if component == "nominal_propagation_geometry" else 0)
                b_count = sum(int(r.get(component + "_B_count", 0)) for r in selected) if local else 0
                if component == "same_layer_crossing" and scenario in SCALAR_FUND:
                    a_count = 2 * sum(r["scheme"] == scheme and r["scalar_fund_grade"] == "A" for r in crossings)
                    b_count = 2 * sum(r["scheme"] == scheme and r["scalar_fund_grade"] == "B" for r in crossings)
                coverage.append(dict(scheme=scheme, scenario=scenario, component=component, denominator_kind=unit,
                                     denominator=n, qualified_A=a_count, conditional_B=b_count,
                                     utilization_qualified=a_count / n if n else None,
                                     utilization_A_or_B=(a_count + b_count) / n if n else None,
                                     scope_reason="supplemental_typed_geometry_no_L_screen", source=meta["source"]))
    return coverage


def main_tables():
    inventory, extra = collect_inventory()
    geo, profiles, events = canonical_geometry()
    library = Library()
    source = {scheme: meta["source"] for scheme, meta in inventory.items()}
    event_grades = defaultdict(set)
    for _, row in table(M + "route_component_intervals.csv"):
        if row["component"] == "same_layer_crossing":
            event_grades[row["scheme"], row["pair_event_id"]].add(row["grade"])
    uncertainty = {(r["scheme"], r["route_id"], r["scenario"]): r for _, r in table(M + "loss_uncertainty_budget.csv")}
    route_geometry = {key: profile_summary(geo, key, profile) for key, profile in profiles.items()}
    route_loss = []
    for _, row in table(M + "board_per_route_loss_v2.csv"):
        key = row["scheme"], row["route_id"]
        if key in route_geometry:
            route_loss.append(route_loss_row(row, uncertainty[(*key, row["scenario"])], route_geometry[key]))
        elif row["scheme"] != "512_E0":
            raise ValueError(f"missing real route {key}")
    crossing_coverage = lift_crossing_masks(geo, events, library, event_grades, source)
    for scheme, routes_doc in extra.items():
        ext, profiles, events, projected, overlaps = extra_geometry(scheme, routes_doc, source[scheme])
        inventory[scheme].update(same_layer_events=len(events), projected_events_A_80um=projected,
                                 coincident_flat_primitive_pairs_A=overlaps)
        certified = inventory[scheme].get("published_crossing_count")
        if certified is not None and certified != len(events):
            raise ValueError(f"{scheme}: published and reconstructed crossing counts differ")
        crossing_coverage.extend(lift_crossing_masks(ext, events, library, {}, source))
        indexes = {key: route_index(ext, key) for key in ext.routes}
        shared_cross_flags = {}
        for key, route_profile in profiles.items():
            geom_summary = profile_summary(ext, key, route_profile)
            occurrences = ledger(ext, key, library, indexes, shared_cross_flags)
            for scenario in SCENARIOS:
                row, unc, _ = route_summary(ext, key, occurrences, scenario, [])
                route_loss.append(route_loss_row(row, unc, geom_summary) | {
                    "single_arc_B_count": sum(v["component"] == "single_arc" and v.get(f"{scenario}_db") is not None
                                              for v in occurrences),
                    "compound_arc_B_count": sum(v["component"] == "compound_arc" and v.get(f"{scenario}_db") is not None
                                                for v in occurrences),
                    "lift_A_count": sum(v["component"] == "lift" and v.get(f"{scenario}_db") is not None
                                         for v in occurrences),
                    "geometry_source": source[scheme],
                })
    for meta in inventory.values():
        if meta.get("alias_of"):
            canonical = inventory[meta["alias_of"]]
            for key in ("same_layer_events", "projected_events_A_80um", "typed_routes"):
                meta[key] = canonical[key]
    return inventory, crossing_coverage, route_loss


def board_statistics(route_loss, inventory):
    groups = defaultdict(list)
    for row in route_loss:
        groups[row["scheme"], row["scenario"]].append(row)
    result = []
    for scheme, meta in inventory.items():
        if meta["status"] not in {"parsed", "physical_routes_unavailable"}:
            continue
        for scenario in SCENARIOS:
            group = groups[scheme, scenario]
            for metric, scope in MEASURES.items():
                included = [r for r in group if r[metric] is not None]
                maxrow = max(included, key=lambda r: (r[metric], -int(r["route_id"])), default=None)
                row = dict(scheme=scheme, scenario=scenario, metric=metric, scope=scope,
                           n_expected=meta["expected_routes"], n_geometry=len(group), n_numeric=len(included),
                           n_numeric_fraction=len(included) / meta["expected_routes"],
                           **stats([r[metric] for r in included]))
                for key in ("route_id", "path_length_3d_mm", "same_layer_cross_event_incidence",
                            "cross_lt_45_count", "lift_count", "lift_absolute_height_sum_um",
                            "single_arc_count", "compound_arc_count", "minimum_planar_radius_mm",
                            "A_lift_db", "A_crossing_db", "local_owner_A_count",
                            "local_owner_B_count", "local_owner_uncovered_count"):
                    row[f"max_value_route_{key}"] = maxrow[key] if maxrow else None
                result.append(row)
    return result


def sensitivity(route_loss):
    handoff = read_json(PHASE / P / "Q_HANDOFF.json")
    alphas = handoff["propagation_scenario"]["scenarios_db_cm"]
    phase_p = {(r["scheme"], r["route_id"], float(r["alpha_db_cm"])): float(r["propagation_loss_db"])
               for _, r in table(P + "propagation_per_route.csv")}
    alpha_seen = set()
    output = []
    group = defaultdict(list)
    for row in route_loss:
        if row["scenario"] not in SCALAR_FUND:
            continue
        for alpha in alphas:
            value = alpha * float(row["path_length_3d_mm"]) / 10
            key = row["scheme"], row["route_id"], alpha
            if key in phase_p:
                alpha_seen.add(key)
                if abs(value - phase_p[key]) > 1e-12:
                    raise ValueError(f"P propagation mismatch {key}")
            group[row["scheme"], row["scenario"], "alpha_only_nominal_geometry", alpha].append(value)
            group[row["scheme"], row["scenario"], "alpha_plus_scoped_A_locals", alpha].append(
                value + (row["A_local_subtotal_db"] or 0.0))
        nominal = row["nominal_plus_A_scoped_subtotal_db"]
        u = row["A_observed_numerical_linear_sum_db"]
        if u is not None and int(row["A_numeric_covered"]) == int(row["local_owner_A_count"]):
            group[row["scheme"], row["scenario"], "A_local_observed_numeric_low", 0.05].append(nominal - u)
            group[row["scheme"], row["scenario"], "A_local_observed_numeric_high", 0.05].append(nominal + u)
        for label in ("low", "high"):
            increment = row[f"hypothetical_pressure_increment_{label}_db"]
            if increment is not None:
                group[row["scheme"], row["scenario"], f"assumption_only_pressure_{label}", 0.05].append(nominal + increment)
    if alpha_seen != phase_p.keys():
        raise ValueError("not all P propagation scenarios matched Q routes")
    for (scheme, scenario, model, alpha), values in group.items():
        output.append(dict(scheme=scheme, scenario=scenario, model=model, alpha_db_cm=alpha,
                           n_routes=len(values), **stats(values)))
    return output


def crosstalk(route_loss, crossing, inventory):
    with np.load(PHASE / N / "network_validity_mask.npz", allow_pickle=False) as mask:
        if bool(mask["exact_terminal_default_valid"]) or mask["exact_terminal_valid_coordinates"].size:
            raise ValueError("N validity mask has changed; verify Q admission before using new powers")
        n_typed = dict(zip(mask["layout"].tolist(), mask["typed_route_geometry"].tolist()))
        n_l = dict(zip(mask["layout"].tolist(), mask["L_screen_inventory_available"].tolist()))
        for scheme, typed in n_typed.items():
            if typed and bool(mask[f"{scheme}__event_complete_directional_operator"].any()):
                raise ValueError(f"{scheme}: unexpected populated N operator mask")
    l_overview = {r["scheme"]: r for _, r in table(L)}
    n_by_route = set()
    for _, r in table(N + "board_multistage_crosstalk.csv"):
        if r["complete_valid"] != "False" or any(r[k] for k in ("direct_crosstalk_linear", "multistage_crosstalk_linear",
                                                                "complete_board_output_linear")):
            raise ValueError("N terminal CSV has changed; review before releasing Q")
        if r["route_id"]:
            n_by_route.add((r["scheme"], r["route_id"], r["direction"], r["scenario"]))
    if len(n_by_route) != 71680:
        raise ValueError("N physical route × direction × scenario does not reconcile")
    for _, r in table(I):
        if r["database_eligible"] == "True" or r["absolute_crosstalk_db"]:
            raise ValueError("I directional crosstalk evidence changed")
    event_counts, pairs = Counter(), defaultdict(set)
    for row in crossing:
        scheme = row["scheme"]
        event_counts[scheme] += 1
        pairs[scheme].add(tuple(sorted((int(row["route_a"]), int(row["route_b"])))))
    overall, route_mask = [], []
    for scheme, meta in inventory.items():
        if meta["status"] not in {"parsed", "physical_routes_unavailable"}:
            continue
        typed = meta["status"] == "parsed"
        n_event = event_counts[scheme] if typed else None
        unique_pair = len(pairs[scheme]) if typed else None
        n_l_known = n_l.get(scheme, False)
        l_count = int(l_overview[scheme]["geometry_event_denominator"]) if n_l_known else None
        l_b = int(l_overview[scheme]["conditional_pair_scenarios"]) if n_l_known else None
        if n_l_known and int(l_overview[scheme]["qualified_absolute_board_xt_events"]) != 0:
            raise ValueError(f"{scheme}: near transfer admission changed")
        for scope in SCENARIOS:
            for input_side in ("A", "B"):
                output_side = "B" if input_side == "A" else "A"
                for direction_from in ("+", "-"):
                    for direction_to in ("+", "-"):
                        overall.append(dict(
                            scheme=scheme, scenario=scope, endpoint_directions=f"{input_side}{direction_from}_to_{output_side}{direction_to}",
                            direct_same_layer_event_denominator=n_event, distinct_unordered_same_layer_pair_denominator=unique_pair,
                            complete_absolute_same_layer_event_count=0, D_calibrated_unresolved_for_board_event_count=0,
                            E_unqualified_absolute_same_layer_event_count=n_event,
                            absolute_directional_fraction=0.0 if n_event else None,
                            L_screen_interval_denominator_separate=l_count, L_local_B_counterfactual_separate=l_b,
                            complete_direct_route_denominator=meta["expected_routes"], complete_direct_route_count=0,
                            complete_multistage_route_denominator=meta["expected_routes"], complete_multistage_route_count=0,
                            max_qualified_absolute_direct_pair_db=None, max_qualified_absolute_victim_route_db=None,
                            max_complete_board_crosstalk_db=None,
                            state="E_missing_complete_operator_or_reference" if typed else "E_missing_physical_Z",
                            sources=N + "network_validity_mask.npz" if scheme in n_typed else "supplemental_geometry_no_N_L_operator",
                        ))
    for row in route_loss:
        if row["scenario"] != SCALAR_FUND[0]:
            continue
        for direction in ("+", "-"):
            scheme, route = row["scheme"], row["route_id"]
            if scheme in n_typed and not all((scheme, route, direction, scope) in n_by_route for scope in SCENARIOS):
                raise ValueError(f"{scheme}/{route}/{direction}: missing N terminal record")
            route_mask.append(dict(scheme=scheme, route_id=route, direction=direction,
                                   modes="all_five_reported_scenarios", same_layer_event_incidence=row["same_layer_cross_event_incidence"],
                                   distinct_same_layer_counterparts=row["same_layer_distinct_counterparts"],
                                   L_pair_incidence=row["near_interval_incidence"], direct_power=None, direct_db=None,
                                   multistage_power=None, multistage_db=None,
                                   direct_valid=False, multistage_valid=False, missing_reason=row["unsupported_reason"]))
    return overall, route_mask


def local_diagnostics():
    output = []
    for line, row in table(M + "engineering_diagnostics.csv"):
        output.append({k: row[k] for k in (
            "stage", "scheme", "route_id", "event_id", "traversal", "launch_mode", "metric", "grade",
            "local_value", "relative_difference_or_stress", "low_observed", "high_observed", "unit",
            "accounting_use", "applicability",
        )} | {"source": f"{M}engineering_diagnostics.csv:{line}"})
    for line, row in table(I):
        if row["evidence_grade"] not in {"B", "D"}:
            continue
        output.append(dict(stage="I", scheme="isolated_calibration_fixture", route_id="", event_id=row["angle_deg"],
                           traversal=f"{row['source_port']}_to_{row['output_port']}", launch_mode=row["input_mode"],
                           metric=row["mode_scope"], grade=row["evidence_grade"],
                           local_value=row["relative_scalar_coupled_power"] or row["diagnostic_projected_ratio"],
                           relative_difference_or_stress=row["relative_scalar_config_max_abs_difference"] or row["diagnostic_config_max_abs_difference"],
                           observed_error_unit="configured_ratio_or_source_defined",
                           low_observed="", high_observed="", unit="projected_or_relative_linear_fraction",
                           accounting_use="diagnostic_only_no_board_debit",
                           applicability="local_fixture; absolute directional calibration unavailable",
                           source=f"{I}:{line}"))
    return output


def add_historical_and_paired_diagnostics(output):
    frozen = read_json(PHASE / I_LEGACY)
    for scope in ("fund", "guided"):
        grades = frozen[scope]["frozen_categories"]
        if sum(grades.values()) != frozen["directed_events"] or grades["actual_event"] != 1:
            raise ValueError("I frozen G4 coverage does not reconcile")
        for category, n in grades.items():
            output.append(dict(stage="FINAL", scheme="G4", route_id="", event_id="", traversal="legacy_directed_items",
                               launch_mode="frozen_" + scope, metric=category, local_value=n,
                               unit=f"records_out_of_{frozen['directed_events']}", accounting_use="frozen_scope_counts",
                               applicability="historical port and basis; no Q absolute transfer", source=I_LEGACY))
    for line, r in rows(ROOT / LEGACY_EVENT_MAP):
        for scope in ("fund", "guided"):
            if r[f"{scope}_xt_coverage"] != "actual_event":
                continue
            output.append(dict(stage="FINAL", scheme="G4", route_id=r["source_route"],
                               paired_route_id=r["destination_route"], event_id=r["event_id"], traversal=r["branch"],
                               launch_mode="frozen_" + scope, metric="historical_real_pair_direct_local_db",
                               grade=r[f"{scope}_xt_state"], local_value=r[f"{scope}_xt_local_db"], unit="dB",
                               relative_difference_or_stress=r[f"{scope}_xt_spread_db"],
                               accounting_use="diagnostic_only_no_board_debit",
                               applicability="matched historical local arc-arc event; Q absolute calibration unavailable",
                               source=f"{LEGACY_EVENT_MAP}:{line}"))
    for line, r in table("H_crossing_loss_convergence/off_grid_validation.csv"):
        output.append(dict(stage="H", scheme=r["scheme"], route_id="", event_id=r["event_id"], traversal="forward",
                           launch_mode=r["scope"], metric="off_grid_paired_excess_il_db",
                           grade="B" if r["numeric_gate"] == "True" else "D", local_value=r["measured_excess_db"],
                           relative_difference_or_stress=r["interpolation_residual_db"], observed_numerical_db=r["uncertainty_db"],
                           unit="dB", accounting_use="diagnostic_only_no_board_debit",
                           applicability=f"simulated {r['simulated_structure']}; actual {r['actual_event_structure']}",
                           source=f"H_crossing_loss_convergence/off_grid_validation.csv:{line}"))
    for line, r in table(J + "independent_model_validation.csv"):
        output.append(dict(stage="J", scheme=r["scheme"], route_id="", event_id=r["event_id"], traversal="forward",
                           launch_mode=r["mode_scope"], metric="leave_one_event_out_curvature_residual_db",
                           grade="B", local_value=r["curvature_prediction_db"],
                           relative_difference_or_stress=r["curvature_abs_error_db"], unit="dB",
                           accounting_use="diagnostic_only_no_board_debit",
                           applicability="paired curvature correction; reported gate independent of Q",
                           source=f"{J}independent_model_validation.csv:{line}"))


def fmt(x):
    return f"{x:.6f}" if x is not None else "—"


def report(out, inv, summary, crossing, sensitivity_rows):
    rows_total = {(r["scheme"], r["metric"]): r for r in summary if r["scenario"] == SCALAR_FUND[0]}
    counts = Counter((r["scheme"], r["scalar_fund_grade"]) for r in crossing)
    means_at_alpha = {(r["scheme"], r["alpha_db_cm"]): r["mean"] for r in sensitivity_rows
                      if r["model"] == "alpha_only_nominal_geometry" and r["scenario"] == SCALAR_FUND[0]}
    select = [s for s, v in inv.items() if v["status"] in {"parsed", "physical_routes_unavailable"}]
    lines = [
        "# Phase 5 Q · 全部布线方案光学评价", "",
        "用真实三维中心线计算名义传播。A 级局部附加量仅按原有端口口径进入小计；B/D 局部候选保留独立出处。"
        "完整路端损耗、直接和多级串扰的有效掩码均关闭。", "",
        "| 布局 | 实路/预期 | 同层事件 | H A/B 局部事件 | 名义传播均值 dB | 名义+A 基模小计均值 dB | 小计 P95 / 最大 dB |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for scheme in select:
        meta = inv[scheme]
        a = rows_total[scheme, "nominal_propagation_db"]
        local = rows_total[scheme, "nominal_plus_A_scoped_subtotal_db"]
        events = meta.get("same_layer_events")
        grades = f"{counts[scheme, 'A']}/{counts[scheme, 'B']}" if events is not None else "—"
        lines.append(f"| {scheme} | {meta['typed_routes']}/{meta['expected_routes']} | {events if events is not None else '—'} | {grades} | "
                     f"{fmt(a['mean'])} | {fmt(local['mean'])} | {fmt(local['p95'])} / {fmt(local['max'])} |")
    delta_alpha = {s: (means_at_alpha[s, 0.03], means_at_alpha[s, 0.07]) for s in ("G4", "variable_radius", "G5", "G6", "G7")}
    lines += [
        "", "## 分项和适用边界", "",
        "- 同层事件按两个路线之间的实际交点去重。两个路线入射条目的分母是事件数的两倍。方向分析细分为两种入射侧、"
        "两种输入传播方向及两种接收传播方向。这里 A/B 标识两条路线，方向 ± 表示链长增加或减小。"
        "投影交叉的 A 几何分母限轴向 80 μm 的平面原语筛查；L 的 105 μm 有限管事件属于另一口径，并可能与 A 同层事件归并。",
        "- 每路的小计使用 $0.005 L_{3D}$ dB，外加通过局部几何与端口匹配的 A 级标量增量。"
        "组合弧与完整升降各计一次。G4/417 的 K 联合窗口 341/342 保留候选证据，未计入通过项或成员项。"
        "基模输出和同偏振三导模输出并列。更高模式和未标定六矢量模式的可用传播项只表示几何长度乘名义系数。",
        "- 统计中的数量、百分位、极差和最大小计路线均对该列有效数值计算。B 分项稀疏，空白表示缺项；"
        "某路没有获准的 A 局部项时，小计只包含名义传播。名义几何覆盖和 A 局部覆盖采用各自明确的分母。",
        "- 512_E0 保留发布的历史二维几何汇总，物理 Z 与可校验三维路线表缺失。E4-B、512_best 以及匹配的种子导出按实路线内容归并。"
        "E1 单层分片和只有历史路由汇总的可变半径运行单列索引。全路种子作为中间导出单列，近邻分母和端口矩阵仍缺。"
        "补充路由重建使用 A 的解析几何规则，保留原始导出哈希。",
        "", "## 串扰", "",
        "- 各布局有向绝对交叉系数、单对直接、累计直接、至少两次跨路转移及最坏受扰通道均缺可用数值。"
        "覆盖表逐方向和模式列出失配绝对系数的已枚举事件，保留 L 局部 B 估计及 L 分母缺失状态。"
        "没有板上可标定的 D 事件；I 的 28 个 D 级相对观测和 4 个 B 级标量相对观测只属于它们各自的仿真配置。",
        "- FINAL 的 G4 旧口径按 2,566 条有向记录计数，基模的分辨线、缺失、工程代理、实事件计数分别为 762、1,144、659、1；"
        "导模分别为 0、2,306、259、1。旧库唯一实几何局部候选为事件 581，路径 723→743，基模 −16.302281 dB、"
        "导模 −15.235055 dB，均为 B 级。对应候选误差及来源保留在局部诊断表。",
        "- G 的绝对六模功率校准、J 的真实曲率与端口对照、K 的联合绝对算子、L 的弱耦合板上闭合和 O 的跨求解器相位参照仍限制装配。"
        "N 有效性掩码是默认 False 的稀疏掩码，完整终端有效坐标为空。每路双向掩码可直接用于保留全部通道的分布域。",
        "", "## 条件工程比较", "",
        f"- 0.03–0.07 dB/cm 的假设区间下，G4 名义传播均值为 {fmt(delta_alpha['G4'][0])}–{fmt(delta_alpha['G4'][1])} dB，"
        f"可变半径为 {fmt(delta_alpha['variable_radius'][0])}–{fmt(delta_alpha['variable_radius'][1])} dB。"
        "两者的可核验差异主要从真实长度和交叉计数观察；现有局部分项无法确定整路损耗排序。",
        "- G5–G7 含更多同层事件，角度与曲率同时变化。交叉转角与曲率的交互在 J 真实窗口的对照中可见；"
        "H 仅支持同层直线–直线并具有独立端口窗口的标量节点。增角抵消新增交叉的净效果缺少逐事件验证。45° 是方案的几何设计目标之一。",
        "- 组合弧允许在几何约束内调整弯曲分布，其光学代价目前只在 C 的匹配局部候选中有数值。"
        "E4-A/E4-B 对照的长度、交叉数、圆弧个数和不同确认状态均可在原路线表和几何统计中核对。",
        "- E1、E2、E3 的升降数和交叉数分别变化，F 给出已匹配高度的局部代价。"
        "L 的间距筛查只能支持所列局部耦合情景，空间利用率与绝对弱串扰的板级折中仍缺校准。",
        "- 同一布局的均值与尾部来自不同统计量。最大可算小计路线可通过分项表关联通道组成，再按已知局部数值与缺项评审。",
        "- P 的传播系数扫描和 M 的假设压力是两类工程情景。M 按未验证窗口并集的组数与长度计压力量，"
        "区间不确定度仅记录当前 A 局部求解观察到的变化。",
        "", "## 文件", "",
        "- [布局与来源](Q_scheme_inventory.csv) · [板级统计](Q_board_summary.csv) · [逐路分项](Q_route_loss.csv)",
        "- [分项覆盖](Q_loss_component_coverage.csv) · [逐交叉掩码](Q_crossing_coverage.csv) · [假设敏感度](Q_sensitivity.csv)",
        "- [方向与模式覆盖](Q_crosstalk_coverage.csv) · [逐通道双向掩码](Q_crosstalk_route_mask.csv)"
        " · [局部候选](Q_engineering_diagnostics.csv) · [验证和来源哈希](Q_board_verification.json)", "",
    ]
    write_text(out, "Q_BOARD_COMPARISON_REPORT.md", "\n".join(lines))


def run(out, portable_manifest=None):
    input_hashes, portable_hashes = provenance_hashes(portable_manifest)
    out.mkdir(parents=True, exist_ok=True)
    inventory, crossing, route_loss = main_tables()
    coverage = component_coverage([r for _, r in table(M + "loss_component_coverage.csv")],
                                  route_loss, crossing, inventory)
    summary = board_statistics(route_loss, inventory)
    sensitivity_rows = sensitivity(route_loss)
    xt_coverage, xt_routes = crosstalk(route_loss, crossing, inventory)
    diagnostics = local_diagnostics()
    add_historical_and_paired_diagnostics(diagnostics)
    data = [list(inventory.values()), summary, route_loss, coverage, crossing,
            xt_coverage, sensitivity_rows, xt_routes, diagnostics]
    for name, records in zip(OUTPUTS, data):
        write_csv(out, name, records)
    report(out, inventory, summary, crossing, sensitivity_rows)
    output = dict(
        schema="phase5_Q_board_evidence/1.0",
        physical_geometry_schemes=sum(r["status"] == "parsed" for r in inventory.values()),
        physical_routes=len(route_loss) // len(SCENARIOS), same_layer_crossing_events=len(crossing),
        scalar_H_A_event_count=sum(r["scalar_fund_grade"] == "A" for r in crossing),
        scalar_H_B_event_count=sum(r["scalar_fund_grade"] == "B" for r in crossing),
        complete_budget_numeric_routes=0, absolute_directional_event_operators=0, complete_board_xt_numeric_routes=0,
        canonical_P_routes_recalculated=7168, N_direction_mode_route_rows_checked=71680,
        added_native_runs=0,
        inputs=input_hashes, portable_input_receipts=portable_hashes,
        outputs={name: sha(out / name) for name in OUTPUTS[:-1]},
    )
    write_text(out, "Q_board_verification.json", json.dumps(output, indent=2) + "\n")
    print(json.dumps({k: v for k, v in output.items() if k not in {"inputs", "outputs"}}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=PHASE / "board_results")
    parser.add_argument("--list-inputs", action="store_true")
    parser.add_argument("--portable-provenance", type=Path, nargs="?",
                        const=PHASE / "archive/PUBLISH_ALLOWLIST.csv",
                        help="Validate provenance-only replacements using the publication allowlist")
    args = parser.parse_args()
    if args.list_inputs:
        print(json.dumps(paths_for_inputs()))
    else:
        run(args.output.resolve(), args.portable_provenance)
