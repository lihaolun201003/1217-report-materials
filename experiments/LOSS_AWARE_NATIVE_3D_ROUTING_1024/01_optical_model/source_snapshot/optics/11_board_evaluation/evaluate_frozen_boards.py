"""Replay the five frozen boards and score the crossing-model substitution."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
DB = HERE.parent / "10_optical_database" / "RSoft_7um_1310nm_OpticalDB_v2.0"
sys.path.insert(0, str(DB))
import optical_model as optical_db
from optical_model import (DIRECTIONS, SCOPES, crossing_crosstalk, crossing_loss, csv_rows,
                           legacy, number, source_path)


ROOT = HERE.parents[2]
FROZEN = ROOT / "experiments/RSoft_FINAL/board_results"
SCHEMES = {"G4": 1283, "variable_radius": 1266, "G5": 4136, "G6": 4578, "G7": 4353}
METRICS = ("mean", "median", "p95", "p99", "max")
EPS = 4e-10


def _stats(values):
    return legacy()._stats(value for value in values if value is not None)


def _close(actual, expected, detail):
    if not math.isclose(actual, expected, rel_tol=0.0, abs_tol=EPS):
        raise ValueError(f"Archived quantity mismatch: {detail}, {actual} versus {expected}")


def _digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _csv_bytes(rows, compressed=False):
    stream = io.StringIO(newline="")
    columns = list(dict.fromkeys(key for row in rows for key in row))
    writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    data = stream.getvalue().encode("utf-8")
    return gzip.compress(data, mtime=0) if compressed else data


def _validate_geometry(scheme, routes, events, archived):
    if set(routes) != set(archived) or set(routes) != {str(i) for i in range(1, 1025)}:
        raise ValueError(f"{scheme}: nonmatching route population")
    if len(events) != SCHEMES[scheme] or len({event["event_id"] for event in events}) != len(events):
        raise ValueError(f"{scheme}: incorrect event count or duplicate event IDs")
    for event in events:
        if event["route_a"] == event["route_b"] or not 0 < float(event["angle_deg"]) <= 90:
            raise ValueError(f"{scheme}: invalid crossing {event['event_id']}")
        for side in "ab":
            route = routes[event[f"route_{side}"]]
            if not 0 <= float(event[f"s_{side}_mm"]) <= route["length_mm"]:
                raise ValueError(f"{scheme}: crossing site outside route {event['event_id']}")


def _width(result):
    observed = result.get("numerical_sensitivity_db")
    validation = result.get("validation_error_db")
    if observed is None or validation is None:
        return None
    return abs(observed) + abs(validation)


def _score_events(scheme, routes, events):
    api = legacy()
    directed = list(api._routed_events(events, scheme == "G4"))
    mapped = defaultdict(list)
    coverage = Counter()
    rows = []
    # A side keeps the archived route orientation. P3/P4 describes its paired local port convention.
    for event in directed:
        angle = float(event["angle_deg"])
        direction = event["branch"]
        for scope in SCOPES:
            old = api.crossing_loss(angle, scope, event)
            legacy_xt = api._event_power(event, scope, routes)
            strict = crossing_loss(angle, scope, event) if event["structure"] != "line_line" else None
            solver = "BeamPROP" if angle < 40 or scope == "guided" else "FullWAVE"
            proxy = crossing_loss(angle, scope, {"structure": "line_line", "solver": solver})
            fw_guided = crossing_loss(angle, "guided_6mode_fullwave", "line_line") if scope == "guided" else None
            exact = strict and strict["value"] is not None
            substitution = strict if exact else proxy
            width = _width(substitution) if not exact else substitution["numerical_sensitivity_db"]
            xt = crossing_crosstalk(angle, direction, scope)
            local = xt.get("observations", [])
            counts = {
                "events": 1, "v1_numeric_local_or_proxy": int(legacy_xt["value"] is not None),
                "v1_resolution_only": int(legacy_xt["validity"] == "resolution_only"),
                "v2_degree_lookup_with_candidate": int(any(row["candidate_db"] is not None for row in local)),
                "v2_degree_lookup_with_resolution": int(any(row["resolution_db"] is not None for row in local)),
                "v2_calibrated_absolute": 0,
            }
            for name, value in counts.items():
                coverage[scope, direction, name] += value
            old_width = old.get("source_sensitivity_db")
            if old_width is None:
                old_width = .005 + old.get("curvature_sensitivity_db", 0)
            record = {
                "scheme": scheme, "scope": scope, "event_id": event["event_id"],
                "source_route": event["source_route"], "destination_route": event["destination_route"],
                "angle_deg": angle, "branch": direction, "structure": event["structure"],
                "v1_il_db": old["value"], "v1_il_width_db": old_width,
                "v1_il_model": old["record_type"], "v2_matched_native_candidate_db": strict["value"] if exact else None,
                "v2_substitute_db": substitution["value"], "v2_substitute_width_db": width,
                "v2_numerical_sensitivity_db": substitution["numerical_sensitivity_db"],
                "v2_validation_error_db": substitution.get("validation_error_db"),
                "v2_substitute_status": ("native_geometry_candidate" if exact else "straight_angle_surrogate")
                if substitution["value"] is not None else "uncovered",
                "v2_substitute_model": substitution["model_type"],
                "v2_segment_id": substitution.get("segment_id"),
                "v2_fullwave_six_mode_crossing_only_db": fw_guided["value"] if fw_guided else None,
                "v2_fullwave_six_mode_segment_id": fw_guided.get("segment_id") if fw_guided else None,
                "v2_source": " | ".join(substitution["source"]),
                "v1_xt_local_db": legacy_xt.get("local_xt_db"),
                "v1_xt_received_power_fraction": legacy_xt["value"],
                "v1_xt_status": legacy_xt["validity"],
                "v2_xt_absolute_db": None, "v2_local_angle_observation_count": len(local),
            }
            mapped[scope, event["source_route"]].append(record)
            rows.append(record)
    return mapped, coverage, rows


def _route_record(scheme, rid, geometry, archived, others, scopes):
    api = legacy()
    length = geometry["length_mm"]
    baseline, lifts, _ = api._route_terms(dict(geometry, crossings=[]), scopes)
    propagation, planar, elevation = (baseline[name]["value"] for name in ("propagation", "planar_bend", "s_bend"))
    for name, actual, key in (
        ("length", length, "length_mm"), ("propagation", propagation, "propagation_db"),
        ("planar", planar, "planar_envelope_db"), ("lift", elevation, f"{scopes}_s_bend_db"),
    ):
        _close(actual, float(archived[key]), (scheme, rid, scopes, name))
    v1_crossing = math.fsum(r["v1_il_db"] for r in others if r["v1_il_db"] is not None)
    v1_missing = sum(r["v1_il_db"] is None for r in others)
    _close(v1_crossing, float(archived[f"{scopes}_crossing_covered_db"]), (scheme, rid, scopes, "crossings"))
    if v1_missing != int(archived[f"{scopes}_missing_il_events"]):
        raise ValueError(f"{scheme}/{rid}/{scopes}: crossing coverage mismatch")
    base = propagation + planar + elevation
    old_replay = base + v1_crossing if not v1_missing else None
    # Archived engineering totals were partial budgets if components were missing.
    _close(base + v1_crossing, float(archived[f"{scopes}_total_engineering_db"]),
           (scheme, rid, scopes, "total"))
    matched = [r for r in others if r["v1_il_db"] is not None and r["v2_substitute_db"] is not None]
    unknown = len(others) - len(matched)
    old_matched = math.fsum(r["v1_il_db"] for r in matched)
    new_matched = math.fsum(r["v2_substitute_db"] for r in matched)
    v2_hybrid_crossing = v1_crossing + new_matched - old_matched if not v1_missing else None
    fw_guided_values = [r["v2_fullwave_six_mode_crossing_only_db"] for r in others
                        if r["v2_fullwave_six_mode_crossing_only_db"] is not None]
    v2_angle_crossing = new_matched if not unknown else None
    v2_hybrid = base + v2_hybrid_crossing if v2_hybrid_crossing is not None else None
    old_lo = number(archived[f"{scopes}_loss_stress_lo_db"])
    old_hi = number(archived[f"{scopes}_loss_stress_hi_db"])
    lift_width = math.fsum(r["numerical_uncertainty"] for r in lifts)
    reconstructed_old_width = lift_width + math.fsum(r["v1_il_width_db"] for r in others)
    if old_replay is not None:
        _close(old_replay-planar-reconstructed_old_width, old_lo, (scheme, rid, scopes, "v1 stress low"))
        _close(old_replay+reconstructed_old_width, old_hi, (scheme, rid, scopes, "v1 stress high"))
    widths = [r["v2_substitute_width_db"] for r in matched]
    retained = math.fsum(r["v1_il_width_db"] for r in others if r["v2_substitute_db"] is None)
    hybrid_width = lift_width + retained + math.fsum(widths) if None not in widths else None
    pressures = v2_hybrid is not None and hybrid_width is not None
    return {
        "scheme": scheme, "scope": scopes, "route_id": rid, "length_mm": length,
        "crossing_event_count": len(others), "v2_replaced_events": len(matched),
        "v2_angle_uncovered_events": unknown,
        "v2_geometry_native_candidate_events": sum(r["v2_matched_native_candidate_db"] is not None for r in others),
        "complete_lift_count": len(lifts), "unqualified_transition_count": int(archived["unqualified_transition_count"]),
        "propagation_db": propagation, "complete_lift_db": elevation,
        "planar_radiation_envelope_db": planar, "v1_crossing_db": v1_crossing if not v1_missing else None,
        "v1_total_engineering_db": old_replay, "v1_stress_lo_db": old_lo, "v1_stress_hi_db": old_hi,
        "v2_matched_subset_v1_crossing_db": old_matched if matched or not others else None,
        "v2_matched_subset_v2_crossing_db": new_matched if matched or not others else None,
        "v2_hybrid_crossing_db": v2_hybrid_crossing, "v2_hybrid_budget_db": v2_hybrid,
        "v2_angle_scenario_crossing_db": v2_angle_crossing,
        "v2_fullwave_six_mode_crossing_only_covered_count": len(fw_guided_values) if scopes == "guided" else None,
        "v2_fullwave_six_mode_crossing_only_subtotal_db": math.fsum(fw_guided_values) if fw_guided_values else None,
        "v2_angle_scenario_budget_db": base + v2_angle_crossing if v2_angle_crossing is not None else None,
        "v2_hybrid_stress_lo_db": v2_hybrid-planar-hybrid_width if pressures else None,
        "v2_hybrid_stress_hi_db": v2_hybrid+hybrid_width if pressures else None,
        "v2_absolute_board_loss_db": None,
        "v1_xt_inbound_partial_scenario_db": number(archived[f"{scopes}_xt_inbound_equal_inputs_covered_db"]),
        "v2_absolute_xt_db": None,
    }


def _summary(scheme, scope, rows, frozen):
    variants = (
        ("v1_replay", "v1_total_engineering_db", "v1_crossing_db", "v1_stress"),
        ("v2_candidate_hybrid", "v2_hybrid_budget_db", "v2_hybrid_crossing_db", "v2_hybrid_stress"),
        ("v2_straight_angle_scenario", "v2_angle_scenario_budget_db", "v2_angle_scenario_crossing_db", None),
        ("v2_actual_board", "v2_absolute_board_loss_db", None, None),
    )
    results = []
    replacements = sum(row["v2_replaced_events"] for row in rows)
    for version, total_key, crossing_key, stress_prefix in variants:
        valid = [row for row in rows if row[total_key] is not None]
        if version.startswith("v2_") and not replacements:
            valid = []
        stats = _stats(row[total_key] for row in valid)
        full_coverage = len(valid) == len(rows)
        # All contribution means use the same routes as the reported aggregate.
        result = {
            "scheme": scheme, "scope": scope, "variant": version,
            "route_count": len(rows), "route_count_with_budget": len(valid),
            "directed_events": sum(row["crossing_event_count"] for row in rows),
            "directed_events_replaced": replacements
            if version.startswith("v2_") and version != "v2_actual_board" else None,
            "directed_events_exact_native_candidates": sum(row["v2_geometry_native_candidate_events"] for row in rows),
            **{f"{name}_db": stats.get(name) if full_coverage else None for name in METRICS},
            **{f"covered_{name}_db": stats.get(name) for name in METRICS},
        }
        for key in ("propagation_db", "complete_lift_db", "planar_radiation_envelope_db", crossing_key):
            if key:
                result[f"contribution_{'crossing' if key == crossing_key else key.removesuffix('_db')}_mean_db"] = (
                    _stats(row[key] for row in valid).get("mean")
                )
        if stress_prefix:
            paired = [r for r in valid if r[f"{stress_prefix}_lo_db"] is not None
                      and r[f"{stress_prefix}_hi_db"] is not None]
            if any(not r[f"{stress_prefix}_lo_db"] - EPS <= r[total_key] <= r[f"{stress_prefix}_hi_db"] + EPS
                   for r in paired):
                raise ValueError(f"{scheme}/{scope}/{version}: invalid stress bracket")
            result["stress_route_count"] = len(paired)
            for side in ("lo", "hi"):
                stress_stats = _stats(row[f"{stress_prefix}_{side}_db"] for row in paired)
                result.update({f"stress_{side}_{metric}_db": stress_stats.get(metric) for metric in METRICS})
        if version == "v1_replay":
            for metric in METRICS:
                _close(result[f"{metric}_db"], float(frozen[f"{scope}_loss_{metric}"]),
                       (scheme, scope, metric))
        results.append(result)
    return results


def _scenarios(scheme, scope, rows):
    replacements = sum(row["v2_replaced_events"] for row in rows)
    for budget_key in ("v1_total_engineering_db", "v2_hybrid_budget_db", "v2_angle_scenario_budget_db"):
        for alpha in (0.03, 0.05, 0.07, 0.13):
            stats = _stats(row[budget_key] + (alpha-.05)*row["length_mm"]/10
                           for row in rows if row[budget_key] is not None
                           and (budget_key.startswith("v1_") or replacements))
            yield {"scheme": scheme, "scope": scope, "variant": budget_key,
                   "alpha_db_per_cm": alpha, "route_count_with_budget": stats["n"],
                   **{f"{name}_db": stats.get(name) if stats["n"] == len(rows) else None for name in METRICS},
                   **{f"covered_{name}_db": stats.get(name) for name in METRICS}}


def evaluate(*, check=False):
    repo_db = ROOT / "experiments/RSoft_FINAL/optical_database"
    original = json.loads((repo_db / "database_manifest.json").read_text(encoding="utf-8"))
    for name, expected in original["files"].items():
        if _digest(repo_db / name) != expected:
            raise ValueError(f"Frozen v1.0 database digest mismatch: {name}")
    comparison_path = FROZEN / "scheme_comparison.csv"
    comparison = {r["geometry"]: r for r in csv_rows(comparison_path)}
    inputs = {source_path(comparison_path): _digest(comparison_path)}
    board_rows, route_rows, angle_rows, event_rows, xt_rows, scenarios = [], [], [], [], [], []
    geometry_audit = []
    guided_crossing_only = []
    for scheme in SCHEMES:
        geometry_path = FROZEN / "04_geometry_mapping" / f"{scheme}_geometry.json"
        event_path = FROZEN / "04_geometry_mapping" / f"{scheme}_events.csv"
        route_path = FROZEN / "06_scheme_comparison" / f"{scheme}_routes.csv"
        for path in (geometry_path, event_path, route_path):
            inputs[source_path(path)] = _digest(path)
        geometry = json.loads(geometry_path.read_text(encoding="utf-8-sig"))
        routes = geometry["routes"]
        events = csv_rows(event_path)
        archived = {r["route_id"]: r for r in csv_rows(route_path)}
        _validate_geometry(scheme, routes, events, archived)
        at_90 = [row for row in events if math.isclose(float(row["angle_deg"]), 90, rel_tol=0, abs_tol=1e-9)]
        geometry_audit.append({
            "scheme": scheme, "routes": len(routes), "events": len(events),
            "total_route_length_mm": math.fsum(r["length_mm"] for r in routes.values()),
            "total_planar_arc_length_mm": math.fsum(n for r in routes.values() for n in r["planar"].values()),
            "total_complete_lifts": sum(len(r["elevation"]) for r in routes.values()),
            "min_angle_deg": min(float(r["angle_deg"]) for r in events),
            "events_55_to_65_deg": sum(55 <= float(r["angle_deg"]) <= 65 for r in events),
            "events_90_deg": len(at_90),
            "line_line_events_90_deg": sum(r["structure"] == "line_line" for r in at_90),
        })
        mapped, coverage, detailed = _score_events(scheme, routes, events)
        event_rows.extend(detailed)
        for r in events:
            angle_rows.append({k: v for k, v in dict(r, scheme=scheme).items()
                               if k in {"scheme", "event_id", "route_a", "route_b", "angle_deg", "structure", "branch"}})
        for scope in SCOPES:
            scores = [_route_record(scheme, rid, route, archived[rid], mapped[scope, rid], scope)
                      for rid, route in routes.items()]
            route_rows.extend(scores)
            if scope == "guided":
                six = _stats(r["v2_fullwave_six_mode_crossing_only_subtotal_db"] for r in scores)
                guided_crossing_only.append({
                    "scheme": scheme,
                    "scope": "guided_6mode_fullwave",
                    "event_coverage_count": sum(r["v2_fullwave_six_mode_crossing_only_covered_count"] for r in scores),
                    "directed_events": 2*len(events), "routes_with_a_local_subtotal": six["n"],
                    **{f"covered_crossing_{metric}_db": six.get(metric) for metric in METRICS},
                })
            counted = sum(coverage[scope, port, "v1_numeric_local_or_proxy"] for port in DIRECTIONS)
            if counted != int(comparison[scheme][f"{scope}_xt_covered_events"]):
                raise ValueError(f"{scheme}/{scope}: v1 directional coverage does not match the frozen table")
            board_rows.extend(_summary(scheme, scope, scores, comparison[scheme]))
            scenarios.extend(_scenarios(scheme, scope, scores))
            v1_xt = _stats(row["v1_xt_inbound_partial_scenario_db"] for row in scores)
            for direction in DIRECTIONS:
                counts = {name: count for (scope_key, direction_key, name), count in coverage.items()
                          if scope_key == scope and direction_key == direction}
                n = counts.get("events", 0)
                xt_rows.append({"scheme": scheme, "scope": scope, "local_port": direction,
                                **counts, "v1_numeric_coverage": counts.get("v1_numeric_local_or_proxy", 0)/n if n else None,
                                "v2_calibrated_absolute_coverage": 0.0 if n else None,
                                "v1_any_port_victim_route_count": v1_xt["n"],
                                "v1_any_port_worst_inbound_partial_scenario_db": v1_xt.get("max"),
                                "v2_complete_inbound_xt_db": None})
    for filename in ("engineering_model.json", "xt_lookup.csv", "model_api.py", "model_metrics.csv"):
        path = optical_db.MODEL_FILE.parent / filename
        if path.is_file():
            inputs[optical_db.source_path(optical_db.P6_DIR / filename)] = _digest(path)
    outputs = {
        "board_comparison.csv": _csv_bytes(board_rows),
        "route_budgets.csv.gz": _csv_bytes(route_rows, True),
        "event_model_overlay.csv.gz": _csv_bytes(event_rows, True),
        "frozen_crossing_angles.csv": _csv_bytes(angle_rows),
        "frozen_geometry_audit.csv": _csv_bytes(geometry_audit),
        "directional_xt_coverage.csv": _csv_bytes(xt_rows),
        "guided_six_mode_crossing_only.csv": _csv_bytes(guided_crossing_only),
        "propagation_scenarios.csv": _csv_bytes(scenarios),
    }
    run = {"schemes": SCHEMES, "route_count": 5120, "route_scope_rows": len(route_rows),
           "direction_event_scope_rows": len(event_rows), "crossing_model_status": "candidate",
           "verified_frozen_v1_files": original["files"], "input_sha256": inputs,
           "output_sha256": {name: hashlib.sha256(data).hexdigest() for name, data in outputs.items()}}
    outputs["MANIFEST.json"] = (json.dumps(run, indent=2) + "\n").encode("utf-8")
    for name, data in outputs.items():
        file = HERE / name
        if check:
            if file.read_bytes() != data:
                raise ValueError(f"Generated file differs: {file}")
        else:
            file.write_bytes(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="verify generated bytes")
    parser.add_argument("--p6-dir", type=Path, help="use completed P6 outputs from another worktree")
    args = parser.parse_args()
    if args.p6_dir:
        given = args.p6_dir.resolve()
        optical_db.MODEL_FILE = given / "engineering_model.json"
        optical_db.MODEL_API = given / "model_api.py"
        optical_db.XT_TABLE = given / "xt_lookup.csv"
    evaluate(check=args.check)
