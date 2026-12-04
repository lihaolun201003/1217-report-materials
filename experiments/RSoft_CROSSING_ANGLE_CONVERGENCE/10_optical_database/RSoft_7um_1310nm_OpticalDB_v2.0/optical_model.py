"""Candidate optical budgets for 7 µm square guides at 1310 nm."""

import csv
import importlib.util
import json
import math
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parents[1]
EXPERIMENTS = EXPERIMENT.parent
LEGACY_PATH = EXPERIMENTS / "RSoft_FINAL" / "api" / "optical_model.py"
P2_BASELINE = EXPERIMENT / "02_beamprop_angle_sweep" / "beamprop_baseline_native.csv"
P1_OBSERVATIONS = EXPERIMENT / "03_fullwave_angle_sweep" / "p1_same_grid_center_observables.csv"
VERSION = "RSoft_7um_1310nm_OpticalDB_v2.0"
SCOPES = ("fund", "guided")
DIRECTIONS = ("P3", "P4")
ANGLE_RANGE = (5.0, 90.0)
GEOMETRIES = ("line_line", "line_arc", "arc_line", "arc_arc")
P6_DIR = EXPERIMENT / "09_curve_fitting"
MODEL_FILE = P6_DIR / "engineering_model.json"
MODEL_API = P6_DIR / "model_api.py"
XT_TABLE = P6_DIR / "xt_lookup.csv"
GUIDED_SCOPES = {"BeamPROP": "guided_3mode_bpm", "FullWAVE": "guided_6mode_fullwave"}


@lru_cache(maxsize=None)
def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def legacy():
    return load_module("rsoft_frozen_optical_model_v1", LEGACY_PATH)


def source_path(path):
    return path.relative_to(EXPERIMENTS.parent).as_posix()


def number(value):
    if value is None or value == "":
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("optical values and coordinates must be finite")
    return result


def _angle(value):
    result = number(value)
    if result is None or not 0 <= result <= 90:
        raise ValueError("angle_deg must be the acute crossing angle in [0, 90]")
    return result


def _scope(value):
    scopes = {"fundamental": "fund", "all_guided": "guided", "fund": "fund", "guided": "guided"}
    scopes.update({scope: scope for scope in GUIDED_SCOPES.values()})
    if value not in scopes:
        raise ValueError("unknown mode_scope")
    return scopes[value]


def _result(value, status, model_type, source, *, valid_range=None, sensitivity=None, **extra):
    return {
        "value": value, "unit": "dB", "source": source, "model_type": model_type,
        "valid_range_deg": valid_range, "numerical_sensitivity_db": sensitivity,
        "status": status, "database_version": VERSION, **extra,
    }


def _unknown(reason, *, paths=(), valid_range=None, **details):
    return _result(None, "unknown", "unavailable", list(paths), valid_range=valid_range,
                   reason=reason, **details)


def _inherited(result, *, quantity):
    return _result(result["value"], result["validity"], result["record_type"], result["source"],
                   sensitivity=result["numerical_uncertainty"], quantity=quantity,
                   qualification=result["confidence"], inherited_database="v1.0")


@lru_cache(maxsize=1)
def _model_segments():
    if not MODEL_FILE.is_file():
        return []
    return json.loads(MODEL_FILE.read_text(encoding="utf-8"))["segments"]


def _p6_prediction(angle, scope, solver):
    mode = "fundamental" if scope == "fund" else scope
    if scope == "guided":
        mode = GUIDED_SCOPES.get(solver)
    available = [
        seg for seg in _model_segments()
        if seg["mode_scope"] == mode and seg["geometry_type"] == "straight_crossing"
        and seg["primary_in_solver"] and (solver is None or seg["solver"] == solver)
        and seg["angle_min_deg"] <= angle <= seg["angle_max_deg"]
    ]
    if len(available) != 1:
        return None
    seg = available[0]
    api = load_module("rsoft_crossing_routing_model", MODEL_API)
    value = api.evaluate_model(seg["model_type"], seg["parameters"], angle)
    sources = seg.get("source") or []
    validation_errors = [seg["cv_summary"].get(name, {}).get("max_abs_db")
                         for name in ("leave_angle_out", "leave_contiguous_block_out",
                                      "targeted_neighbor_holdout")]
    return {
        "value": value, "model_type": seg["model_type"],
        "valid_range_deg": [seg["angle_min_deg"], seg["angle_max_deg"]],
        "numerical_sensitivity_db": seg.get("numerical_sensitivity_db"),
        "validation_error_db": max((v for v in validation_errors if v is not None), default=None),
        "solver": seg["solver"], "segment_id": seg["segment_id"],
        "source": [source_path(P6_DIR / "engineering_model.json"), *([sources] if isinstance(sources, str) else sources)],
    }


def crossing_loss(angle_deg, mode_scope, geometry_type):
    """Matched-reference local insertion loss for a stated geometry and modal observable."""
    angle, scope = _angle(angle_deg), _scope(mode_scope)
    geometry = {"structure": geometry_type} if isinstance(geometry_type, str) else geometry_type
    structure = geometry.get("structure")
    if angle == 0:
        return _unknown("zero_angle_does_not_define_an_independent_crossing")
    if structure not in GEOMETRIES:
        return _unknown("geometry_not_covered")
    if structure != "line_line":
        candidate = legacy().crossing_loss(angle, scope if scope == "fund" else "guided", geometry)
        if scope == "guided_6mode_fullwave":
            return _unknown("historical_curvature_candidate_has_a_different_modal_scope")
        if candidate.get("source_status") == "local_matched_curve_candidate":
            return _result(candidate["value"], "native_geometry_candidate", "paired_native",
                           candidate["source"], valid_range=[angle, angle],
                           sensitivity=candidate["numerical_uncertainty"],
                           geometry_type=structure, mode_scope=scope)
        return _unknown("curved_geometry_requires_matched_native_pair", geometry_type=structure)
    if geometry.get("same_z") is False or geometry.get("true_normal_core") is False:
        return _unknown("straight_crossing_configuration_outside_database", geometry_type=structure)
    if geometry.get("isolated") is False:
        return _unknown("crossing_isolation_not_met", geometry_type=structure)
    if angle < ANGLE_RANGE[0]:
        return _unknown("small_angle_native_study_outside_engineering_model",
                        paths=[source_path(P2_BASELINE)], valid_range=list(ANGLE_RANGE))
    solver = geometry.get("solver")
    if scope == "guided" and solver is None:
        return _unknown("select_guided_3mode_bpm_or_guided_6mode_fullwave")
    prediction = _p6_prediction(angle, scope, solver)
    if prediction is not None and prediction.get("value") is not None:
        return _result(prediction["value"], "engineering_candidate", prediction["model_type"],
                       prediction.get("source", [source_path(P6_DIR / "engineering_model.json")]),
                       valid_range=prediction.get("valid_range_deg", list(ANGLE_RANGE)),
                       sensitivity=prediction.get("numerical_sensitivity_db"),
                       validation_error_db=prediction.get("validation_error_db"),
                       solver=prediction["solver"], segment_id=prediction["segment_id"],
                       mode_scope=scope, geometry_type=structure)
    return _unknown("no_qualified_prediction_at_this_angle", paths=[source_path(P6_DIR / "engineering_model.json")],
                    valid_range=list(ANGLE_RANGE))


@lru_cache(maxsize=None)
def csv_rows(path):
    if not path.is_file():
        return ()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return tuple(csv.DictReader(stream))


@lru_cache(maxsize=None)
def _xt_tables():
    index = {}
    if XT_TABLE.is_file():
        for row in csv_rows(XT_TABLE):
            mode = "fund" if row["mode_scope"] == "fundamental" else row["mode_scope"]
            key = round(float(row["angle_deg"]), 8), row["direction"], mode
            index.setdefault(key, []).append({
                "source": row["source"], "native_case": row.get("case_id"),
                "grid_um": number(row.get("grid_um")), "status": row["status"],
                "candidate_db": number(row["candidate_db"]),
                "resolution_db": number(row["conditional_threshold_db"]),
                "observable": row["mode_scope"], "solver": row["solver"],
            })
        return index
    for row in csv_rows(P2_BASELINE):
        if row["state"] != "paired_native":
            continue
        for scope in SCOPES:
            status = row[f"{scope}_p3_status"]
            floor = number(row[f"{scope}_p3_floor_power"])
            key = round(float(row["angle_deg"]), 8), "P3", "fund" if scope == "fund" else "guided_3mode_bpm"
            index.setdefault(key, []).append({
                "source": source_path(P2_BASELINE), "native_pair": row["pair_evidence"],
                "native_reference": row["control_evidence"], "status": status,
                "grid_um": number(row["grid_um"]),
                "candidate_db": number(row[f"{scope}_p3_candidate_db"]),
                "resolution_db": 10*math.log10(floor) if floor and floor > 0 else None,
                "observable": "BeamPROP local forward scalar projection relative to input",
            })
    for row in csv_rows(P1_OBSERVATIONS):
        if row["port"] not in DIRECTIONS:
            continue
        scope = "guided_6mode_fullwave" if row["scope"] == "guided_relative_only" else row["scope"]
        key = round(float(row["angle_deg"]), 8), row["port"], scope
        index.setdefault(key, []).append({
            "source": source_path(P1_OBSERVATIONS), "native_case": row["case_id"],
            "grid_um": number(row["grid_um"]), "status": row["status"],
            "candidate_db": number(row["xt_candidate_db"]),
            "resolution_db": number(row["conditional_xt_threshold_db"]),
            "observable": "FullWAVE conditional local relative overlap",
        })
    return index


def crossing_crosstalk(angle_deg, direction, mode_scope):
    """Retrieve exactly sampled local observables and resolution lines for an independent port."""
    angle, scope = _angle(angle_deg), _scope(mode_scope)
    if direction not in DIRECTIONS:
        raise ValueError("direction must be P3 or P4")
    if angle == 0:
        return _unknown("zero_angle_does_not_define_an_independent_crossing")
    scopes = tuple(GUIDED_SCOPES.values()) if scope == "guided" else (scope,)
    observations = [dict(row) for mode in scopes
                    for row in _xt_tables().get((round(angle, 8), direction, mode), [])]
    old_scope = "fund" if scope == "fund" else "guided"
    old = legacy().crossing_crosstalk(angle, direction, old_scope)
    if scope in {"fund", "guided"} and not old["interpolated"] and (old["value"] is not None or old.get("resolution_db") is not None):
        observations.append({
            "source": old["source"], "status": old["validity"],
            "candidate_db": old["value"], "resolution_db": old.get("resolution_db"),
            "observable": "historical local directional observable",
        })
    return _result(None, "local_observations" if observations else "unknown",
                   "exact_sample_directional_lookup",
                   [source_path(P2_BASELINE), source_path(P1_OBSERVATIONS)],
                   valid_range=[angle, angle] if observations else None,
                   observations=observations, direction=direction, mode_scope=scope,
                   reason="absolute_directional_transfer_not_calibrated")


def _sum_results(results, quantity):
    if results is None:
        return _unknown("required_geometry_not_supplied", quantity=quantity)
    usable = [row for row in results if row["value"] is not None]
    sources = list(dict.fromkeys(source for row in results for source in row["source"]))
    complete = len(usable) == len(results)
    sensitivity = [row["numerical_sensitivity_db"] for row in usable]
    known_subtotal = math.fsum(row["value"] for row in usable) if usable or complete else None
    return _result(known_subtotal if complete else None,
                   "engineering_subtotal" if complete else "unknown", "independent_excess_budget",
                   sources, sensitivity=math.fsum(sensitivity) if complete and None not in sensitivity else None,
                   known_subtotal_db=known_subtotal, quantity=quantity, expected=len(results),
                   counted=len(usable), missing=len(results)-len(usable))


def evaluate_route(route, mode_scope="fund"):
    """Evaluate additive engineering terms for one route, with explicit inventory and missing masks."""
    scope = _scope(mode_scope)
    api = legacy()
    supplied = dict(route, crossings=[])
    frozen_terms, _, _ = api._route_terms(supplied, "fund" if scope == "fund" else "guided")
    baseline = {name: _inherited(frozen_terms[name], quantity=name)
                for name in ("propagation", "planar_bend", "s_bend")}
    if scope == "guided_6mode_fullwave" and frozen_terms["s_bend"]["value"] != 0:
        baseline["s_bend"] = _unknown("frozen_complete_lift_has_three_mode_output")
    events = route.get("crossings")
    event_results = None
    if events is not None:
        event_results = []
        for event in events:
            if event.get("structure") == "line_line" and event.get("isolated") is not True:
                result = _unknown("board_event_isolation_unverified")
            else:
                result = crossing_loss(event["angle_deg"], scope, event)
            event_results.append(result)
    components = dict(baseline, crossing=_sum_results(event_results, "crossing"))
    budget = _sum_results(list(components.values()), "isolated_component_engineering_budget")
    return dict(budget, components=components, crossing_rows=event_results,
                inventory_complete=events is not None,
                mode_scope=scope, complete_end_to_end_loss_db=None,
                local_mode_mismatch_combined_into_complete_s_bend=True,
                absolute_crosstalk_db=None)


def evaluate_board(board):
    """Evaluate a frozen-route mapping or an explicit route/event inventory."""
    api = legacy()
    incoming = board["routes"]
    items = incoming.items() if isinstance(incoming, dict) else ((r["route_id"], r) for r in incoming)
    routes = {}
    for key, value in items:
        if str(key) in routes:
            raise ValueError(f"duplicate route ID {key}")
        routes[str(key)] = dict(value)
    if "crossings" in board:
        if any(route.get("crossings") is not None for route in routes.values()):
            raise ValueError("provide crossing inventory at the route or board level")
        inventory = board["crossings"]
        for route in routes.values():
            route["crossings"] = [] if inventory is not None else None
        for event in api._routed_events(inventory or [], board.get("scheme") == "G4"):
            if event["source_route"] not in routes or event["destination_route"] not in routes:
                raise ValueError("crossing endpoint missing from board routes")
            routes[event["source_route"]]["crossings"].append(event)
    summaries = {}
    for scope in SCOPES:
        evaluated = {key: evaluate_route(route, scope) for key, route in routes.items()}
        coverage = all(route.get("crossings") is not None for route in routes.values())
        n_events = sum(len(route.get("crossings") or []) for route in routes.values()) if coverage else None
        statuses = Counter(row["status"] for route in evaluated.values() for row in route["crossing_rows"] or [])
        by_direction = None
        if coverage:
            counts = Counter(event.get("branch", event.get("direction")) for route in routes.values()
                             for event in route["crossings"])
            by_direction = {direction: {"denominator": counts[direction], "absolute_count": 0,
                                        "coverage": 0.0 if counts[direction] else None}
                            for direction in DIRECTIONS}
        summaries[scope] = {
            "routes": evaluated, "complete_route_loss_db": None,
            "engineering_statistics_db": api._stats(r["value"] for r in evaluated.values() if r["value"] is not None),
            "crossing_status_counts": dict(statuses), "directed_events": n_events,
            "absolute_xt_by_local_port": by_direction, "absolute_crosstalk_db": None,
        }
    return dict(summaries, database_version=VERSION, status="candidate",
                assumptions="independent local matched-reference excess terms")
