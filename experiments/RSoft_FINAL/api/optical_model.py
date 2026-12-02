"""Read-only local optical data and Phase 4 engineering budgets (standard library only)."""

import csv
import json
import math
from bisect import bisect_left
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import mean, median


_DATABASE = Path(__file__).resolve().parents[1] / "optical_database"
_TOL = 1e-5
_SCOPES = ("fund", "guided")


@lru_cache(maxsize=None)
def _table(name):
    with (_DATABASE / name).open(encoding="utf-8", newline="") as stream:
        return tuple(csv.DictReader(stream))


@lru_cache(maxsize=None)
def _json(name):
    return json.loads((_DATABASE / name).read_text(encoding="utf-8"))


def _n(value):
    return None if value in (None, "") else float(value)


def _input(value, name, *, minimum=0):
    number = float(value)
    if not math.isfinite(number) or number < minimum:
        raise ValueError(f"{name} must be finite and at least {minimum}")
    return number


def _scope(mode_scope):
    scopes = {"fund": "fund", "fundamental": "fund", "guided": "guided", "all_guided": "guided"}
    try:
        return scopes[mode_scope]
    except KeyError:
        raise ValueError("mode_scope must be fund or guided") from None


def _db(power):
    return 10 * math.log10(power) if power > 0 else None


def _sources(*origins):
    return list(dict.fromkeys(item for origin in origins if origin
                              for item in origin.split(" | ")))


def _result(value, unit, source, confidence, record_type, *,
            uncertainty=None, interpolated=False, engineering_proxy=False,
            out_of_range=False, validity=None, **details):
    return {
        "value": value, "unit": unit, "source": _sources(source),
        "confidence": confidence, "record_type": record_type,
        "interpolated": interpolated, "engineering_proxy": engineering_proxy,
        "numerical_uncertainty": uncertainty, "out_of_range": out_of_range,
        "validity": validity or ("available" if value is not None else "missing"),
        **details,
    }


def _missing(reason, *, out_of_range=False, unit="dB", source=None):
    return _result(None, unit, source, "E", "missing", out_of_range=out_of_range, reason=reason)


def propagation_loss(length_mm):
    """Nominal dB budget over the full geometric centreline length."""
    length = _input(length_mm, "length_mm")
    data = _json("propagation_loss.json")
    return _result(data["alpha_db_per_cm"] * length / 10, "dB", data["source"],
                   "nominal_input", "nominal_input",
                   alpha_db_per_cm=data["alpha_db_per_cm"])


@lru_cache(maxsize=1)
def _bend_rates():
    rows = _table("planar_bending_loss.csv")
    rates = defaultdict(float)
    for row in rows:
        radius = float(row["radius_mm"])
        rates[radius] = max(rates[radius], float(row["max_abs_computed_db_per_cm"]))
    return dict(rates), rows[0]["source"]


def _planar(radius, length):
    rates, origin = _bend_rates()
    radii = sorted(rates)
    pos = bisect_left(radii, radius)
    exact = radius in rates
    if not exact and (pos == 0 or pos == len(radii)):
        return _missing("radius_outside_archived_planar_sweep", out_of_range=True, source=origin)
    rate = rates[radius] if exact else max(rates[radii[pos-1]], rates[radii[pos]])
    return _result(rate * length / 10, "dB", origin, "D", "resolution_envelope",
                   engineering_proxy=not exact, validity="envelope_only",
                   value_semantics="observed_configuration_envelope", rate_db_per_cm=rate,
                   below_design_radius=radius < 15)


def planar_bend_loss(radius_mm, angle_deg):
    """Observed arc envelope; the Phase 4 between-radius rule uses the larger adjacent rate."""
    radius = _input(radius_mm, "radius_mm")
    angle = abs(float(angle_deg))
    if not math.isfinite(angle) or angle > 360:
        raise ValueError("absolute arc angle must be between 0 and 360 degrees")
    return _planar(radius, radius * math.radians(angle))


def s_bend_loss(height_um, mode_scope):
    """Full R15 double-arc matched excess loss, on one of the ten frozen heights."""
    height, scope = _input(height_um, "height_um"), _scope(mode_scope)
    rows = _table("s_bend_loss_final.csv")
    for row in rows:
        if abs(float(row["height_um"]) - height) < _TOL:
            return _result(float(row[f"l{scope}_db"]), "dB", row["source"], "A", row["record_type"],
                           uncertainty=float(row[f"observed_{scope}_uncertainty_db"]),
                           native_runs=[row["path_bend"], row["path_straight"]],
                           mode_scope=scope, radius_mm=15)
    return _missing("height_has_no_frozen_R15_configuration", out_of_range=True,
                    source=rows[0]["source"])


@lru_cache(maxsize=2)
def _il_knots(scope):
    return tuple((float(row["angle_deg"]), row) for row in _table("crossing_loss_final.csv")
                 if row["mode_scope"] == scope and row["value_db"])


def _near_index(knots, angle):
    pos = bisect_left([value for value, _ in knots], angle)
    match = next((row for value, row in knots[max(0, pos-1):pos+1]
                  if abs(value-angle) < _TOL), None)
    return pos, match


def _angular_loss(angle, scope):
    knots = _il_knots(scope)
    pos, row = _near_index(knots, angle)
    if row is not None:
        interpolated = row["record_type"] == "interpolated_estimate"
        spread = _n(row["observed_sensitivity_db"])
        return _result(float(row["value_db"]), "dB", row["source"], row["precision_state"],
                       row["record_type"], interpolated=interpolated, engineering_proxy=interpolated,
                       uncertainty=spread if spread != 0 else None, source_sensitivity_db=spread,
                       source_status=row["source_status"], solver=row["solver"])
    if 0 < pos < len(knots):
        x, low = knots[pos-1]
        y, high = knots[pos]
        if y-x <= 15:
            weight = (angle-x)/(y-x)
            a, b = float(low["value_db"]), float(high["value_db"])
            value = (1-weight)*a + weight*b
            controls = [_n(r["observed_sensitivity_db"]) for r in (low, high)]
            spread = max(abs(value-a), abs(value-b), *controls) if None not in controls else None
            source = f"{low['source']} | {high['source']}"
            return _result(value, "dB", source, "B", "interpolated_estimate",
                           interpolated=True, engineering_proxy=True, uncertainty=spread,
                           source_sensitivity_db=spread, source_status="engineering_angle_proxy",
                           bracket_deg=[x, y])
    return _missing("angle_has_no_supported_loss_bracket", out_of_range=(pos in (0, len(knots))))


@lru_cache(maxsize=2)
def _curves(scope):
    inherited = []
    groups = defaultdict(list)
    for row in _table("real_curvature_crossing.csv"):
        if row["scope"] != scope:
            continue
        if row["evidence_phase"] == "phase3":
            inherited.append(row)
        if float(row["angle_deg"]) <= 50:
            groups[int(row["event_id"])].append(row)
    qualified = {}
    for event_id, group in groups.items():
        losses = [float(row["difference_il_db"]) for row in group]
        if len({row["grid_um"] for row in group}) < 2 or max(losses)-min(losses) > .005:
            continue
        best = min(group, key=lambda row: float(row["grid_um"]))
        xts = [float(row["difference_xt_db"]) for row in group if row["difference_xt_db"]]
        if len(xts) != len(group) or max(xts)-min(xts) > 1:
            best = dict(best, difference_xt_db="")
        qualified[event_id] = best, group
    il_error = max(abs(float(row["difference_il_db"])) for row in inherited)
    xt_error = max(abs(float(row["difference_xt_db"])) for row in inherited if row["difference_xt_db"])
    return qualified, il_error, xt_error


def _geometry(geometry_type):
    geometry = {"structure": geometry_type} if isinstance(geometry_type, str) else geometry_type
    if not isinstance(geometry, dict):
        raise TypeError("geometry_type must be a string or event mapping")
    return geometry


def _curve_for(geometry, angle, scope):
    qualified, il_error, xt_error = _curves(scope)
    event_id = int(geometry.get("event_id") or 0)
    shallow = angle <= 8 and geometry["structure"] == "arc_arc" and (
        float(geometry.get("kappa_a_mm_inv") or 0) * float(geometry.get("kappa_b_mm_inv") or 0) > 0)
    if shallow:
        il_error = max(il_error, abs(float(qualified[581][0]["difference_il_db"])))
    delta = qualified.get(event_id) if geometry.get("use_g4_curvature") else None
    if delta:
        row = delta[0]
        curvature = [_n(geometry.get(f"kappa_{side}_mm_inv")) for side in "ab"]
        if (abs(float(row["angle_deg"])-angle) >= _TOL or row["structure"] != geometry["structure"]
                or str(geometry.get("source_route")) != row["route_a"]
                or str(geometry.get("destination_route")) != row["route_b"]
                or any(value is None or abs(value-float(row[f"curvature_{side}_mm_inv"])) >= _TOL
                       for value, side in zip(curvature, "ab"))):
            delta = None
    return delta, il_error, xt_error


def _add_source(result, *source):
    return _sources(" | ".join(result["source"]), *source)


def crossing_loss(angle_deg, mode_scope, geometry_type):
    """Paired excess IL. A qualified G4 event map can provide directed curvature evidence."""
    angle, scope = _input(angle_deg, "angle_deg"), _scope(mode_scope)
    geometry = _geometry(geometry_type)
    if geometry.get("structure") not in {"line_line", "line_arc", "arc_line", "arc_arc"}:
        return _missing("crossing_geometry_type_not_covered", out_of_range=True)
    result = _angular_loss(angle, scope)
    if result["value"] is None or geometry["structure"] == "line_line":
        return result
    delta, il_error, _ = _curve_for(geometry, angle, scope)
    if delta and int(delta[0]["event_id"]) == 581:
        row, group = delta
        curve = [float(r["curved_il_db"]) for r in group]
        spread = max(curve)-min(curve)
        return _result(float(row["curved_il_db"]), "dB", row["source"], "B", "native_solve_derived",
                       uncertainty=spread, source_sensitivity_db=spread,
                       source_status="local_matched_curve_candidate",
                       native_run=row["curved_source"], curvature_sensitivity_db=il_error)
    if delta:
        result["value"] += float(delta[0]["difference_il_db"])
        result["source"] = _add_source(result, delta[0]["source"])
    spread = result["source_sensitivity_db"]
    return dict(result, confidence="B", engineering_proxy=True, record_type="curvature_proxy",
                curvature_sensitivity_db=il_error,
                numerical_uncertainty=spread+il_error if spread is not None else None,
                source_sensitivity_db=spread+il_error if spread is not None else None,
                curvature_correction_applied=delta is not None)


@lru_cache(maxsize=4)
def _xt_knots(scope, direction):
    return tuple(sorted((r["angle_deg"], r) for r in _json("crossing_crosstalk_selection.json")
                        if r["scope"] == scope and r["port"] == direction))


def crossing_crosstalk(angle_deg, direction, mode_scope):
    """Independent port lookup; only adjacent compatible numeric knots permit power interpolation."""
    angle, scope = _input(angle_deg, "angle_deg"), _scope(mode_scope)
    direction = str(direction).upper()
    if direction not in {"P3", "P4"}:
        raise ValueError("direction must be P3 or P4")
    if angle < 5-_TOL or angle > 90+_TOL:
        return _missing("angle_outside_final_target_range", out_of_range=True)
    knots = _xt_knots(scope, direction)
    pos, row = _near_index(knots, angle)
    if row is not None:
        state = row["state"]
        record = {"C": "strict_upper_bound", "D": "resolution_line", "E": "missing"}.get(
            state, "native_solve_derived")
        return _result(row["value_db"] if state in {"A", "B"} else None, "dB", row["source"], state,
                       record, uncertainty=row["spread_db"], resolution_db=row.get("threshold_db"),
                       reported_configuration_power=row.get("power"), solver=row["solver"],
                       validity={"C": "bound_only", "D": "resolution_only", "E": "missing"}.get(state),
                       upper_bound_db=row["value_db"] if state == "C" else None)
    if 0 < pos < len(knots):
        x, lo = knots[pos-1]
        y, hi = knots[pos]
        if (y-x <= 12.5 and lo["solver"] == hi["solver"]
                and all(r["state"] in {"A", "B"} and r["value_db"] is not None for r in (lo, hi))):
            weight = (angle-x)/(y-x)
            a, b = lo["value_db"], hi["value_db"]
            value = _db((1-weight)*10**(a/10) + weight*10**(b/10))
            spread = max(abs(a-value), abs(b-value), lo["spread_db"] or 0, hi["spread_db"] or 0)
            controlled = lo["state"] == hi["state"] == "A" and y-x <= 5
            return _result(value, "dB", f"{lo['source']} | {hi['source']}", "B",
                           "interpolated_estimate", interpolated=True, engineering_proxy=not controlled,
                           uncertainty=spread, solver=lo["solver"], bracket_deg=[x, y],
                           method="controlled_endpoint_interpolation" if controlled else "engineering_angle_proxy")
    return _missing("no_adjacent_compatible_resolved_directional_knots",
                    source="experiments/RSoft_OPTICAL_VALIDATION_PHASE4/03_final_crossing_database/selection.json")


@lru_cache(maxsize=1)
def _coupling_knots():
    return sorted((float(r["center_spacing_um"]), r) for r in _table("parallel_coupling.csv")
                  if r["record_type"] == "engineering_model")


def parallel_coupling(distance_um, length_mm):
    """Local phase-matched power fraction sin²(κ L), using logarithmic κ interpolation."""
    distance, length = _input(distance_um, "distance_um"), _input(length_mm, "length_mm")
    knots = _coupling_knots()
    pos, row = _near_index(knots, distance)
    if row is not None:
        kappa = float(row["scalar_kappa_um_inv"])
        model_kappa_envelope = float(row["scalar_kappa_envelope_um_inv"])
        source = row["source"]
    elif 0 < pos < len(knots):
        x, a = knots[pos-1]
        y, b = knots[pos]
        w = (distance-x)/(y-x)
        k0, k1 = math.log(float(a["scalar_kappa_um_inv"])), math.log(float(b["scalar_kappa_um_inv"]))
        kappa = math.exp((1-w)*k0 + w*k1)
        e0, e1 = math.log(float(a["scalar_kappa_envelope_um_inv"])), math.log(float(b["scalar_kappa_envelope_um_inv"]))
        model_kappa_envelope = math.exp((1-w)*e0+w*e1)
        source = a["source"]
    else:
        return _missing("distance_outside_scalar_overlap_knots", out_of_range=True,
                        unit="power fraction", source=knots[0][1]["source"])
    length_um = length*1000
    value = math.sin(kappa*length_um)**2
    return _result(value, "power fraction", source, "B", "engineering_model", interpolated=row is None,
                   engineering_proxy=True, kappa_um_inv=kappa, value_db=_db(value), phase_matched=True,
                   model_envelope_power=min(1, (model_kappa_envelope*length_um)**2))


def _combine(results, *, confidence="B", record_type="engineering_budget"):
    if results is None:
        return _missing("required_geometry_not_supplied")
    sources = " | ".join(s for r in results for s in r["source"])
    if any(r["value"] is None for r in results):
        return _missing("one_or_more_required_terms_missing", source=sources,
                        out_of_range=any(r["out_of_range"] for r in results))
    widths = [r["numerical_uncertainty"] for r in results]
    return _result(sum(r["value"] for r in results), "dB", sources, confidence, record_type,
                   uncertainty=sum(widths) if all(w is not None for w in widths) else None,
                   interpolated=any(r["interpolated"] for r in results),
                   engineering_proxy=any(r["engineering_proxy"] for r in results))


def _entries(value):
    return value if isinstance(value, (list, tuple)) else None


def _route_terms(route, scope):
    if "planar_bends" in route:
        arcs = _entries(route["planar_bends"])
        planar = None if arcs is None else [
            planar_bend_loss(arc["radius_mm"], arc["angle_deg"]) for arc in arcs
        ]
    elif isinstance(route.get("planar"), dict):
        planar = [_planar(_input(radius, "radius_mm"), _input(length, "arc_length_mm"))
                  for radius, length in route["planar"].items()]
    else:
        planar = None
    if planar is not None:
        planar = [_missing("radius_below_final_design_minimum", out_of_range=True)
                  if result.get("below_design_radius") else result for result in planar]
    if "s_bends" in route:
        bends = _entries(route["s_bends"])
        elevation = None if bends is None else [
            (bend["height_um"], bend["radius_mm"]) for bend in bends
        ]
    else:
        elevation = _entries(route.get("elevation"))
    transitions = None if elevation is None else [
        s_bend_loss(abs(float(height)), scope) if float(radius) == 15 else
        _missing("only_R15_double_arc_elevation_is_qualified", out_of_range=True)
        for height, radius in elevation
    ]
    crossings = _entries(route.get("crossings"))
    crossing = None if crossings is None else [
        crossing_loss(row["angle_deg"], scope, row) for row in crossings
    ]
    components = {
        "propagation": propagation_loss(route["length_mm"]) if "length_mm" in route else
        _missing("full_geometric_path_length_not_supplied"),
        "planar_bend": _combine(planar, confidence="D", record_type="resolution_envelope"),
        "s_bend": _combine(transitions, confidence="A"),
        "crossing": _combine(crossing),
    }
    return components, transitions, crossing


def evaluate_route(route_geometry, mode_scope="fund"):
    """Evaluate supplied geometry; explicit empty lists denote structurally absent terms."""
    scope = _scope(mode_scope)
    components, transitions, crossing = _route_terms(route_geometry, scope)
    total = _combine(list(components.values()))
    pressure = None
    if total["value"] is not None:
        sensitivity = sum(term["numerical_uncertainty"] for term in transitions)
        for term in crossing:
            observed = term.get("source_sensitivity_db")
            sensitivity += observed if observed is not None else .005+term.get("curvature_sensitivity_db", 0)
        pressure = [total["value"]-components["planar_bend"]["value"]-sensitivity,
                    total["value"]+sensitivity]
    return dict(total, components=components, engineering_stress_interval_db=pressure,
                mode_scope=scope, coherent_transfer=False,
                scope_note="includes planar numerical envelope and complete S-bend excess loss")


def _event_power(event, scope, routes):
    angle = float(event["angle_deg"])
    direction = str(event.get("branch") or event.get("direction") or "").upper()
    if direction not in {"P3", "P4"}:
        return _missing("directional_port_not_supplied", unit="power fraction")
    xt = crossing_crosstalk(angle, direction, scope)
    center = xt["value"]
    if event.get("structure") not in {"line_line", "line_arc", "arc_line", "arc_arc"}:
        return _missing("crossing_geometry_type_not_covered", out_of_range=True, unit="power fraction")
    delta, _, curve_error = _curve_for(event, angle, scope)
    local_actual = bool(delta and int(delta[0]["event_id"]) == 581)
    sensitivity = xt["numerical_uncertainty"]
    if center is not None and direction == "P3" and delta and delta[0]["difference_xt_db"]:
        row, group = delta
        center += float(row["difference_xt_db"])
        xt["source"] = _add_source(xt, row["source"])
        if local_actual:
            center = float(row["curved_xt_db"])
            values = [float(r["curved_xt_db"]) for r in group]
            sensitivity = max(values)-min(values)
            xt.update(engineering_proxy=False, interpolated=False, confidence="B")
    if center is None:
        return dict(xt, unit="power fraction", local_xt_db=None)
    if sensitivity is not None and event["structure"] != "line_line" and not local_actual:
        sensitivity += curve_error
    if "source_s_mm" not in event or "destination_s_mm" not in event:
        return _missing("event_path_positions_not_supplied", unit="power fraction")
    destination = routes.get(event["destination_route"])
    source = routes.get(event["source_route"])
    if source is None or destination is None:
        return _missing("event_route_not_supplied", unit="power fraction")
    if "length_mm" not in source or "length_mm" not in destination:
        return _missing("full_route_path_length_not_supplied", unit="power fraction")
    s0 = _input(event["source_s_mm"], "source_s_mm")
    s1 = _input(event["destination_s_mm"], "destination_s_mm")
    if s0 > float(source["length_mm"]) + _TOL or s1 > float(destination["length_mm"]) + _TOL:
        return _missing("event_path_position_outside_route", unit="power fraction")
    tail = max(0, float(destination["length_mm"])-s1)
    path_db = propagation_loss(s0 + tail)["value"]
    return dict(xt, value=10**((center-path_db)/10), unit="power fraction", local_xt_db=center,
                numerical_uncertainty=sensitivity, uncertainty_unit="dB",
                engineering_proxy=xt["engineering_proxy"] or
                (event["structure"] != "line_line" and not local_actual))


def _routed_events(rows, use_g4):
    for row in rows:
        if "source_route" in row:
            yield dict(row, source_route=str(row["source_route"]),
                       destination_route=str(row["destination_route"]),
                       use_g4_curvature=use_g4)
        else:
            for a, b in (("a", "b"), ("b", "a")):
                yield dict(row, source_route=str(row[f"route_{a}"]), destination_route=str(row[f"route_{b}"]),
                           source_s_mm=row[f"s_{a}_mm"], destination_s_mm=row[f"s_{b}_mm"],
                           use_g4_curvature=use_g4)


def _pair(entries):
    values = [row["value"] for row in entries if row["value"] is not None]
    count = len(entries)-len(values)
    partial = sum(values) if values else None
    sensitivity = None
    if not count and all(row["numerical_uncertainty"] is not None for row in entries):
        sensitivity = [sum(row["value"] * 10**(sign*row["numerical_uncertainty"]/10) for row in entries)
                       for sign in (-1, 1)]
    return {"power": partial if not count else None, "partial_power": partial, "unit": "power fraction",
            "valid": not count, "has_crossing": True, "missing": bool(count),
            "event_count": len(entries), "missing_count": count, "evidence": entries,
            "sensitivity_interval_power": sensitivity}


def _stats(values):
    values = sorted(values)
    if not values:
        return {"n": 0}

    def percentile(fraction):
        at = fraction*(len(values)-1)
        i = int(at)
        return values[i] + (at-i)*(values[min(i+1, len(values)-1)]-values[i])

    return {"n": len(values), "min": values[0], "mean": mean(values), "median": median(values),
            "p95": percentile(.95), "p99": percentile(.99), "max": values[-1]}


def evaluate_board(routes_geometry):
    """Evaluate both mode scopes and sparse directional crossing powers by route ID."""
    if isinstance(routes_geometry, (list, tuple)):
        board = {"routes": routes_geometry}
    else:
        board = routes_geometry if "routes" in routes_geometry else {"routes": routes_geometry}
    incoming = board["routes"]
    items = incoming.items() if isinstance(incoming, dict) else ((r["route_id"], r) for r in incoming)
    routes = {}
    for rid, route in items:
        if str(rid) in routes:
            raise ValueError(f"duplicate route ID {rid}")
        routes[str(rid)] = dict(route)
    if "crossings" in board:
        crossing_rows = _entries(board["crossings"])
        if crossing_rows is not None and any(route.get("crossings") is not None for route in routes.values()):
            raise ValueError("supply the board-level crossing list or per-route crossing lists")
        for route in routes.values():
            route["crossings"] = [] if crossing_rows is not None else None
        for event in _routed_events(crossing_rows or (), board.get("scheme") == "G4"):
            rid = event["source_route"]
            if rid not in routes:
                raise ValueError(f"crossing refers to unsupplied source route {rid}")
            routes[rid]["crossings"].append(event)
    result = {}
    for scope in _SCOPES:
        budgets = {rid: evaluate_route(route, scope) for rid, route in routes.items()}
        pairs = defaultdict(list)
        for rid, route in routes.items():
            for event in _entries(route.get("crossings")) or ():
                destination = event.get("destination_route")
                if destination is not None:
                    to = str(destination)
                    mapped = dict(event, destination_route=to, source_route=rid)
                    pairs[rid, to].append(_event_power(mapped, scope, routes))
        known_geometry = all(_entries(route.get("crossings")) is not None for route in routes.values())
        denominator = sum(len(route["crossings"]) for route in routes.values()) if known_geometry else None
        xt_coverage = Counter(entry["confidence"] for entries in pairs.values() for entry in entries)
        result[scope] = {
            "routes": budgets,
            "loss_statistics_db": _stats(r["value"] for r in budgets.values() if r["value"] is not None),
            "mean_engineering_stress_interval_db": [mean(bands) for bands in zip(
                *(r["engineering_stress_interval_db"] for r in budgets.values()
                  if r["engineering_stress_interval_db"] is not None))] or None,
            "direct_crosstalk_pairs": [dict(_pair(entries), source_route=src, destination_route=dst)
                                       for (src, dst), entries in pairs.items()],
            "directed_events": denominator,
            "directed_events_with_crosstalk_coefficient": sum(
                row["value"] is not None for group in pairs.values() for row in group),
            "crosstalk_event_confidence": dict(xt_coverage),
            "coverage_scope": "single-crossing direct propagation; unlisted pairs unmodelled",
        }
    return dict(result, database_version=_json("material_parameters.json")["data_version"],
                coherent_transfer=False, independent_event_budget=True)
