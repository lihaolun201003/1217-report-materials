"""Estimate direct, single-crossing contributions to the frozen board budget."""
from bisect import bisect_left
from collections import defaultdict
from itertools import groupby
import json
import math

import numpy as np

from reduce_crossings import db, table
from run_rsoft import ALPHA_DB_CM, ROOT, write_json
from summarize import csv_table


STANDARD = (5, 5.153763, 7.5, 10, 12.5, 15, 20, 25, 30, 35, 40, 45, 50, 55,
            60, 65, 70, 75, 80, 85, 90)
SCOPES = ("fund", "guided")


def number(row, key):
    return float(row[key]) if row.get(key) else None


def observations(rows, scope, metric, allow_relative_fullwave=False):
    groups = defaultdict(list)
    for r in rows:
        angle, solver = float(r["angle_deg"]), r["solver"]
        if r["scope"] != scope or r["structure"] != "line_line" or number(r, metric) is None:
            continue
        if solver == "BeamPROP normal core" and angle <= 50 and metric != "backward_xt_db":
            groups["BeamPROP"].append(r)
        elif solver.startswith("FullWAVE") and angle >= 30 and (scope == "fund" or
                (allow_relative_fullwave and metric == "excess_il_db")):
            # At 90° the finest existing cross-port result is below the
            # detection criterion. The coarser observed values remain evidence.
            if angle == 90 and metric != "excess_il_db":
                continue
            if not r["il_status"].startswith("diagnostic"):
                groups["FullWAVE"].append(r)
    return {group: sorted((a, min(records, key=lambda r: (
        r["solver"] == "FullWAVE Phase2", number(r, "grid_um") or math.inf)))
        for a, records in groupby(sorted(group_rows, key=lambda r: float(r["angle_deg"])),
                                  key=lambda r: float(r["angle_deg"])))
        for group, group_rows in groups.items()}


def lookup(sources, angle, metric):
    preference = ("BeamPROP", "FullWAVE") if angle <= 30 else ("FullWAVE", "BeamPROP")
    for solver in preference:
        knots = sources.get(solver, [])
        max_gap = 5 if solver == "BeamPROP" and angle > 30 else 15
        angles = [a for a, _ in knots]
        index = bisect_left(angles, angle)
        if index < len(knots) and abs(angles[index] - angle) < 1e-7:
            endpoints = [knots[index]]
        elif 0 < index < len(knots) and angles[index] - angles[index-1] <= max_gap:
            endpoints = knots[index-1:index+1]
        else:
            continue
        value = np.interp(angle, [a for a, _ in endpoints], [number(r, metric) for _, r in endpoints])
        spread_key = "il_observed_spread_db" if metric == "excess_il_db" else "xt_observed_spread_db"
        values = [number(r, "il_max_sampled_difference_db") if metric == "excess_il_db" else None
                  for _, r in endpoints] + [number(r, spread_key) for _, r in endpoints]
        # Include the bracket variation for a sensitivity scenario. No statistical bound is inferred.
        variation = [abs(number(r, metric)-value) for _, r in endpoints] if len(endpoints) > 1 else []
        spread = max([v for v in values if v is not None] + variation, default=None)
        state = ("interpolated_estimate" if len(endpoints) > 1 else
                 endpoints[0][1]["il_status" if metric == "excess_il_db" else
                                 "xt_forward_status" if metric == "forward_xt_db" else "xt_backward_status"])
        return float(value), spread, solver, state, " | ".join(r["source"] for _, r in endpoints)
    return None, None, None, "unresolved", None


def main():
    source = table(ROOT / "crossing_database.csv")
    metrics = ("excess_il_db", "forward_xt_db", "backward_xt_db")
    library = {(s, m): observations(source, s, m) for s in SCOPES for m in metrics}
    relative_guided = observations(source, "guided", "excess_il_db", allow_relative_fullwave=True)
    angle_rows = [
        dict(angle_deg=a, scope=s, metric=m, value_db=v, observed_sensitivity_db=u,
             solver=solver, status=state, source=path)
        for a in STANDARD for (s, m), knots in library.items()
        for v, u, solver, state, path in (lookup(knots, a, m),)]
    for row in angle_rows:
        if row["value_db"] is not None or row["metric"] == "excess_il_db":
            continue
        key = row["metric"].replace("_xt_db", "_conditional_threshold_db")
        candidates = [r for r in source if r["scope"] == row["scope"] and
                      float(r["angle_deg"]) == row["angle_deg"] and number(r, key) is not None]
        if candidates:
            best = min(candidates, key=lambda r: number(r, "grid_um") or math.inf)
            row.update(conditional_threshold_db=number(best, key), solver=best["solver"],
                       status="conditional_resolution_threshold", source=best["source"])
    csv_table(ROOT / "05_crossing_database" / "engineering_angle_table.csv", angle_rows)
    wide = []
    for angle in STANDARD:
        combined = {"angle_deg": angle}
        for row in angle_rows:
            if row["angle_deg"] != angle:
                continue
            metric = row["metric"].removesuffix("_db")
            key = f"{row['scope']}_{metric}"
            combined[f"{key}_db"] = row["value_db"]
            combined[f"{key}_solver"] = row["solver"]
            combined[f"{key}_sensitivity_db"] = row["observed_sensitivity_db"]
            combined[f"{key}_confidence"] = row["status"]
            combined[f"{key}_conditional_threshold_db"] = row.get("conditional_threshold_db")
        alt, error, solver, status, path = lookup(relative_guided, angle, "excess_il_db")
        combined.update(guided_relative_scenario_il_db=alt, guided_relative_scenario_sensitivity_db=error,
                        guided_relative_scenario_solver=solver, guided_relative_scenario_status=status,
                        guided_relative_scenario_source=path)
        wide.append(combined)
    csv_table(ROOT / "crossing_engineering_database.csv", wide)
    directory = ROOT / "08_board_prediction"
    base = table(directory / "board_engineering_budget.csv")
    by_id = {int(r["route_id"]): r for r in base}
    coupling_reference = ROOT / "00_baseline_audit" / "reference_geometry" / "phase1_parallel_green_overlap.csv"
    coupling_rows = {}
    if coupling_reference.is_file():
        coupling_rows = {float(r["spacing_um"]): r for r in table(coupling_reference)}
    events = table(ROOT / "06_real_geometry_crossing" / "local_frames.csv")
    assert len(base) == 1024 and len(events) == 1283
    curly = table(ROOT / "06_real_geometry_crossing" / "paired_curvature_sensitivity.csv")
    tested_grids = defaultdict(set)
    for row in curly:
        if float(row["angle_deg"]) <= 50:
            tested_grids[row["event_id"], row["scope"]].add(float(row["grid_um"]))
    curly = [row for row in curly if len(tested_grids[row["event_id"], row["scope"]]) >= 2]
    measured_curvature = {}
    for row in sorted(curly, key=lambda row: float(row["grid_um"])):
        measured_curvature.setdefault((row["event_id"], row["scope"]), row)
    sensitivity = {(s, k): max((abs(float(r[k])) for r in curly if r["scope"] == s and r[k]), default=None)
                   for s in SCOPES for k in ("difference_il_db", "difference_xt_db")}
    local = defaultdict(list)
    provisional_guided = defaultdict(list)
    direct = defaultdict(list)
    event_rows = []
    for e in events:
        angle = float(e["angle_deg"])
        rotated = e["bpm_secondary_reversed"] == "True"
        direction = "backward_xt_db" if rotated else "forward_xt_db"
        interaction = 7 / math.sin(math.radians(angle))
        curvature = sum(abs(float(e[f"kappa_{side}_um_inv"])) for side in "ab")
        tangent_variation = math.degrees(curvature * interaction / 2)
        sag = curvature * interaction**2 / 8
        for scope in SCOPES:
            il, iu, solver, status, il_src = lookup(library[scope, "excess_il_db"], angle, "excess_il_db")
            xt, xu, xsolver, xs, xt_src = lookup(library[scope, direction], angle, direction)
            curved = e["structure"] != "line_line"
            for aggressor, victim in ("ab", "ba"):
                a, b = int(e["route_" + aggressor]), int(e["route_" + victim])
                curve = measured_curvature.get((e["event_id"], scope)) if aggressor == "a" else None
                il_delta = number(curve, "difference_il_db") if curve and il is not None else None
                xt_delta = (number(curve, "difference_xt_db")
                            if curve and xt is not None and direction == "forward_xt_db" else None)
                local_il = il + il_delta if il_delta is not None else il
                local_xt = xt + xt_delta if xt_delta is not None else xt
                path_mm = float(e[f"s_{aggressor}_mm"]) + float(by_id[b]["length_mm"]) - float(e[f"s_{victim}_mm"])
                attenuation = path_mm * ALPHA_DB_CM / 10
                extra_il = sensitivity[scope, "difference_il_db"] if curved else 0.
                extra_xt = sensitivity[scope, "difference_xt_db"] if curved else 0.
                loss_sensitivity = iu + extra_il if iu is not None and extra_il is not None else None
                xt_sensitivity = xu + extra_xt if xu is not None and extra_xt is not None else None
                event = dict(event_id=e["event_id"], angle_deg=angle, structure=e["structure"], scope=scope,
                                       core_overlap_length_proxy_um=interaction,
                                       relative_tangent_variation_proxy_deg=tangent_variation,
                                       combined_sag_proxy_um=sag,
                                       aggressor=a, victim=b, branch=direction, il_db=local_il, il_solver=solver,
                                       il_status=status, il_source=il_src, loss_sensitivity_db=loss_sensitivity,
                                       xt_local_db=local_xt, xt_status=xs, xt_solver=xsolver, xt_source=xt_src,
                                       applied_curvature_il_db=il_delta, applied_curvature_xt_db=xt_delta,
                                       curvature_source=curve["curved_source"] if curve else None,
                                       xt_sensitivity_db=xt_sensitivity, two_leg_propagation_db=attenuation,
                                       xt_at_victim_output_db=local_xt-attenuation if local_xt is not None else None)
                if scope == "guided":
                    alt, spread, method, state, path = lookup(relative_guided, angle, "excess_il_db")
                    if alt is not None and curve:
                        alt += float(curve["difference_il_db"])
                    error = spread + extra_il if spread is not None and extra_il is not None else None
                    provisional_guided[a].append((alt, error, method))
                    event.update(guided_relative_scenario_il_db=alt, guided_relative_scenario_solver=method,
                                 guided_relative_scenario_state=state, guided_relative_scenario_source=path,
                                 guided_relative_scenario_sensitivity_db=error)
                event_rows.append(event)
                local[a, scope].append((local_il, loss_sensitivity))
                direct[b, scope].append((a, local_xt-attenuation if local_xt is not None else None, xt_sensitivity))
    csv_table(directory / "crossing_event_engineering_estimates.csv", event_rows)
    pairs = []
    for row in base:
        route = int(row["route_id"])
        if coupling_rows:
            # Hypothetical full-length straight parallel neighbour at the
            # layer pitch. The real parallel run length and count are unknown.
            length_um = 1000 * float(row["length_mm"])
            for separation, key in ((50, "adjacent_layer_50um_full_length_scenario_xt_db"),
                                    (75, "nearby_75um_full_length_scenario_xt_db")):
                kappa = float(coupling_rows[separation]["scalar_kappa_envelope_um_inv"])
                row[key] = db(min(1., (kappa*length_um)**2))
        for scope in SCOPES:
            prefix = f"{scope}_"
            losses = local[route, scope]
            measured = [v for v, _ in losses if v is not None]
            known = len(measured) == len(losses)
            total = sum(measured) if measured or known else None
            budget = number(row, f"prop_plus_{scope}_budget_db")
            errors = [e for _, e in losses if e is not None]
            crossing_error = sum(errors) if len(errors) == len(losses) else None
            row[prefix+"crossing_il_missing_events"] = len(losses) - len(measured)
            row[prefix+"crossing_il_covered_subtotal_db"] = total
            row[prefix+"engineering_il_complete_for_crossings_db"] = budget + total if known and budget is not None else None
            row[prefix+"crossing_il_sensitivity_db"] = crossing_error
            for side, sign in (("lo", -1), ("hi", 1)):
                prior = number(row, f"prop_plus_{scope}_sampled_sensitivity_{side}_db")
                row[prefix+f"engineering_il_sampled_sensitivity_{side}_db"] = (
                    prior + total + sign * crossing_error
                    if known and prior is not None and crossing_error is not None else None)
            by_aggressor = defaultdict(list)
            for a, xt, error in direct[route, scope]:
                by_aggressor[a].append((xt, error))
            powers, envelopes = [], []
            missing = 0
            for a, terms in sorted(by_aggressor.items()):
                resolved = [(10**(v/10), u) for v, u in terms if v is not None]
                missing += len(terms) - len(resolved)
                power = sum(p for p, _ in resolved)
                envelope = sum(math.sqrt(p) for p, _ in resolved)**2
                upper = (sum(p*10**(u/10) for p, u in resolved)
                         if resolved and all(u is not None for _, u in resolved) else None)
                if resolved:
                    powers.append(power)
                    envelopes.append(envelope)
                pairs.append(dict(aggressor=a, victim=route, scope=scope, events=len(terms),
                                  missing_events=len(terms)-len(resolved), covered_incoherent_xt_db=db(power),
                                  covered_same_phase_xt_db=db(envelope), covered_upper_sensitivity_db=db(upper)))
            row[prefix+"direct_xt_missing_events"] = missing
            row[prefix+"direct_xt_covered_incoherent_db"] = db(sum(powers))
            row[prefix+"direct_xt_covered_same_aggressor_phase_envelope_db"] = db(sum(envelopes))
            row[prefix+"worst_covered_direct_pair_xt_db"] = db(max(powers, default=0))
            row[prefix+"direct_xt_complete_incoherent_db"] = db(sum(powers)) if not missing else None
        guided_inputs = provisional_guided[route]
        alt_missing = sum(v is None for v, _, _ in guided_inputs)
        alt_il = sum(v for v, _, _ in guided_inputs) if not alt_missing else None
        alt_budget = number(row, "prop_plus_guided_budget_db")
        row["guided_relative_scenario_fullwave_events"] = sum(s == "FullWAVE" for _, _, s in guided_inputs)
        row["guided_relative_scenario_missing_events"] = alt_missing
        row["guided_relative_scenario_crossing_il_db"] = alt_il
        row["guided_relative_scenario_board_il_db"] = (
            alt_budget + alt_il if alt_budget is not None and alt_il is not None else None)
        row["guided_relative_scenario_crossing_sensitivity_db"] = (
            sum(u for _, u, _ in guided_inputs) if all(u is not None for _, u, _ in guided_inputs) else None)
    csv_table(directory / "board_crossing_engineering_budget.csv", base)
    csv_table(directory / "board_direct_xt_pairs.csv", pairs)
    stats = {}
    for key in base[0]:
        if not key.endswith("_db") or key in ("nominal_prop_db",):
            continue
        values = [float(r[key]) for r in base if r.get(key) not in ("", None)]
        if values:
            stats[key] = dict(count=len(values), min=min(values), mean=float(np.mean(values)),
                              median=float(np.median(values)), p95=float(np.percentile(values, 95)),
                              p99=float(np.percentile(values, 99)), max=max(values))
    summary = dict(
        routes=len(base), events=len(events), ordered_route_pairs=len(pairs)//len(SCOPES),
        worst_covered_pair={scope: max(
            (r for r in pairs if r["scope"] == scope and r["covered_incoherent_xt_db"] is not None),
            key=lambda r: r["covered_incoherent_xt_db"], default=None) for scope in SCOPES},
        stats=stats, missing={f"{scope}_{k}": sum(r[f"{scope}_{k}"] for r in base) for scope in SCOPES
                              for k in ("crossing_il_missing_events", "direct_xt_missing_events")},
        guided_relative_scenario_missing_events=sum(r["guided_relative_scenario_missing_events"] for r in base),
        guided_relative_scenario_assumption="Matched ratios of imported native guided overlaps cancel common scale in through loss",
        curvature_sensitivity={f"{s}_{k}": v for (s, k), v in sensitivity.items()},
        coupling_status="Unresolved per route: layer and neighbour separation/run-length coverage required",
        conditional_layer_scope="Single hypothetical phase-matched, 50 µm parallel neighbour, "
                                "full route length and phase-1 scalar coefficient envelope",
        conditional_proximity_scope="One hypothetical 75 µm parallel neighbour over full route, "
                                    "separate from known same-layer transverse crossings",
        matrix_ready=False)
    write_json(directory / "crossing_engineering_summary.json", summary)
    board_file = ROOT / "board_summary.json"
    board_summary = json.loads(board_file.read_text(encoding="utf-8"))
    board_summary["engineering_crossings"] = summary
    write_json(board_file, board_summary)


if __name__ == "__main__":
    main()
