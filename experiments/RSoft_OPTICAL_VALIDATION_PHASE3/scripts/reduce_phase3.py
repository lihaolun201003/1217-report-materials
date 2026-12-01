"""Reduce native matched runs, retaining observations and traceable acceptance status."""
from collections import Counter, defaultdict
import json
import math
import re

import numpy as np

from convergence_runs import ROOT
from reduce_crossings import PORTS, db, native_tmn, table
from run_rsoft import write_json
from summarize import csv_table, monitors, native_files

BASELINE = ROOT / "00_baseline_audit"
STANDARD = (1, 2, 3, 4, 5, 7.5, 10, 12.5, 15, 20, 25, 30, 35, 40, 45,
            50, 55, 60, 65, 70, 75, 80, 85, 90)
ANGLES = sorted(set(STANDARD) | set(range(5, 16)) |
                {15 + 2.5 * i for i in range(7)} | set(range(40, 51)) | {5.153763})
SCOPES = ("fund", "guided")


def half_native():
    cases = dict(native_files("02_fullwave_convergence"))
    rows = []
    for label, pair in cases.items():
        if not label.endswith("_pair"):
            continue
        control_label = label.removesuffix("_pair") + "_control"
        if control_label not in cases:
            continue
        control = cases[control_label]
        config = json.loads((ROOT / "logs" / (label + "_config.json")).read_text())
        p, q = native_tmn(pair), native_tmn(control)
        for j, distance in enumerate(config["ports_um"]):
            incident_index = 10 * j + 9
            pin, pin_error, pin_early = p[incident_index, 1024]
            cin, cin_error, cin_early = q[incident_index, 1024]
            if min(pin, cin, pin_early, cin_early) <= 0:
                continue
            for k, port in enumerate(PORTS):
                index = 10 * j + 2 * k + 1
                pw, p_error, p_early = p[index, 1024]
                cw, c_error, c_early = q[index, 1024]
                fx, fx_error, _ = p[index + 1, 128]
                fc, _, _ = q[index + 1, 128]
                row = dict(config, port=port, port_distance_um=distance,
                           incident_power=pin, control_incident_power=cin,
                           incident_tail_relative=pin_error / pin,
                           control_incident_tail_relative=cin_error / cin,
                           flux_raw=fx, flux_control_raw=fc, flux_tail_delta_raw=fx_error,
                           pair=pair.relative_to(ROOT).as_posix(),
                           control=control.relative_to(ROOT).as_posix())
                row.pop("ports_um")
                row["fund_power"], row["fund_control"] = pw / pin, cw / cin
                row["fund_tail_delta"] = max(abs(pw / pin - p_early / pin_early),
                                             abs(cw / cin - c_early / cin_early))
                if port == "through":
                    row["fund_excess_il_db"] = -db((pw / pin) / (cw / cin))
                    row["fund_tail_il_db"] = abs(row["fund_excess_il_db"]
                                                 + db((p_early / pin_early) / (c_early / cin_early)))
                    row["fund_raw_il_db"] = -db(pw / pin)
                if config["modal"] and k < 3 and j == len(config["ports_um"]) // 2:
                    first = 10 * len(config["ports_um"]) + 6 * k + 1
                    modes = np.array([p[first + i, 1024] for i in range(6)])
                    mode_controls = np.array([q[first + i, 1024] for i in range(6)])
                    for i in range(6):
                        row[f"m{i}_power"] = modes[i, 0] / pin
                        row[f"m{i}_control"] = mode_controls[i, 0] / cin
                    vectors, refs = modes[:, 0].sum() / pin, mode_controls[:, 0].sum() / cin
                    early, ref_early = modes[:, 2].sum() / pin_early, mode_controls[:, 2].sum() / cin_early
                    if config.get("orthogonal"):
                        i0 = 10 * len(config["ports_um"]) + 18 + 1
                        native_in = np.array([p[i0 + i, 1024] for i in range(6)]).sum(axis=0)
                        control_in = np.array([q[i0 + i, 1024] for i in range(6)]).sum(axis=0)
                        if min(native_in[0],control_in[0],native_in[2],control_in[2]) > 0:
                            row["orthogonal_modal_incident_power"] = native_in[0]
                            row["orthogonal_modal_control_incident_power"] = control_in[0]
                            row["guided_modal_incident_gain_ratio"] = (native_in[0]/pin)/(control_in[0]/cin)
                            vectors, refs = modes[:,0].sum()/native_in[0], mode_controls[:,0].sum()/control_in[0]
                            early, ref_early = modes[:,2].sum()/native_in[2], mode_controls[:,2].sum()/control_in[2]
                            reflected = sum(p[i0+6+i,1024][0] for i in range(6))
                            reflected_ref = sum(q[i0+6+i,1024][0] for i in range(6))
                            row["orthogonal_guided_reflection_candidate"] = reflected/native_in[0]
                            row["orthogonal_guided_reflection_control"] = reflected_ref/control_in[0]

                    row["guided_reference_state"] = ("orthogonal_input_projected" if "orthogonal_modal_incident_power" in row else "mixed_reference_diagnostic")
                    row["guided_power"], row["guided_control"] = vectors, refs
                    row["guided_tail_delta"] = max(abs(early - vectors), abs(ref_early - refs))
                    if port == "through" and row["guided_reference_state"] == "orthogonal_input_projected" and max(vectors,refs) > 10**(.005/10):
                        row["guided_reference_state"] = "orthogonal_projection_raw_power_budget_fails"
                    if port == "through" and min(vectors, refs, early, ref_early) > 0:
                        row["guided_excess_il_db"] = -db(vectors / refs)
                        row["guided_tail_il_db"] = abs(row["guided_excess_il_db"] + db(early / ref_early))
                        row["guided_raw_il_db"] = -db(vectors)
                for scope in SCOPES:
                    if scope + "_power" not in row or not port.startswith("cross_"):
                        continue
                    floor = max(row[scope + "_control"], row[scope + "_tail_delta"])
                    power = row[scope + "_power"]
                    row[scope + "_observed_floor"] = floor
                    row[scope + "_above_floor_db"] = db(power / floor) if floor else None
                    row[scope + "_xt_candidate_db"] = db(power) if floor and power >= 10 * floor else None
                    row[scope + "_conditional_threshold_db"] = db(10 * floor)
                rows.append(row)
    if rows:
        csv_table(ROOT / "02_fullwave_convergence" / "native_port_metrics.csv", rows)
    return rows


def bpm_native(group):
    cases = dict(native_files(group))
    rows = []
    for label, pair in cases.items():
        match = re.fullmatch(r"a([0-9.]+)_g([0-9.]+)_z([0-9.]+)_p([0-9.]+)_pa([0-3])(?:_e(\d+))?_pair", label)
        if not match or label.removesuffix("_pair") + "_control" not in cases:
            continue
        control = cases[label.removesuffix("_pair") + "_control"]
        _, a = monitors(pair)
        _, b = monitors(control)
        angle, g, z, pad = map(float, match.groups()[:4])
        if a.shape[1] != 8 or b.shape[1] != 8 or min(a[0,1], b[0,1]) <= 0:
            raise ValueError(f"Unexpected BeamPROP monitor output in {pair}")
        for scope, thru, cross in (("fund", (1,), (5,)), ("guided", (1,3,4), (5,6,7))):
            with_guide = a[-1, list(thru)].sum() / a[0,1]
            without = b[-1, list(thru)].sum() / b[0,1]
            side = a[-1, list(cross)].sum() / a[0,1]
            floor = b[-1, list(cross)].sum() / b[0,1]
            rows.append(dict(angle_deg=angle, grid_um=g, step_um=z, pad_um=pad,
                             pade_order=int(match[5]), scope=scope, event_id=match[6],
                             through_power=with_guide, through_control=without,
                             raw_il_db=-db(with_guide), excess_il_db=-db(with_guide / without),
                             xt_plus_power=side, xt_plus_control=floor,
                             xt_plus_candidate_db=db(side) if side > 10 * floor else None,
                             integration_window=a[-1,2] / a[0,1], output_z_um=a[-1,0],
                             control_z_um=b[-1,0], pair=pair.relative_to(ROOT).as_posix(),
                             control=control.relative_to(ROOT).as_posix()))
    if rows:
        csv_table(ROOT / group / "native_modal_metrics.csv", rows)
    return rows


def classify(rows, bp):
    prior = table(BASELINE / "phase2_crossing_summary.csv")
    prior_by_angle = {float(x["angle_deg"]): x for x in prior}
    prior_bpm = table(BASELINE / "phase2_beamprop.csv")
    previous = table(BASELINE / "phase2_fullwave.csv")
    sources = []
    for a in ANGLES:
        for scope in SCOPES:
            records = [r for r in bp if r["angle_deg"] == a and r["scope"] == scope]
            comparable = [r for r in records if r["pade_order"] == 2 and r["pad_um"] == 24]
            prev = prior_by_angle.get(a, {})
            b = min(comparable, key=lambda x: (x["grid_um"], x["step_um"])) if comparable else {}
            previous_candidates = [r for r in prior_bpm if float(r["angle_deg"]) == a and
                                   r["scope"] == scope and r["method"] == "wide" and
                                   float(r["step_um"]) == .35 and float(r["pad_um"]) == 24]
            if previous_candidates and (not b or min(float(r["grid_um"]) for r in previous_candidates) < b["grid_um"]):
                past = min(previous_candidates, key=lambda r: float(r["grid_um"]))
                b = dict(excess_il_db=float(past["excess_il_db"]), raw_il_db=float(past["il_db"]),
                         xt_plus_candidate_db=float(past["xt_plus_db"]) if past["xt_plus_db"] else None,
                         xt_plus_control=float(past["xt_plus_control_power"]), pair="phase2:" + past["pair"],
                         grid_um=float(past["grid_um"]))
            if not b and prev.get(f"beamprop_excess_il_{scope}_candidate_db"):
                b = dict(excess_il_db=prev[f"beamprop_excess_il_{scope}_candidate_db"],
                         raw_il_db=prev[f"beamprop_il_{scope}_candidate_db"],
                         xt_plus_candidate_db=prev[f"beamprop_xt_forward_{scope}_candidate_db"],
                         pair=prev["beamprop_reference"])
                if not b["pair"].startswith("phase"):
                    b["pair"] = "phase2:" + b["pair"]
            if b:
                tested = f"bpm_{scope}:tested_spread_within_target" in prev.get("status", "")
                sources.append(dict(angle_deg=a, structure="line_line", solver="BeamPROP legacy geometry", scope=scope,
                                    grid_um=b.get("grid_um"), excess_il_db=b["excess_il_db"],
                                    raw_il_db=b["raw_il_db"], forward_xt_db=b["xt_plus_candidate_db"],
                                    backward_xt_db=None, forward_floor_power=b.get("xt_plus_control"),
                                    il_observed_spread_db=prev.get(f"beamprop_il_{scope}_observed_bound_db"),
                                    xt_observed_spread_db=prev.get(f"beamprop_xt_{scope}_observed_bound_db"),
                                    il_status="legacy_geometry_excluded",
                                    xt_forward_status="legacy_geometry_excluded"
                                        if b["xt_plus_candidate_db"] not in (None, "") else "unresolved",
                                    xt_backward_status="unsupported_forward_solver", source=b["pair"]))
            full = [r for r in rows if r["angle_deg"] == a and r["port"] == "through" and
                    scope + "_excess_il_db" in r]
            # A half-space candidate cannot replace a full-space observation upon mesh alone.
            # Preserve the two families as separate evidence.
            for half in (False, True):
                group = [r for r in full if r["half"] is half]
                if not group:
                    continue
                best = min(group, key=lambda r: (r["grid_um"], bool(r["shift"]), abs(r["pml_um"] - 2),
                                                 -r["stop_time_um"], abs(r["port_distance_um"] - (10 if a == 90 else 12))))
                if min(best["incident_power"],best["control_incident_power"]) < .01:
                    sources.append(dict(angle_deg=a,structure="line_line",
                                        solver="FullWAVE symmetry trial" if half else "FullWAVE",
                                        scope=scope,grid_um=best["grid_um"],
                                        il_status="diagnostic_low_incident_overlap",
                                        xt_forward_status="unresolved_low_incident_overlap",
                                        xt_backward_status="unresolved_low_incident_overlap",source=best["pair"]))
                    continue

                sides = {r["port"]: r for r in rows if r["pair"] == best["pair"] and
                         r["port_distance_um"] == best["port_distance_um"] and r["port"].startswith("cross_")}
                xtkey = scope + "_xt_candidate_db"
                f, back = sides.get("cross_plus", {}), sides.get("cross_minus", {})
                ils = [r[scope + "_excess_il_db"] for r in group]
                candidates = [r[xtkey] for r in rows if r["angle_deg"] == a and r["half"] is half and
                              r["port"] == "cross_plus" and r.get(xtkey) is not None]
                status = "half_domain_candidate" if half else "finite_precision_candidate"
                # Native orthogonal overlaps improve matched guided IL. Absolute
                # guided power still requires the independent E/H validation.
                calibrated = scope == "fund"
                fxt, bxt = (f.get(xtkey),back.get(xtkey)) if calibrated else (None,None)
                xt_status = "unresolved" if calibrated else "unresolved_uncalibrated_modal_power"
                sources.append(dict(angle_deg=a, structure="line_line", solver="FullWAVE symmetry trial" if half else "FullWAVE",
                                    scope=scope, grid_um=best["grid_um"], excess_il_db=best[scope + "_excess_il_db"],
                                    raw_il_db=best[scope + "_raw_il_db"] if calibrated else None, forward_xt_db=fxt,
                                    backward_xt_db=bxt,
                                    forward_floor_power=f.get(scope + "_observed_floor") if calibrated else None,
                                    backward_floor_power=back.get(scope + "_observed_floor") if calibrated else None,
                                    forward_conditional_threshold_db=f.get(scope + "_conditional_threshold_db") if calibrated else None,
                                    backward_conditional_threshold_db=back.get(scope + "_conditional_threshold_db") if calibrated else None,
                                    il_observed_spread_db=max(ils) - min(ils) if len(ils) > 1 else None,
                                    xt_observed_spread_db=max(candidates) - min(candidates) if len(candidates) > 1 else None,
                                    il_status=status, xt_forward_status=status if fxt is not None else xt_status,
                                    xt_backward_status=status if bxt is not None else xt_status, source=best["pair"]))
            if prev.get(f"fullwave_excess_il_{scope}_candidate_db"):
                candidates = [r for r in previous if float(r["angle_deg"]) == a and
                              r["pair"] == prev["fullwave_reference"] and r["port"] == "through"]
                sources.append(dict(angle_deg=a, structure="line_line", solver="FullWAVE Phase2", scope=scope,
                                    grid_um=candidates[0]["grid_um"] if candidates else None,
                                    excess_il_db=prev[f"fullwave_excess_il_{scope}_candidate_db"],
                                    raw_il_db=prev[f"fullwave_il_{scope}_candidate_db"] if scope=="fund" else None,
                                    forward_xt_db=prev[f"fullwave_xt_forward_{scope}_candidate_db"] if scope=="fund" else None,
                                    backward_xt_db=prev[f"fullwave_xt_backward_{scope}_candidate_db"] if scope=="fund" else None,
                                    forward_floor_power=prev.get("fullwave_observed_xt_floor_plus_power") if scope=="fund" else None,
                                    backward_floor_power=prev.get("fullwave_observed_xt_floor_minus_power") if scope=="fund" else None,
                                    il_observed_spread_db=prev.get("fullwave_sampled_il_spread_db") if scope=="fund" else None,
                                    xt_observed_spread_db=prev.get("fullwave_sampled_fund_xt_spread_db") if scope=="fund" else None,
                                    il_status="finite_precision_candidate", xt_forward_status="finite_precision_candidate"
                                    if scope=="fund" and prev[f"fullwave_xt_forward_{scope}_candidate_db"] else "unresolved",
                                    xt_backward_status="finite_precision_candidate"
                                    if scope=="fund" and prev[f"fullwave_xt_backward_{scope}_candidate_db"] else "unresolved",
                                    source="phase2:" + prev["fullwave_reference"]))
            if not any(r["angle_deg"] == a and r["scope"] == scope for r in sources):
                sources.append(dict(angle_deg=a, structure="line_line", solver="",
                                    scope=scope, il_status="unresolved_no_supported_run",
                                    xt_forward_status="unresolved_no_supported_run",
                                    xt_backward_status="unresolved_no_supported_run", source=""))
    return sources


def corrected_bpm_rows(rows):
    result = []
    for angle in sorted({r["angle_deg"] for r in rows}):
        for scope in SCOPES:
            group = [r for r in rows if r["angle_deg"] == angle and r["scope"] == scope]
            baseline = [r for r in group if (r["pade_order"],r["pad_um"],r["step_um"]) == (2,24,.35)]
            if not baseline:
                continue
            best = min(baseline,key=lambda r:r["grid_um"])
            if len(baseline) >= 2:
                il_spread = max(r["excess_il_db"] for r in baseline)-min(r["excess_il_db"] for r in baseline)
            else:
                il_spread = None
            controls = {key for r in group for key, nominal in
                        (("pad_um",24),("step_um",.35)) if r["pade_order"]==2 and r[key]!=nominal}
            points = [r for r in group if r["pade_order"]>=2]
            xts = [r["xt_plus_candidate_db"] for r in points]
            config_il = max(abs(best["excess_il_db"]-r["excess_il_db"]) for r in points)
            xt_spread=(max(xts)-min(xts) if len(xts)>1 and None not in xts else None)
            enough=len(baseline)>=3 and controls=={"pad_um","step_um"} and angle<=30
            il_ok=enough and config_il<=.005
            xt_ok=enough and xt_spread is not None and xt_spread<=1
            xt=best["xt_plus_candidate_db"]
            result.append(dict(angle_deg=angle,structure="line_line",solver="BeamPROP normal core",scope=scope,
                               grid_um=best["grid_um"],excess_il_db=best["excess_il_db"],raw_il_db=best["raw_il_db"],
                               forward_xt_db=xt,backward_xt_db=None,forward_floor_power=best["xt_plus_control"],
                               il_observed_spread_db=il_spread,il_max_sampled_difference_db=config_il,
                               xt_observed_spread_db=xt_spread,sampled_modal_runs=len(group),
                               sampled_grid_count=len(baseline),controls=" ".join(sorted(controls)),
                               il_status="forward_converged_tested_controls" if il_ok else "finite_precision_candidate",
                               xt_forward_status=("forward_converged_tested_controls" if xt_ok else "finite_precision_candidate")
                                    if xt is not None else "unresolved",
                               xt_backward_status="unsupported_forward_solver",source=best["pair"]))
    return result



def geometry(database, curved):
    original = table(BASELINE / "reference_geometry" / "crossings_geometry.csv")
    if len(original) != 1283 or len({(r["route_a"], r["route_b"]) for r in original}) != 1221:
        raise ValueError("Frozen crossing counts changed")
    rows = []
    by_route = defaultdict(list)
    for row in original:
        for side in "ab":
            by_route[row["route_"+side]].append((float(row["s_"+side+"_mm"]),row["event_id"],side))
    neighbor = {}
    for positions in by_route.values():
        positions.sort()
        for i,(s, event_id, side) in enumerate(positions):
            prev = positions[i-1] if i else None
            future = positions[i+1] if i+1<len(positions) else None
            dist = min((abs(n[0]-s) for n in (prev,future) if n is not None),default=None)
            neighbor[event_id,side] = (dist,prev[1] if prev else None,future[1] if future else None)
    frames = ROOT/"06_real_geometry_crossing"/"local_frames.csv"
    local = {r["event_id"]:r for r in table(frames)} if frames.is_file() else {}

    for r in original:
        arc_count = sum(r["primitive_" + x] == "arc" for x in "ab")
        structure = ("line_line", "line_arc", "arc_arc")[arc_count]
        a = float(r["angle_deg"])
        exact = [q for q in curved if q["event_id"] == r["event_id"]]
        nearest = min((q for q in database if q["scope"] == "fund" and q["source"] and
                       q["structure"] == "line_line"), key=lambda q: (q["solver"] == "BeamPROP legacy geometry", abs(q["angle_deg"] - a)))
        c = local.get(r["event_id"], {})
        near_a = neighbor[r["event_id"],"a"]
        near_b = neighbor[r["event_id"],"b"]
        rows.append(dict(r, structure=structure, exact_candidate_source=exact[0]["pair"] if exact else None,
                         tangent_a_x=c.get("tangent_a_x"),tangent_a_y=c.get("tangent_a_y"),
                         tangent_b_x=c.get("tangent_b_x"),tangent_b_y=c.get("tangent_b_y"),
                         nearest_adjacent_event_a_mm=near_a[0],nearest_adjacent_event_b_mm=near_b[0],
                         previous_event_a=near_a[1],next_event_a=near_a[2],
                         previous_event_b=near_b[1],next_event_b=near_b[2],
                         nearest_straight_reference_angle_deg=nearest["angle_deg"],
                         nearest_straight_reference=nearest["source"],
                         angle_difference_deg=abs(a - nearest["angle_deg"]),
                         status="event_centerline_forward_candidate" if exact else "geometry_only_reference_unassigned"))
    csv_table(ROOT / "crossing_geometry_classification.csv", rows)
    write_json(ROOT / "06_real_geometry_crossing" / "geometry_coverage.json",
               dict(counts=Counter(r["structure"] for r in rows),
                    representative_events=sum(bool(r["exact_candidate_source"]) for r in rows),
                    angles_deg=[min(float(r["angle_deg"]) for r in rows), max(float(r["angle_deg"]) for r in rows)]))
    return rows


def main():
    fw = half_native()
    bp = bpm_native("03_beamprop_convergence")
    curved = bpm_native("06_real_geometry_crossing")
    dbrows = classify(fw, bp)
    normal = corrected_bpm_rows(bpm_native("05_crossing_database"))
    dbrows = [r for r in dbrows if r["source"] or not any(n["angle_deg"]==r["angle_deg"] and n["scope"]==r["scope"] for n in normal)]
    dbrows.extend(normal)
    g = geometry(dbrows, curved)
    gbyid = {r["event_id"]:r for r in g}
    for r in curved:
        shape = gbyid[r["event_id"]]["structure"]
        dbrows.append(dict(angle_deg=r["angle_deg"], structure=shape, solver="BeamPROP",
                           event_id=r["event_id"], scope=r["scope"], grid_um=r["grid_um"],
                           excess_il_db=r["excess_il_db"], raw_il_db=r["raw_il_db"],
                           forward_xt_db=r["xt_plus_candidate_db"], forward_floor_power=r["xt_plus_control"],
                           il_status="finite_precision_geometry_candidate",
                           xt_forward_status="finite_precision_geometry_candidate" if r["xt_plus_candidate_db"] is not None else "unresolved",
                           xt_backward_status="unsupported_forward_solver", source=r["pair"]))
    csv_table(ROOT / "crossing_database.csv", dbrows)
    common = {"angle_deg", "structure", "solver", "scope", "grid_um", "source", "event_id"}
    csv_table(ROOT / "crossing_loss_final.csv",
              [{k:v for k,v in r.items() if k in common or k.startswith(("il_", "excess_il_", "raw_il_"))} for r in dbrows])
    csv_table(ROOT / "crossing_crosstalk_final.csv",
              [{k:v for k,v in r.items() if k in common or k.startswith(("xt_", "forward_", "backward_"))} for r in dbrows])
    write_json(ROOT / "05_crossing_database" / "coverage.json",
               dict(angular_slots=len(ANGLES), rows=len(dbrows),
                    loss_statuses=Counter(r["il_status"] for r in dbrows),
                    forward_statuses=Counter(r["xt_forward_status"] for r in dbrows)))


if __name__ == "__main__":
    main()







