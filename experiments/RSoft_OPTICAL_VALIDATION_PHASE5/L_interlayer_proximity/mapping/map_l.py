"""Stage L: admit only finite straight, co-directed pairs matching the scalar cross-section.

scan reads the archived typed route primitives and frozen scalar API. finalize joins
the independently extracted intervals to the certified proximity-event table.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

OUT = Path(__file__).resolve().parent
STAGE = OUT.parent
PHASE = STAGE.parent
EXP = PHASE.parent
A = PHASE / "00_audit"
SCHEMES = ("G4", "variable_radius", "G5", "G6", "G7", "512_E4")
RADIUS_UM = 105.0
EPS_MM = 1e-8
EPS_DIRECTION = 1e-10

sys.path.insert(0, str(EXP / "RSoft_FINAL/api"))
from optical_model import parallel_coupling


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def write_csv(path, rows, fields):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def write_json(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
        return h.hexdigest()


def scan():
    table = A / "REAL_GEOMETRY_REQUIREMENTS.csv"
    by_scheme = defaultdict(list)
    counts = defaultdict(Counter)
    for item in csv_rows(table):
        name, kind = item["scheme"], item["record_type"]
        if name not in SCHEMES or kind not in {"route", "arc", "line", "transition"}:
            continue
        counts[name][kind] += 1
        if kind != "line":
            continue
        if item["z_a_mm"] == "" or item["z_b_mm"] == "":
            counts[name]["lines_missing_z"] += 1
            continue
        assert abs(float(item["z_a_mm"]) - float(item["z_b_mm"])) < EPS_MM
        p = json.loads(item["members"])
        assert p["kind"] == "line"
        by_scheme[name].append((int(item["route_a"]), item["segment_a"],
                                *p["p0"], *p["p1"], float(item["z_a_mm"]),
                                float(item["s_a_mm"]), float(item["length_mm"])))

    field_reductions = STAGE/"fem/scalar"
    axis_candidates = {float(r["center_spacing_um"]): r for r in
                       csv_rows(field_reductions/"scalar_summary.csv")}
    diagonals = []
    for name in ("scalar_additional.csv", "board_displacement_models.csv"):
        for r in csv_rows(field_reductions/name):
            dx, dy = abs(float(r["dx_um"])), abs(float(r["dy_um"]))
            if dx < 1e-5 or dy < 1e-5:
                continue
            if any(abs(float(prev["dx_um"])-dx)<1e-5 and abs(float(prev["dy_um"])-dy)<1e-5 for prev in diagonals):
                continue
            r["model_table"] = name
            diagonals.append(r)
    dual_core = list(csv_rows(STAGE/"parallel_coupling_v2.csv"))
    assert len(diagonals) == 13

    results = []
    for scheme in SCHEMES:
        lines = sorted(by_scheme[scheme])
        ids = np.array([r[0] for r in lines])
        a, b, z, s, length = (np.array(part) for part in (
            [r[2:4] for r in lines], [r[4:6] for r in lines], [r[6] for r in lines],
            [r[7] for r in lines], [r[8] for r in lines]))
        delta = b - a
        assert np.max(np.abs(np.linalg.norm(delta, axis=1) - length)) < EPS_MM
        unit = delta / length[:, None]
        for i in range(len(lines)):
            u = unit[i]
            v = np.array([-u[1], u[0]])
            cross = unit[:, 0] * u[1] - unit[:, 1] * u[0]
            direction_dot = unit[:, 0] * u[0] + unit[:, 1] * u[1]
            # In route-sorted order each unordered distinct-route pair is visited once.
            cand = np.flatnonzero((ids > ids[i]) & (abs(cross) <= EPS_DIRECTION) &
                                  (direction_dot > 0) & (abs(z-z[i])*1000 <= RADIUS_UM + 1e-5))
            pa = a[cand] - a[i]
            pb = b[cand] - a[i]
            offset_start, offset_end = pa @ v, pb @ v
            za = z[cand] - z[i]
            lo = np.maximum(0., pa @ u)
            hi = np.minimum(length[i], pb @ u)
            d_um = np.hypot(offset_start, za) * 1000
            # Match an axial displacement or both components of an independently integrated
            # oblique displacement. Equal radial distances alone do not qualify.
            # Boundary drift is tested at BOTH ends of the finite segment.
            axially_placed = (abs(za) <= EPS_MM) | (abs(offset_start) <= EPS_MM)
            eligible = axially_placed.copy()
            for ref in diagonals:
                eligible |= ((abs(abs(za)*1000 - float(ref["dy_um"])) <= 1e-5) &
                             (abs(abs(offset_start)*1000 - float(ref["dx_um"])) <= 1e-5))
            ok = ((hi - lo > EPS_MM) & (abs(offset_start - offset_end) <= EPS_MM) &
                  (d_um >= 10 - 1e-5) & (d_um <= RADIUS_UM + 1e-5) &
                  eligible)
            for k in np.flatnonzero(ok):
                j = cand[k]
                ell = float(hi[k] - lo[k])
                dist = float(d_um[k])
                dx, dz = abs(float(offset_start[k]))*1000, abs(float(za[k]))*1000
                sample = None
                grade = "B" if dist <= 100 + 1e-5 else "D"
                applicability = "identical_cores_phase_matched_scalar_engineering_estimate" if grade == "B" else "range_extrapolation_beyond_100_um_diagnostic_only"
                if axially_placed[k]:
                    axis = "vertical" if dz > EPS_MM*1000 else "horizontal"
                    model = parallel_coupling(dist, ell)
                    model_name = "FINAL_v1_scalar_fundamental_phase_matched"
                    src = "RSoft_FINAL/optical_database/parallel_coupling.csv"
                    assert model["value"] is not None and model["confidence"] == "B"
                    if axis == "vertical":
                        sample = next((v for d,v in axis_candidates.items() if abs(dist-d)<1e-5), None)
                else:
                    axis = "oblique"
                    candidates = [r for r in diagonals if abs(abs(float(r["dx_um"]))-dx)<=1e-5
                                  and abs(abs(float(r["dy_um"]))-dz)<=1e-5]
                    assert len(candidates) == 1
                    sample = candidates[0]
                    assert sample["scalar_evidence"] == grade
                    if sample["model_table"] == "board_displacement_models.csv":
                        assert int(sample["configuration_count"]) == 4
                    kap = float(sample["scalar_kappa_um_inv"])
                    power = math.sin(kap*ell*1000)**2
                    model = {"value":power,"kappa_um_inv":kap,"interpolated":False,
                             "value_db":10*math.log10(power),"model_envelope_power":None}
                    model_name = "L1_2D_Green_actual_offset_phase_matched"
                    src = "L_interlayer_proximity/fem/scalar/" + sample["model_table"]
                native = next((r for r in dual_core if abs(abs(float(r["dx_um"]))-dx) <= 1e-5
                               and abs(abs(float(r["dy_um"]))-dz) <= 1e-5), {})
                native_grade = native.get("native_grade", "E")
                native_status = native.get("native_status", "no_identical_displacement_native_case")
                sampled_k = None if sample is None else (
                    float(sample["kappa_grid_window_min"]), float(sample["kappa_grid_window_max"]))
                sampled_p = None if sampled_k is None else [math.sin(k*ell*1000)**2 for k in sampled_k]
                # At actual mapped distances and lengths the sampled weak transfer is monotonic.
                if sampled_k is not None:
                    assert sampled_k[1]*ell*1000 < math.pi/2
                start_b = (a[i] + lo[k] * u - a[j]) @ unit[j]
                assert -EPS_MM < start_b and start_b + ell < length[j] + EPS_MM
                assert abs(model["value"] - np.sin(model["kappa_um_inv"] * ell * 1000)**2) < 1e-12
                results.append(dict(
                    scheme=scheme, route_a=int(ids[i]), segment_a=lines[i][1],
                    route_b=int(ids[j]), segment_b=lines[j][1],
                    center_distance_um=dist, edge_gap_um=math.hypot(max(0,dx-7),max(0,dz-7)),
                    spacing_axis=axis,
                    horizontal_offset_um=abs(float(offset_start[k]))*1000,
                    height_difference_um=abs(float(za[k]))*1000,
                    s_a_start_mm=float(s[i]+lo[k]), s_a_end_mm=float(s[i]+hi[k]),
                    s_b_start_mm=float(s[j]+start_b), s_b_end_mm=float(s[j]+start_b+ell),
                    overlap_mm=ell, kappa_um_inv=model["kappa_um_inv"],
                    isolated_pair_power=model["value"], isolated_pair_power_db=model["value_db"],
                    model_stress_power=model["model_envelope_power"], interpolated=int(model["interpolated"]),
                    sampled_scalar_kappa_min=sampled_k[0] if sampled_k else None,
                    sampled_scalar_kappa_max=sampled_k[1] if sampled_k else None,
                    sampled_scalar_power_min=sampled_p[0] if sampled_p else None,
                    sampled_scalar_power_max=sampled_p[1] if sampled_p else None,
                    evidence=grade, applicability=applicability, native_evidence=native_grade,
                    native_status=native_status, model=model_name, coefficient_source=src))

    assert len(results) == len({key(r) for r in results}) and results
    write_csv(OUT/"parallel_intervals.csv", results, list(results[0]))
    stats = {"screen_um": RADIUS_UM, "route_primitive_counts": counts,
             "interval_counts": Counter(r["scheme"] for r in results),
             "hashes": {str(path.relative_to(EXP)): digest(path) for path in (
                 table, EXP/"RSoft_FINAL/optical_database/parallel_coupling.csv",
                 EXP/"RSoft_FINAL/api/optical_model.py", field_reductions/"scalar_additional.csv",
                 field_reductions/"scalar_summary.csv", field_reductions/"board_displacement_models.csv",
                 STAGE/"parallel_coupling_v2.csv")},
             "frozen_source": "FINAL v1 axial scalar 10-100 um, log interpolation; L1 direct 2D Green integral for thirteen oblique offsets. Distances over 100 um are separate D extrapolations."}
    write_json(OUT/"independent_scan.json", stats)


def key(row):
    a = (int(row["route_a"]), row["segment_a"])
    b = (int(row["route_b"]), row["segment_b"])
    return row["scheme"], *sorted([a,b])

def finalize():
    path = STAGE / "board_proximity_events.csv"
    rows = list(csv_rows(OUT/"parallel_intervals.csv"))
    by_pair = {key(r): i for i, r in enumerate(rows)}
    by_segment = defaultdict(list)
    for index, row in enumerate(rows):
        for side in ("a", "b"):
            label = (row["scheme"], int(row["route_"+side]), row["segment_"+side])
            by_segment[label].append((index, float(row["s_"+side+"_start_mm"]),
                                      float(row["s_"+side+"_end_mm"])))
    matches = defaultdict(list)
    neighbours = defaultdict(set)
    classes, mapped_classes = defaultdict(Counter), defaultdict(Counter)
    counts, expected_codirected = Counter(), Counter()
    for event in csv_rows(path):
        scheme = event["scheme"]
        if scheme not in SCHEMES:
            continue
        counts[scheme] += 1
        cls = event["event_class"]
        classes[scheme][cls] += 1
        if cls == "parallel" and float(event["signed_angle_deg"]) < 90:
            expected_codirected[scheme] += 1
        pair = key(event)
        selected = by_pair.get(pair)
        if selected is not None:
            row = rows[selected]
            # Even if a broad screen encloses additional endpoint proximity,
            # association is to the finite longitudinal common interval only.
            assert abs(float(event["center_distance_um"]) - float(row["center_distance_um"])) < .01
            if event.get("overlap_parallel_mm") not in ("", None):
                assert abs(float(event["overlap_parallel_mm"]) - float(row["overlap_mm"])) < 1e-5
            matches[selected].append((event["event_id"],cls))
        for side, other in (("a","b"), ("b","a")):
            label = (scheme, int(event["route_"+side]), event["segment_"+side])
            if label not in by_segment:
                continue
            near_start = event.get("s_"+side+"_min_mm")
            near_end = event.get("s_"+side+"_max_mm")
            if near_start in ("", None) or near_end in ("", None):
                continue
            lo, hi = sorted((float(near_start), float(near_end)))
            third = int(event["route_"+other])
            for index,start,end in by_segment[label]:
                row = rows[index]
                if third in (int(row["route_a"]), int(row["route_b"])):
                    continue
                if min(hi, end) > max(lo, start) + EPS_MM:
                    neighbours[index].add(third)

    failures = [key(rows[i]) for i in range(len(rows)) if len(matches[i]) != 1]
    if failures:
        raise ValueError(f"Independent pair join missing/ambiguous: {len(failures)}; first {failures[:4]}")
    for i,row in enumerate(rows):
        event_id, cls = matches[i][0]
        row["event_id"],row["event_class"] = event_id,cls
        row["third_route_ids_with_interval_overlap"] = "|".join(map(str,sorted(neighbours[i])))
        row["simultaneous_neighbours"] = "third_route_screened" if neighbours[i] else "none_at_screen_radius"
        if row["evidence"] == "B":
            mapped_classes[row["scheme"]][cls] += 1
    candidates = [r for r in rows if r["evidence"] == "B"]
    extrapolations = [r for r in rows if r["evidence"] == "D"]
    assert len(candidates) + len(extrapolations) == len(rows)
    write_csv(OUT/"board_parallel_mapping.csv", candidates, list(rows[0]))
    write_csv(OUT/"board_parallel_extrapolations.csv", extrapolations, list(rows[0]))
    summary = []
    for scheme in SCHEMES:
        subset = [r for r in candidates if r["scheme"] == scheme]
        diagnostics = [r for r in extrapolations if r["scheme"] == scheme]
        assert len(subset)+len(diagnostics) == expected_codirected[scheme]
        present = sum(r["simultaneous_neighbours"]=="third_route_screened" for r in subset)
        N = counts[scheme]
        assert N > 0 and len(subset) <= N
        summary.append(dict(scheme=scheme, geometry_event_denominator=N, conditional_pair_scenarios=len(subset),
            all_codirected_parallel=expected_codirected[scheme],
            beyond_range_D_only=len(diagnostics),
            beyond_range_D_third_route=sum(r["simultaneous_neighbours"]=="third_route_screened" for r in diagnostics),
            axial_final_model=sum(r["spacing_axis"]!="oblique" for r in subset),
            oblique_exact_L1_model=sum(r["spacing_axis"]=="oblique" for r in subset),
            direct_knots=sum(r["interpolated"]=="0" for r in subset),
            log_interpolated=sum(r["interpolated"]=="1" for r in subset),
            conditional_scenario_fraction=len(subset)/N, with_third_route_nearby=present,
            no_third_route_seen=len(subset)-present,
            mapped_sum_power="", qualified_absolute_board_xt_events=0,
            absolute_xt_fraction=0., unmapped_by_parallel_submodel=N-len(subset)))
    write_csv(OUT/"board_optical_coverage.csv", summary, list(summary[0]))
    write_json(OUT/"mapping_verification.json", {
        "source_event_sha256":digest(path), "independent_scan_sha256":digest(OUT/"parallel_intervals.csv"),
        "mapped_event_count":len(candidates), "unique_event_keys":len({(r["scheme"],r["event_id"]) for r in candidates}),
        "all_codirected_parallel":expected_codirected, "extrapolated_D_count":len(extrapolations),
        "B_by_native_grade":Counter(r["native_evidence"] for r in candidates),
        "D_by_native_grade":Counter(r["native_evidence"] for r in extrapolations),
        "geometry_events_by_class":classes,"conditionally_mapped_by_class":mapped_classes,
        "scope":"One unordered primitive event per output. Fundamental, uniform, co-directed, "
                "identical square cores at an axial displacement or one of thirteen explicitly integrated oblique vectors, "
                "positive common length; unit launch, matched beta, no additional guides. "
                "Third-route flags mark finite overlap of geometric screened intervals on either member. "
                "Outputs carry no coherent phase, bidirectional power or measured fabrication variability. "
                "model_stress_power is the frozen stress scenario. The sampled_scalar ranges are the spread of "
                "the L1 source-field mesh/window integrations for the same transverse displacement, "
                "not a rigorous bound or a confidence interval. Beyond 100 um the independent four-field "
                "integrations are D extrapolations excluded from B candidate coverage.",
        "missing_physical_route_set":"512_E0 has no complete metric 3D paths; denominator unavailable",
        "unique_512_choice":"512_E4 equals 512_best by source hash; counted once.",
        "excluded_from_six_primary_designs":["512_E1","512_E2","512_E3"],
        "printed_power_zero_underflow":sum(float(r["isolated_pair_power"])==0 for r in rows)})
    print("Coverage",[(r["scheme"],r["conditional_pair_scenarios"],r["geometry_event_denominator"]) for r in summary])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("scan","finalize","all"), default="all", nargs="?")
    step = parser.parse_args().step
    if step in ("scan","all"):
        scan()
    if step in ("finalize","all"):
        finalize()

