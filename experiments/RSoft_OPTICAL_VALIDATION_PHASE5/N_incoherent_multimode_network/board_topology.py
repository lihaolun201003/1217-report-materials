"""Assemble the real 3D station graph. Unresolved event windows are geometric supports."""
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import json
import math
from pathlib import Path
from time import perf_counter

import numpy as np

from multimode_power_transfer import nominal_propagation

OUT = Path(__file__).resolve().parent
PHASE = OUT.parent
SCHEMES = ("G4","variable_radius","G5","G6","G7","512_E1","512_E2","512_E3","512_E4")
L_SCHEMES = frozenset(("G4","variable_radius","G5","G6","G7","512_E4"))
EPS = 2e-8  # mm; comparison margin, not a physical resolution limit
SOURCES = {
    "a": "00_audit/REAL_GEOMETRY_REQUIREMENTS.csv",
    "r": "M_single_channel_budget/board_per_route_loss_v2.csv",
    "o": "M_single_channel_budget/route_component_intervals.csv",
    "l": "L_interlayer_proximity/board_proximity_events.csv",
    "j": "J_real_geometry_crossing/geometry_inventory.csv",
    "b": "L_interlayer_proximity/mapping/board_parallel_mapping.csv",
}
FIELDS = {
    "r": "route_id scenario path_length_3d_mm nominal_plus_A_scoped_subtotal_db B_candidate_subtotal_db complete_budget_db unsupported_reason near_interval_incidence stress_low_increment_db stress_high_increment_db",
    "o": "route_id component_id component start_mm end_mm paired_route pair_event_id grade accounting_model",
    "l": "event_id route_a segment_a route_b segment_b event_class s_a_min_mm s_a_max_mm s_b_min_mm s_b_max_mm s_a_closest_mm s_b_closest_mm signed_angle_deg",
    "j": "event_id a_route_id a_segment a_station_mm a_tangent_native b_route_id b_segment b_station_mm b_tangent_native orientation_b_aligned signed_native_angle_deg",
    "b": "event_id",
    "p": "route_a segment_a record_type s_a_mm s_a_end_mm members",
    "x": "id route_a segment_a s_a_mm route_b segment_b s_b_mm angle_deg direction",
}
FIELDS = {key: fields.split() for key, fields in FIELDS.items()}


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def partition(directory):
    paths = {name: directory / f"{name}.jsonl.gz" for name in SCHEMES}
    temps = {name: path.with_suffix(".tmp") for name, path in paths.items()}
    with ExitStack() as stack:
        outputs = {name: stack.enter_context(gzip.open(path, "wt", encoding="utf-8",
                                                      compresslevel=2))
                   for name, path in temps.items()}
        for tag, path in SOURCES.items():
            for line, row in enumerate(read_rows(PHASE / path), start=2):
                scheme = row["scheme"]
                if scheme not in outputs:
                    continue
                out_tag = tag
                if tag == "a":
                    role = row["record_type"]
                    if role in ("line", "arc", "transition"):
                        out_tag = "p"
                    elif role == "crossing":
                        out_tag = "x"
                    else:
                        continue
                record = [out_tag, line, *(row[k] for k in FIELDS[out_tag])]
                outputs[scheme].write(json.dumps(record, separators=(",", ":")) + "\n")
    for key, target in paths.items():
        temps[key].replace(target)
    return paths


def tangent(primitive, station):
    _, _, kind, start, end, spec = primitive
    offset = min(max(station - float(start), 0), float(end) - float(start))
    if kind == "line":
        x0, y0 = spec["p0"]
        x1, y1 = spec["p1"]
        norm = math.hypot(x1 - x0, y1 - y0)
        return ((x1 - x0) / norm, (y1 - y0) / norm, 0.0)
    if kind == "arc":
        sign = math.copysign(1, spec["sweep"])
        angle = spec["start_angle"] + sign * offset / spec["radius"]
        return (-sign * math.sin(angle), sign * math.cos(angle), 0.0)
    angle = min(offset, spec["length_mm"] - offset) / spec["radius_mm"]
    ux, uy = spec["direction"]
    return (ux * math.cos(angle), uy * math.cos(angle),
            math.copysign(math.sin(angle), spec["dz_mm"]))


def ordered_pair(a, ap, b, bp):
    return tuple(sorted(((int(a), ap), (int(b), bp))))


def build_layout(scheme, source, directory):
    started = perf_counter()
    rosters, primitives, xrows, owners, lrows, jrows, local_b = (
        {}, defaultdict(dict), {}, defaultdict(list), [], {}, set()
    )
    scenario_count = Counter()
    with gzip.open(source, "rt", encoding="utf-8") as stream:
        for line in stream:
            tag, source_line, *raw = json.loads(line)
            if tag == "r":
                r, scenario, length, scoped, candidate, complete, reason, near, low, high = raw
                assert not complete
                scenario_count[int(r)] += 1
                if scenario == "M0_to_M0":
                    rosters[int(r)] = float(length)
            elif tag == "p":
                route, segment, kind, lo, hi, spec = raw
                primitives[int(route)][segment] = (route, segment, kind, lo, hi, json.loads(spec))
            elif tag == "x":
                assert raw[0] not in xrows
                xrows[raw[0]] = source_line, raw[1:]
            elif tag == "o":
                owners[int(raw[0])].append((source_line, raw[1:]))
            elif tag == "l":
                lrows.append((source_line, raw))
            elif tag == "j":
                jrows[raw[0]] = raw[1:]
            else:
                local_b.add(raw[0])
    assert set(rosters) == set(primitives) == set(scenario_count)
    assert set(scenario_count.values()) == {5}
    assert all(r in rosters for r in owners)

    counts = Counter()
    by_pair = defaultdict(list)
    by_route = defaultdict(list)
    records = []
    ocross = {}
    for route, rows in owners.items():
        for line, raw in rows:
            identity, kind, lo, hi, peer, pair, grade, accounting = raw
            if kind == "same_layer_crossing":
                assert (pair, route) not in ocross
                ocross[pair, route] = (line, float(lo), float(hi), grade)
                continue
            ordered = sorted(primitives[route].values(), key=lambda p: float(p[3]))
            mid = (float(lo) + float(hi)) / 2
            raw_primitive = ordered[max(0, bisect_right([float(p[3]) for p in ordered], mid)-1)]
            spec = (route, raw_primitive[1], float(lo), float(hi), mid, line, grade)
            records.append(("M:" + identity, kind, [spec], line, -1, math.nan, 0, False))

    for identity, (line, raw) in xrows.items():
        a, ap, s, b, bp, t, angle, p = raw
        sides = []
        for route, prim, station in ((int(a), ap, float(s)), (int(b), bp, float(t))):
            mline, lo, hi, grade = ocross.pop((identity, route))
            if not lo - EPS <= station <= hi + EPS:
                raise ValueError((scheme, identity, route, lo, station, hi))
            sides.append((route, prim, min(lo, station), max(hi, station), station, mline, grade))
        orient = 0
        if identity in jrows:
            ja, jap, js, jat, jb, jbp, jt, jbt, alignment, signed = jrows[identity]
            assert (ja, jap, jb, jbp) == (a, ap, b, bp)
            assert abs(float(js) - float(s)) < EPS and abs(float(jt) - float(t)) < EPS
            assert np.allclose(tangent(primitives[int(a)][ap], float(s)), json.loads(jat),
                               atol=1e-8, rtol=0)
            assert np.allclose(tangent(primitives[int(b)][bp], float(t)), json.loads(jbt),
                               atol=1e-8, rtol=0)
            angle, orient = signed, int(alignment)
            counts["J_oriented"] += 1
        index = len(records)
        records.append(("A:" + identity, "same_layer_crossing", sides, line, -1, float(angle),
                        orient, True))
        by_pair[ordered_pair(a, ap, b, bp)].append(index)
    assert not ocross

    matched = defaultdict(list)
    near = []
    seen_b = set()
    for line, raw in lrows:
        identity, a, ap, b, bp, kind, alo, ahi, blo, bhi, ca, cb, angle = raw
        sides = [(int(a), ap, float(alo), float(ahi), float(ca), -1, "E"),
                 (int(b), bp, float(blo), float(bhi), float(cb), -1, "E")]
        candidates = []
        if kind == "same_layer_crossing":
            for idx in by_pair[ordered_pair(a, ap, b, bp)]:
                stations = {(s[0], s[1]):s[4] for s in records[idx][2]}
                if all(s[2] - EPS <= stations[s[:2]] <= s[3] + EPS for s in sides):
                    candidates.append(idx)
        if len(candidates) == 1:
            matched[candidates[0]].append(len(near))
        counts["L_total"] += 1
        if identity in local_b:
            seen_b.add(identity)
            counts["L_local_B"] += 1
        near.append((identity, kind, sides, line, candidates, float(angle) if angle else math.nan))

    assert seen_b == local_b
    for i, (identity, kind, sides, line, candidates, angle) in enumerate(near):
        alias = -1
        if len(candidates) == 1:
            integer = candidates[0]
            if matched[integer] == [i]:
                alias = integer
                aid, typ, asides, aline, _, aangle, align, active = records[alias]
                lsides = {s[:2]:s for s in sides}
                merged = [(a, p, min(lo, lsides[a,p][2]), max(hi, lsides[a,p][3]), c, ml, g)
                          for a, p, lo, hi, c, ml, g in asides]
                records[alias] = (aid, typ, merged, aline, line, aangle, align, active)
        if alias >= 0:
            counts["cross_alias"] += 1
        if candidates and alias < 0:
            counts["cross_ambiguous"] += 1
        records.append(("L:" + identity, "near_" + kind, sides, line, alias, angle, 0, alias < 0))

    side_data = []
    for event_index, record in enumerate(records):
        eid, kind, sides, line, ref, angle, alignment, pair_active = record
        if kind == "K_joint_overlay":
            active_support = False
        else:
            active_support = not eid.startswith("L:") or pair_active
        first_side = len(side_data)
        for ordinal, s in enumerate(sides):
            route, segment, lo, hi, station, owner_line, grade = s
            if not (-EPS <= lo <= station + EPS <= hi + 2*EPS <= rosters[route] + 3*EPS):
                raise ValueError((scheme, eid, s, rosters[route]))
            lo, hi = max(0., lo), min(rosters[route], hi)
            ti = tangent(primitives[route][segment], station)
            peer = first_side + 1 - ordinal if len(sides) == 2 else -1
            side_data.append((event_index, route, segment, lo, hi, station, owner_line, grade, ti, peer))
            by_route[route].append((len(side_data)-1, active_support))
        counts[kind] += 1

    route_keys = sorted(rosters)
    offsets, stations, gap_route, low_idx, high_idx, gap_support, gap_line = [0], [], [], [], [], [], []
    side_low = np.empty(len(side_data), dtype=np.int32)
    side_high = np.empty_like(side_low)
    side_center = np.empty_like(side_low)
    side_group = np.full_like(side_low, -1)
    group_size = []
    for route in route_keys:
        ranges = sorted((float(p[3]), float(p[4]), p[2]) for p in primitives[route].values())
        assert abs(ranges[0][0]) < EPS and abs(ranges[-1][1] - rosters[route]) < EPS
        assert all(abs(a[1] - b[0]) < EPS for a,b in zip(ranges, ranges[1:]))
        marks = {0., rosters[route], *(v for r in ranges for v in r[:2])}
        for index, _ in by_route[route]:
            marks.update(side_data[index][3:6])
        # Keep source stations rather than rounding them into neighbors.
        marks = sorted(marks)
        offset = len(stations)
        pos = {value: i for i, value in enumerate(marks)}
        difference = np.zeros(len(marks), dtype=np.int32)
        group_end = -math.inf
        active_ranges = []
        for index, active in by_route[route]:
            _, _, _, lo, hi, center, *_ = side_data[index]
            a, b, c = pos[lo], pos[hi], pos[center]
            side_low[index], side_high[index], side_center[index] = offset+a, offset+b, offset+c
            if active:
                difference[a] += 1
                difference[b] -= 1
                active_ranges.append((lo, hi, index))
        for lo, hi, index in sorted(active_ranges):
            if lo >= group_end - EPS:
                group_size.append(0)
                group_end = -math.inf
            side_group[index] = len(group_size) - 1
            group_size[-1] += 1
            group_end = max(group_end, hi)
        depth = np.cumsum(difference)[:-1]
        bounds = [r[0] for r in ranges]
        gap_route.extend([route] * (len(marks)-1))
        low_idx.extend(range(offset, offset+len(marks)-1))
        high_idx.extend(range(offset+1, offset+len(marks)))
        gap_line.extend(ranges[max(0, bisect_right(bounds, (a+b)/2)-1)][2] == "line"
                        for a,b in zip(marks, marks[1:]))
        gap_support.extend(depth.tolist())
        stations.extend(marks)
        offsets.append(len(stations))
    stations = np.asarray(stations, dtype=np.float64)
    lo, hi = np.asarray(low_idx, dtype=np.int32), np.asarray(high_idx, dtype=np.int32)
    lengths = stations[hi] - stations[lo]
    assert np.all(lengths > 0)
    nominal = nominal_propagation(lengths)
    condition = np.asarray(gap_line, dtype=bool) & (np.asarray(gap_support) == 0) & (scheme in L_SCHEMES)
    assert np.all((nominal > 0) & (nominal <= 1))
    sizes = np.asarray(group_size, dtype=np.int32)
    event_active = np.asarray([r[1] != "K_joint_overlay" and
                               (not r[0].startswith("L:") or r[-1]) for r in records], dtype=bool)
    arrays = {
        "route_id": np.asarray(route_keys, dtype=np.int32),
        "route_length_mm": np.asarray([rosters[r] for r in route_keys]),
        "route_station_offsets": np.asarray(offsets, dtype=np.int32),
        "station_mm": stations,
        "edge_route_id": np.asarray(gap_route, dtype=np.int32),
        "edge_lo": lo, "edge_hi": hi, "edge_length_mm": lengths,
        "edge_nominal_factor": nominal,
        "edge_window_depth": np.asarray(gap_support, dtype=np.int32),
        "edge_primitive_is_line": np.asarray(gap_line, dtype=bool),
        "edge_declared_scalar_model": condition,
        "edge_conditional_scalar_power": np.where(condition, nominal, np.nan),
        "event_id": np.asarray([r[0] for r in records]),
        "event_kind": np.asarray([r[1] for r in records]),
        "event_source_csv_line": np.asarray([r[3] for r in records], dtype=np.int32),
        "event_link": np.asarray([r[4] for r in records], dtype=np.int32),
        "event_angle_deg": np.asarray([r[5] for r in records]),
        "event_J_orientation_b_aligned": np.asarray([r[6] for r in records], dtype=np.int8),
        "event_active_geometric_support": event_active,
        "event_complete_directional_operator": np.zeros(len(records), dtype=bool),
        "side_event": np.asarray([r[0] for r in side_data], dtype=np.int32),
        "side_route": np.asarray([r[1] for r in side_data], dtype=np.int32),
        "side_primitive": np.asarray([r[2] for r in side_data]),
        "side_tangent_plus_at_center": np.asarray([r[8] for r in side_data], dtype=np.float64),
        "side_other": np.asarray([r[9] for r in side_data], dtype=np.int32),
        "side_M_csv_line": np.asarray([r[6] for r in side_data], dtype=np.int32),
        "side_M_grade": np.asarray([r[7] for r in side_data]),
        "side_lo": side_low, "side_hi": side_high, "side_center": side_center,
        "side_overlap_group": side_group, "overlap_group_side_count": sizes,
    }
    counts.update(routes=len(route_keys), edges=len(lo), stations=len(stations),
                  conditional_line_edges=int(condition.sum()), events=len(records),
                  sides=len(side_data), multiwindow_groups=int(np.sum(sizes > 1)),
                  crossing_A=len(xrows), unknown_event_operators=int(event_active.sum()))
    target = directory / (scheme + ".npz")
    temporary = target.with_suffix(".tmp")
    with temporary.open("wb") as stream:
        np.savez_compressed(stream, **arrays)
    temporary.replace(target)
    return {"scheme": scheme, "counts": dict(counts), "seconds": perf_counter()-started}
