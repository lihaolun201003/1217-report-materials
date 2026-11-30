"""Measure analytical CAD geometry with the snapshot's finite LINE/ARC kernels."""
from collections import Counter, defaultdict
import math

import numpy as np
from shapely import box, STRtree

from experiment_io import ROOT, read_json, write_csv, write_json
from router_adapter import load_geometry
from four_side_1024.geometry import intersections
from four_side_1024.fslw.validate_fslw import _exact_distance

CONTACT_MM = 1e-7
MERGE_MM = 1e-5
TANGENT_DEG = math.degrees(1e-6)
G1_DEG = 1e-4
# One modal observed end-port pitch, used only as a screening distance.
SCREEN_MM = 0.3


def stats(values):
    values = list(values)
    if not values:
        return dict(count=0, min=None, mean=None, median=None, p95=None, max=None)
    return dict(count=len(values), min=min(values), mean=float(np.mean(values)),
                median=float(np.median(values)), p95=float(np.percentile(values, 95)),
                max=max(values))


def angle(a, b, acute=False):
    dot = a[0] * b[0] + a[1] * b[1]
    cross = a[0] * b[1] - a[1] * b[0]
    return math.degrees(math.atan2(abs(cross), abs(dot) if acute else dot))


def outline_split(prepared, bounds):
    xmin, ymin, xmax, ymax = bounds
    corners = [(xmin, ymin), (xmax, ymin), (xmax, ymax), (xmin, ymax)]
    edges = [dict(kind="line", p0=a, p1=b)
             for a, b in zip(corners, corners[1:] + corners[:1])]
    pieces = Counter()
    outside = []
    for prim, offset in zip(prepared.prims, prepared.offsets):
        cuts = [0.0, 1.0]
        for edge in edges:
            points, _ = intersections(prim.raw, edge)
            cuts.extend(prim.parameter(p) for p in points)
        cuts = sorted(set(cuts))
        for lo, hi in zip(cuts, cuts[1:]):
            x, y = prim.point((lo + hi) / 2)
            distance = (hi - lo) * prim.length
            if xmin - CONTACT_MM <= x <= xmax + CONTACT_MM and ymin - CONTACT_MM <= y <= ymax + CONTACT_MM:
                pieces["inside"] += distance
            else:
                s0, s1 = offset + prim.length * lo, offset + prim.length * hi
                if outside and s0 - outside[-1][1] < CONTACT_MM:
                    outside[-1] = (outside[-1][0], s1)
                else:
                    outside.append((s0, s1))
    for lo, hi in outside:
        if lo < CONTACT_MM and hi < prepared.length - CONTACT_MM:
            pieces["entry"] += hi - lo
        elif hi > prepared.length - CONTACT_MM and lo > CONTACT_MM:
            pieces["exit"] += hi - lo
        else:
            pieces["other_exterior"] += hi - lo
    return pieces


def contact_type(first, second, arclength_a, arclength_b, ta, tb):
    if (min(arclength_a, first.length - arclength_a,
            arclength_b, second.length - arclength_b) <= MERGE_MM):
        return "endpoint_touch", angle(ta, tb, acute=True)
    # Use the directions on both sides of each path at the contact. At a CAD
    # corner, non-alternating rays can meet at a point without crossing.
    def rays(route, arclength):
        for i, prim in enumerate(route.prims):
            begin = route.offsets[i]
            end = begin + prim.length
            if abs(arclength - end) <= MERGE_MM and i + 1 < len(route.prims):
                before, after = prim.tangent(1), route.prims[i + 1].tangent(0)
                return [(-before[0], -before[1]), after]
            if arclength <= end:
                tangent = prim.tangent(min(1, max(0, (arclength - begin) / prim.length)))
                return [(-tangent[0], -tangent[1]), tangent]
        raise ValueError("contact arclength beyond route")

    ray_a, ray_b = rays(first, arclength_a), rays(second, arclength_b)
    ranked = sorted((math.atan2(v[1], v[0]), label)
                    for label, values in enumerate((ray_a, ray_b)) for v in values)
    parallel = min(angle(a, b) for a in ray_a for b in ray_b) <= TANGENT_DEG
    if parallel:
        return "tangency", angle(ta, tb, acute=True)
    if any(ranked[i][1] == ranked[i - 1][1] for i in range(4)):
        return "corner_touch", angle(ta, tb, acute=True)
    kink = any(angle((-a[0][0], -a[0][1]), a[1]) > G1_DEG for a in (ray_a, ray_b))
    return "crossing", None if kink else angle(ta, tb, acute=True)


def spatial_analysis(selected, prepared, scope, projected=False):
    items = [(rid, i, prim) for rid in selected for i, prim in enumerate(prepared[rid].prims)]
    pad = CONTACT_MM if projected else SCREEN_MM + CONTACT_MM
    boxes = [box(*prim.bbox) for _, _, prim in items]
    envelopes = [box(a-pad, b-pad, c+pad, d+pad)
                 for _, _, prim in items for a, b, c, d in [prim.bbox]]
    hits = STRtree(boxes).query(envelopes)
    contacts, overlaps, distances = defaultdict(list), [], {}
    for left, right in zip(*hits):
        if left >= right:
            continue
        ra, ia, pa = items[left]
        rb, ib, pb = items[right]
        if projected and selected[ra] == selected[rb]:
            continue
        pair = (ra, rb)
        a, b, c, d = pa.bbox
        e, f, g, h = pb.bbox
        dx, dy = max(a-g, e-c, 0), max(b-h, f-d, 0)
        if dx <= CONTACT_MM and dy <= CONTACT_MM:
            points, overlap = intersections(pa.raw, pb.raw)
        else:
            points, overlap = [], False
        if overlap:
            overlaps.append(dict(scope=scope, route_a=ra, route_b=rb, segment_a=ia,
                                 segment_b=ib, class_name="overlap", x_mm=float(points[0][0]) if points else None,
                                 y_mm=float(points[0][1]) if points else None, angle_deg=None,
                                 s_a_mm=None, s_b_mm=None))
        for point in ([] if overlap else points):
            ta, tb = pa.parameter(point), pb.parameter(point)
            sa = prepared[ra].offsets[ia] + ta * pa.length
            sb = prepared[rb].offsets[ib] + tb * pb.length
            if ra == rb and abs(sa - sb) < MERGE_MM:
                continue
            xy = tuple(map(float, point))
            if any(abs(sa - old[0]) < MERGE_MM and abs(sb - old[1]) < MERGE_MM
                   and math.dist(xy, old[2]) < MERGE_MM for old in contacts[pair]):
                continue
            kind, theta = contact_type(prepared[ra], prepared[rb], sa, sb, pa.tangent(ta), pb.tangent(tb))
            contacts[pair].append((sa, sb, xy, kind, theta, ia, ib))
        if (projected or ra == rb or overlap or points
                or math.hypot(dx, dy) >= distances.get(pair, SCREEN_MM + CONTACT_MM)):
            continue
        distance = _exact_distance(pa, pb, bbox_disjoint=(dx > 0 or dy > 0))
        if distance < distances.get(pair, SCREEN_MM + CONTACT_MM):
            distances[pair] = distance

    events = list(overlaps)
    for (ra, rb), rows in sorted(contacts.items()):
        for sa, sb, xy, kind, theta, ia, ib in sorted(rows):
            events.append(dict(scope=scope, route_a=ra, route_b=rb, segment_a=ia,
                               segment_b=ib, class_name=kind, x_mm=xy[0], y_mm=xy[1],
                               angle_deg=theta, s_a_mm=sa, s_b_mm=sb))
    contact_pairs = {(row["route_a"], row["route_b"]) for row in events}
    proximity = [dict(scope=scope, route_a=ra, route_b=rb, min_centerline_mm=dist,
                      class_name="unclassified_zero" if dist <= CONTACT_MM else "near_disjoint")
                 for (ra, rb), dist in sorted(distances.items())
                 if (ra, rb) not in contact_pairs and dist < SCREEN_MM - CONTACT_MM]
    return events, proximity


def main():
    files = read_json(ROOT / "extraction_evidence.json")["files"]
    routes = read_json(ROOT / "real_512_original_geometry.json")["routes"]
    prepared = load_geometry()
    cad_indices = {r["route_id"]: [p["cad_segment_index"] for p in r["primitives"]
                                   if p["p0"] != p["p1"]] for r in routes}
    by_layer = {f["source_layer"]: {r["route_id"]: r["source_layer"] for r in routes
                                   if r["source_layer"] == f["source_layer"]} for f in files}
    all_events, same_layer, near = [], [], []
    for layer, selected in by_layer.items():
        contacts, gaps = spatial_analysis(selected, prepared, f"layer{layer}")
        same_layer += contacts
        near += gaps
    projections, _ = spatial_analysis(by_layer[1] | by_layer[2], prepared,
                                      "cross_layer_xy_projection", projected=True)
    all_events.extend(same_layer + projections)
    for event in all_events:
        for role in ("a", "b"):
            event[f"segment_{role}"] = cad_indices[event[f"route_{role}"]][event[f"segment_{role}"]]
    counts = defaultdict(Counter)
    for event in same_layer:
        left, right = event["route_a"], event["route_b"]
        kind = event["class_name"]
        counts[left][kind if left != right else "self_" + kind] += 1
        if left != right:
            counts[right][kind] += 1
    for pair in near:
        for rid in (pair["route_a"], pair["route_b"]):
            counts[rid]["near_disjoint"] += pair["class_name"] == "near_disjoint"

    radii, turns, joints, per_route, ports = [], [], [], [], defaultdict(list)
    for route in routes:
        rid, layer = route["route_id"], route["source_layer"]
        chain = prepared[rid]
        bounds = files[layer-1]["board_engineering_bounds_mm"]
        lengths = outline_split(chain, bounds)
        maximum_gap, maximum_kink = 0.0, 0.0
        kink_count = 0
        for i, (a, b) in enumerate(zip(chain.prims, chain.prims[1:]), 1):
            gap = math.dist(a.p1, b.p0)
            delta = angle(a.tangent(1), b.tangent(0))
            maximum_gap, maximum_kink = max(maximum_gap, gap), max(maximum_kink, delta)
            if delta > G1_DEG:
                kink_count += 1
                joints.append(dict(route_id=rid, source_layer=layer, vertex_index=cad_indices[rid][i],
                                   x_mm=a.p1[0], y_mm=a.p1[1], g0_mm=gap, tangent_jump_deg=delta))
        arc_count = 0
        for p in chain.prims:
            if p.kind == "arc":
                arc_count += 1
                radii.append((layer, p.radius))
                turns.append((layer, math.degrees(p.sweep)))
        structure = "line_arc" if arc_count else "straight" if len(chain.prims) == 1 else "line_only_polyline"
        per_route.append(dict(route_id=rid, source_layer=layer, handle=route["handle"],
                              length_mm=chain.length, inside_mm=lengths["inside"],
                              entry_mm=lengths["entry"], exit_mm=lengths["exit"],
                              other_exterior_mm=lengths["other_exterior"],
                              split_residual_mm=chain.length - math.fsum(lengths.values()),
                              structure=structure, line_count=len(chain.prims)-arc_count,
                              zero_length_cad_lines=len(route["zero_length_segment_indices"]),
                              arc_count=arc_count, junction_count=len(chain.prims)-1,
                              max_g0_gap_mm=maximum_gap, g1_jump_count=kink_count,
                              max_tangent_jump_deg=maximum_kink,
                              **{key: counts[rid][key] for key in ("crossing", "tangency",
                                   "endpoint_touch", "corner_touch", "overlap", "near_disjoint",
                                   "self_crossing", "self_overlap", "self_tangency", "self_corner_touch",
                                   "self_endpoint_touch")}))
        for end, side in [("start", "start_side"), ("end", "end_side")]:
            ports[layer, route[side]].append(route[f"{end}_xy"])

    def summarize(group, contacts, proximity, layer=None):
        events = [e for e in contacts if e["route_a"] != e["route_b"]]
        cross = [e for e in events if e["class_name"] == "crossing"]
        cross_angles = [e["angle_deg"] for e in cross if e["angle_deg"] is not None]
        structures = Counter(row["structure"] for row in group)
        radius_values = [v for source, v in radii if layer is None or layer == source]
        turn_values = [v for source, v in turns if layer is None or layer == source]
        return dict(routes=len(group), total_mm=math.fsum(row["length_mm"] for row in group),
            **{name: math.fsum(row[name] for row in group) for name in
               ("inside_mm", "entry_mm", "exit_mm", "other_exterior_mm")},
            max_abs_split_residual_mm=max(abs(row["split_residual_mm"]) for row in group),
            lengths_mm=stats(row["length_mm"] for row in group),
            inter_route_contacts=dict(Counter(row["class_name"] for row in events)),
            inter_route_unique_pairs={key: len({(r["route_a"], r["route_b"]) for r in events
                if r["class_name"] == key}) for key in ("crossing", "tangency", "endpoint_touch", "corner_touch", "overlap")},
            crossings_per_route=stats(row["crossing"] for row in group),
            crossing_angles_deg=stats(cross_angles), crossings_at_kink_without_angle=len(cross)-len(cross_angles),
            crossing_angle_bins_deg={f"{lo}-{hi}": sum(lo <= v < hi or hi == 90 == v for v in cross_angles)
                                    for lo, hi in zip([0, 15, 30, 45, 60, 75], [15, 30, 45, 60, 75, 90])},
            self_contacts=dict(Counter(row["class_name"] for row in contacts if row["route_a"] == row["route_b"])),
            near_disjoint_pairs=sum(e["class_name"] == "near_disjoint" for e in proximity),
            near_disjoint_centerline_mm=stats(e["min_centerline_mm"] for e in proximity if e["class_name"] == "near_disjoint"),
            zero_distance_without_classified_contact=sum(e["class_name"] == "unclassified_zero" for e in proximity),
            radius_mm=stats(radius_values), radius_histogram_mm=dict(Counter(round(v, 6) for v in radius_values)),
            absolute_arc_turn_deg=stats(abs(v) for v in turn_values),
            signed_turn_histogram_deg=dict(Counter(round(v, 6) for v in turn_values)),
            g1_junctions=sum(r["junction_count"] for r in group),
            g1_jumps=sum(r["g1_jump_count"] for r in group),
            zero_length_cad_lines=sum(r["zero_length_cad_lines"] for r in group),
            routes_with_g1_jumps=sum(bool(r["g1_jump_count"]) for r in group),
            max_g0_gap_mm=max(row["max_g0_gap_mm"] for row in group),
            max_tangent_jump_deg=max(row["max_tangent_jump_deg"] for row in group),
            structure_count=dict(structures),
            count_by_arcs_per_route=dict(sorted(Counter(row["arc_count"] for row in group).items())),
            structure_fraction={k: v / len(group) for k, v in structures.items()})

    banking = {}
    for (layer, side), coordinates in ports.items():
        ys = sorted(y for _, y in coordinates)
        banking[f"L{layer}_{side}"] = dict(count=len(ys), x_mm=stats(x for x, _ in coordinates),
            y_mm=stats(ys), adjacent_delta_y_mm=stats(b-a for a, b in zip(ys, ys[1:])),
            adjacent_delta_y_histogram_mm=dict(Counter(round(b-a, 6) for a, b in zip(ys, ys[1:]))))
    result = dict(units="mm", g1_tolerance_deg=G1_DEG, contact_dedup_mm=MERGE_MM,
        near_disjoint_threshold_mm=SCREEN_MM, process_verdict=None, optical_loss=None,
        contours={f'L{file["source_layer"]}': file["board_engineering_bounds_mm"] for file in files},
        port_banks=banking,
        overall_same_layer=summarize(per_route, same_layer, near),
        by_layer={f"L{layer}": summarize([r for r in per_route if r["source_layer"] == layer],
                [e for e in same_layer if e["scope"] == f"layer{layer}"],
                [e for e in near if e["scope"] == f"layer{layer}"], layer) for layer in by_layer},
        inter_layer_projection_only=dict(contacts=dict(Counter(e["class_name"] for e in projections)),
            unique_crossing_pairs=len({(r["route_a"], r["route_b"]) for r in projections
                                       if r["class_name"] == "crossing"})))
    write_json(ROOT / "baseline_metrics.json", result)
    write_csv(ROOT / "baseline_per_route.csv", per_route)
    write_csv(ROOT / "baseline_contacts.csv", all_events,
              ["scope", "route_a", "route_b", "segment_a", "segment_b", "class_name",
               "x_mm", "y_mm", "angle_deg", "s_a_mm", "s_b_mm"])
    write_csv(ROOT / "baseline_spacing.csv", near,
              ["scope", "route_a", "route_b", "min_centerline_mm", "class_name"])
    write_csv(ROOT / "baseline_tangent_jumps.csv", joints,
              ["route_id", "source_layer", "vertex_index", "x_mm", "y_mm", "g0_mm", "tangent_jump_deg"])


if __name__ == "__main__":
    main()
