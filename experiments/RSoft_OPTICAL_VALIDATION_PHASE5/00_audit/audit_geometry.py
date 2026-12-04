"""Phase 5 Task A: reconstruct route geometry without invoking an optical solver."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from shapely import LineString, Point, STRtree, box

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
EXP = ROOT / "experiments"
PHASE3 = EXP / "RSoft_OPTICAL_VALIDATION_PHASE3"
PHASE4 = EXP / "RSoft_OPTICAL_VALIDATION_PHASE4"
FINAL = EXP / "RSoft_FINAL"
sys.path.insert(0, str(PHASE4 / "scripts"))
from analytic_geometry import bounds, intersections, length

THRESHOLD = 0.080
SAGITTA = 0.00025
EPS = 1e-8
FIELDS = """scheme record_type route_a route_b id segment_a segment_b s_a_mm s_a_end_mm
s_b_mm s_b_end_mm x_mm y_mm z_a_mm z_b_mm length_mm radius_mm signed_angle_deg
angle_deg kappa_a_mm_inv kappa_b_mm_inv height_um transition_count spacing_mm
spacing_start_mm previous_b_mm min_separation_um structure direction members
source coverage""".split()


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def sources():
    parent = ROOT.parent / "work" / "1130-report-materials"
    for record in read_csv(PHASE3 / "09_scheme_comparison/frozen_geometry_evidence.csv"):
        name = record["scheme"]
        path = {
            "G4": EXP / "variable_bend_radius_1024/00_baseline_frozen/routes_l3d.json",
            "variable_radius": ROOT / record["routes_source"],
        }.get(name, parent / record["routes_source"])
        yield name, path, record["routes_sha256"]
    migration = ROOT / "REAL512_TOPOLOGY_MIGRATION_20H_R15"
    for path in sorted(migration.glob("03_experiments/*/routes_l3d.json")):
        yield "512_" + path.parent.name.split("_", 1)[0], path, None
    yield "512_best", migration / "04_best_valid/routes_l3d.json", None


def tangent(p, end=False):
    if p["kind"] == "line":
        delta = np.subtract(p["p1"], p["p0"])
        return delta / np.linalg.norm(delta)
    phi = p["start_angle"] + (p["sweep"] if end else 0)
    return math.copysign(1, p["sweep"]) * np.array([-math.sin(phi), math.cos(phi)])


def kappa(p):
    return math.copysign(1, p["sweep"]) / p["radius"] if p["kind"] == "arc" else 0.0


def foot(item, point):
    _, _, start, ell, _, p = item
    if p["kind"] == "line":
        return start + float((point - p["p0"]) @ tangent(p)), tangent(p)
    phi = math.atan2(*(point - p["center"])[::-1])
    sense = math.copysign(1, p["sweep"])
    delta = ((phi - p["start_angle"]) * sense) % (2 * math.pi)
    if delta > 2 * math.pi - EPS:
        delta = 0
    return start + min(ell, delta * p["radius"]), sense * np.array([-math.sin(phi), math.cos(phi)])


def primitives(route, emit, transitions):
    rid = int(route["route_id"])
    entries, group = [], []
    previous, last_transition = None, None
    s = 0.0
    count = 0
    for part_index, part in enumerate(route["parts"]):
        shapes = part["primitives"] if part["kind"] == "flat" else [part]
        for idx, p in enumerate(shapes):
            kind = p["kind"]
            seg = f"{part_index}:{idx}"
            ell = 2 * p["radius_mm"] * abs(p["theta_rad"]) if kind == "transition" else length([p])
            if ell <= EPS:
                continue
            za = part["z_mm"] if kind != "transition" else p["z0"]
            zb = za if kind != "transition" else p["z1"]
            emit(kind, rid, segment_a=seg, s_a_mm=s, s_a_end_mm=s + ell, z_a_mm=za, z_b_mm=zb,
                 length_mm=ell, radius_mm=p.get("radius", p.get("radius_mm")),
                 signed_angle_deg=math.degrees(p["sweep"]) if kind == "arc" else None,
                 height_um=(zb - za) * 1000 if kind == "transition" else None,
                 spacing_mm=s - last_transition[1] if kind == "transition" and last_transition else None,
                 spacing_start_mm=s - last_transition[0] if kind == "transition" and last_transition else None,
                 structure=part.get("tag"), members=json.dumps(p, separators=(",", ":")))
            if kind == "transition":
                count += 1
                last_transition = s, s + ell
                transitions.append((rid, seg, s, ell, za, zb, p))
                midpoint_kappa = math.copysign(1, zb - za) / p['radius_mm']
                emit('transition_midpoint_joint', rid, segment_a=seg, s_a_mm=s + ell / 2,
                     z_a_mm=(za + zb) / 2, kappa_a_mm_inv=midpoint_kappa,
                     kappa_b_mm_inv=-midpoint_kappa, structure='vertical_plane')
            else:
                entries.append((rid, seg, s, ell, za, p))

            current = (seg, kind, kappa(p) if kind != "transition" else 0., za)
            if previous:
                prev_seg, prev_kind, prev_k, _ = previous
                if kind == "transition" or prev_kind == "transition" or abs(prev_k - current[2]) > EPS:
                    emit("curvature_joint", rid, segment_a=prev_seg, segment_b=seg, s_a_mm=s,
                         z_a_mm=za, kappa_a_mm_inv=prev_k if prev_kind != "transition" else None,
                         kappa_b_mm_inv=current[2] if kind != "transition" else None,
                         structure=f"{prev_kind}_{kind}")
            previous = current
            if kind != "arc" or (group and abs(group[-1][3] - za) > EPS):
                flush_group(group, rid, emit)
                group.clear()
            if kind == "arc":
                group.append((seg, s, s + ell, za, p["radius"], math.degrees(p["sweep"])))
            s += ell
    flush_group(group, rid, emit)
    expected = route.get("length_mm")
    delta = abs(s - expected) if expected is not None else None
    emit("route", rid, length_mm=s, transition_count=count, s_a_mm=0, s_a_end_mm=s,
         coverage="typed_centerline")
    return entries, delta


def flush_group(group, rid, emit):
    if not group:
        return
    first, last = group[0], group[-1]
    kind = "single_arc" if len(group) == 1 else "compound_arc"
    emit(kind, rid, segment_a=first[0], segment_b=last[0], s_a_mm=first[1],
         s_a_end_mm=last[2], length_mm=last[2] - first[1], z_a_mm=first[3],
         radius_mm=first[4] if len(group) == 1 else None,
         signed_angle_deg=first[5] if len(group) == 1 else None,
         members=json.dumps([[p[0], p[4], p[5]] for p in group], separators=(",", ":")))


def crossing_items(flat, frozen_path):
    candidates, overlap = {}, 0
    shapes = [box(*bounds(p, 2e-7)) for *_, p in flat]
    for i, j in STRtree(shapes).query(shapes).T:
        if i >= j or flat[i][0] == flat[j][0]:
            continue
        a, b = sorted((flat[i], flat[j]), key=lambda row: (row[0], row[2]))
        dz = abs(a[4] - b[4])
        if dz > THRESHOLD + EPS:
            continue
        points, coincident = intersections(a[5], b[5])
        if coincident:
            overlap += 1
            continue
        for q in points:
            sa, ta = foot(a, q)
            sb, tb = foot(b, q)
            dot = float(np.clip(ta @ tb, -1, 1))
            angle = math.degrees(math.acos(abs(dot)))
            if angle <= 1e-5:
                continue
            key = a[0], b[0], round(a[4], 7), round(b[4], 7), round(float(q[0]), 6), round(float(q[1]), 6)
            candidates[key] = dict(route_a=a[0], route_b=b[0], segment_a=a[1], segment_b=b[1],
                                   s_a_mm=sa, s_b_mm=sb, x_mm=float(q[0]), y_mm=float(q[1]),
                                   z_a_mm=a[4], z_b_mm=b[4], angle_deg=angle,
                                   kappa_a_mm_inv=kappa(a[5]), kappa_b_mm_inv=kappa(b[5]),
                                   structure="_".join(sorted((a[5]["kind"], b[5]["kind"]), reverse=True)),
                                   direction="P4" if dot < 0 else "P3")
    local_events = sorted(candidates.values(), key=lambda r: (r["route_a"], r["route_b"], r["s_a_mm"], r["s_b_mm"]))
    reference = read_csv(frozen_path) if frozen_path.is_file() else []
    frozen_by_pair = defaultdict(list)
    for record in reference:
        frozen_by_pair[int(record["route_a"]), int(record["route_b"])].append(record)
    per_route = defaultdict(list)
    hit = set()
    for idx, r in enumerate(local_events, 1):
        r["record_type"] = "crossing" if abs(r["z_a_mm"] - r["z_b_mm"]) <= EPS else "projected_crossing"
        r["id"] = f"derived-{idx}"
        if r["record_type"] == "crossing":
            for record in frozen_by_pair[r["route_a"], r["route_b"]]:
                separation = math.hypot(r["x_mm"] - float(record["x_mm"]), r["y_mm"] - float(record["y_mm"]))
                if separation < 1e-5 and abs(r["z_a_mm"] - float(record["z_mm"])) < EPS:
                    r["id"] = record["event_id"]
                    hit.add(r["id"])
                    break
            per_route[r["route_a"]].append((r["s_a_mm"], idx, "spacing_mm"))
            per_route[r["route_b"]].append((r["s_b_mm"], idx, "previous_b_mm"))
    for events in per_route.values():
        events.sort()
        for ((s_prev, _, _), (s, idx, field)) in zip(events, events[1:]):
            local_events[idx - 1][field] = s - s_prev
    return local_events, len(reference), len(hit), overlap


def as_polyline(item):
    *_, p = item
    if p["kind"] == "line":
        return LineString([p["p0"], p["p1"]])
    step = 2 * math.acos(1 - SAGITTA / p["radius"])
    n = max(1, math.ceil(abs(p["sweep"]) / step))
    angles = p["start_angle"] + p["sweep"] * np.linspace(0, 1, n + 1)
    return LineString(np.asarray(p["center"]) + p["radius"] * np.column_stack([np.cos(angles), np.sin(angles)]))


def spans(geometry):
    if geometry.geom_type == "LineString" and not geometry.is_empty:
        yield geometry
    elif hasattr(geometry, "geoms"):
        for child in geometry.geoms:
            yield from spans(child)


def neighbour_items(flat):
    """Screen nonzero proximity spans, including curved flat primitives."""
    lines = [as_polyline(item) for item in flat]
    tree = STRtree(lines)
    for i, j in tree.query(lines, predicate="dwithin", distance=THRESHOLD + 2 * SAGITTA).T:
        if i >= j or flat[i][0] == flat[j][0]:
            continue
        if flat[i][0] > flat[j][0]:
            i, j = j, i
        a, b = flat[i], flat[j]
        dz = abs(a[4] - b[4])
        if dz >= THRESHOLD:
            continue
        ga, gb = lines[i], lines[j]
        xy_limit = math.sqrt(THRESHOLD ** 2 - dz ** 2) + 2 * SAGITTA
        if ga.distance(gb) > xy_limit:
            continue
        for span in spans(ga.intersection(gb.buffer(xy_limit, quad_segs=16))):
            if span.length <= 0.001:
                continue
            points = [span.interpolate(0), span.interpolate(span.length)]
            sa = sorted(a[2] + ga.project(q) / ga.length * a[3] for q in points)
            sb = sorted(b[2] + gb.project(q) / gb.length * b[3] for q in points)
            # Include internal projection extrema where a bends back relative to b.
            projected = [b[2] + gb.project(Point(xy)) / gb.length * b[3] for xy in span.coords]
            sb = min(sb[0], *projected), max(sb[1], *projected)
            yield dict(record_type="same_layer_near" if dz < EPS else "interlayer_near",
                       route_a=a[0], route_b=b[0], segment_a=a[1], segment_b=b[1],
                       s_a_mm=sa[0], s_a_end_mm=sa[1], s_b_mm=sb[0], s_b_end_mm=sb[1],
                       z_a_mm=a[4], z_b_mm=b[4], length_mm=sa[1] - sa[0],
                       min_separation_um=1000 * math.hypot(dz, span.distance(gb)),
                       structure=f"{a[5]['kind']}_{b[5]['kind']}", coverage="flat_polyline_screen")



def transition_markers(entry):
    """Exact circular double-arc vertices at <=40 micrometres of path pitch."""
    _, _, _, ell, z0, _z1, p = entry
    count = max(1, math.ceil(ell / 2 / 0.04))
    theta = np.linspace(0, abs(p["theta_rad"]), count + 1)
    radius = p["radius_mm"]
    run = radius * np.sin(theta)
    lift = 2 * radius * np.sin(theta / 2) ** 2
    full = abs(p["theta_rad"])
    x = np.r_[run, 2 * radius * math.sin(full) - run[-2::-1]]
    h = np.r_[lift, 4 * radius * math.sin(full / 2) ** 2 - lift[-2::-1]]
    direction = np.asarray(p["direction"])
    xy = np.asarray(p["start"]) + x[:, None] * direction
    return np.column_stack([xy, z0 + math.copysign(1, p["z1"] - z0) * h])


def transition_neighbours(flat, transitions):
    """Determine candidate nonzero 3D proximity spans involving a lift."""
    from scipy.spatial import cKDTree
    from shapely import distance, line_locate_point, points

    if not transitions:
        return
    targets = [as_polyline(f) for f in flat] + [LineString([p["start"], p["end"]]) for *_, p in transitions]
    transition_xy = targets[len(flat):]
    tree = STRtree(targets)
    markers = [transition_markers(value) for value in transitions]
    for i, j in tree.query(transition_xy, predicate="dwithin", distance=THRESHOLD + 0.04).T:
        a = transitions[i]
        both = j >= len(flat)
        if both and j - len(flat) <= i:
            continue
        b = transitions[j - len(flat)] if both else flat[j]
        if a[0] == b[0]:
            continue
        za = sorted(a[4:6])
        zb = sorted(b[4:6]) if both else [b[4], b[4]]
        if max(za[0] - zb[1], zb[0] - za[1]) > THRESHOLD + 0.04:
            continue
        pa = markers[i]
        if both:
            pb = markers[j - len(flat)]
            dd, jj = cKDTree(pb).query(pa)
            b_param = jj * b[3] / (len(pb) - 1)
        else:
            q = points(pa[:, :2])
            dd = np.hypot(distance(targets[j], q), pa[:, 2] - b[4])
            b_param = line_locate_point(targets[j], q, normalized=True) * b[3]
        # 40 um samples can omit a threshold-grazing interval. The expanded
        # candidate set admits sample error in both paths, with no optical inference.
        detected = np.flatnonzero(dd <= THRESHOLD + (0.04 if both else 0.02025))
        groups = np.split(detected, np.flatnonzero(np.diff(detected) > 1) + 1)
        for group in groups:
            if len(group) < 2:
                continue
            ai, aj = a[2] + group[[0, -1]] * a[3] / (len(pa) - 1)
            bi, bj = b[2] + b_param[group].min(), b[2] + b_param[group].max()
            yield dict(record_type="transition_near_3d", route_a=a[0], route_b=b[0],
                       segment_a=a[1], segment_b=b[1], s_a_mm=ai, s_a_end_mm=aj,
                       s_b_mm=bi, s_b_end_mm=bj, z_a_mm=float(pa[group[0], 2]),
                       z_b_mm=b[4] if not both else None, length_mm=aj - ai,
                       min_separation_um=float(dd[group].min() * 1000.0),
                       structure=f"transition_{'transition' if both else b[5]['kind']}",
                       coverage="sampled_3d_candidate")


def review_geometry(path):
    samples, summaries = {}, {}
    seen = {}
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, FIELDS)
        writer.writeheader()
        for scheme, source, expected in sources():
            raw = source.read_bytes()
            digest = sha(raw)
            if expected is not None and digest != expected:
                raise ValueError(f"Frozen routing SHA-256 differs: {source}")
            record = summaries[scheme] = dict(source=str(source.relative_to(ROOT) if source.is_relative_to(ROOT) else source),
                                               sha256=digest, frozen_hash_match=True if expected else None)
            doc = json.loads(raw)
            if "routes" not in doc:
                record["status"] = "physical_routes_unavailable"
                continue
            if digest in seen:
                record.update(status="identical_source_alias", alias_of=seen[digest])
                continue
            seen[digest] = scheme
            counts, flat, transitions, errors, radii = Counter(), [], [], [], Counter()
            local = samples[scheme] = {}
            source_name = record["source"]
            def emit(kind, rid, **row):
                counts[kind] += 1
                writer.writerow(dict(scheme=scheme, record_type=kind, route_a=rid, source=source_name, **row))
                candidate = dict(route_a=rid, **row)
                if kind == "arc":
                    key = f"arc_R{row['radius_mm']:g}"
                    radii[str(row["radius_mm"])] += 1
                    if key not in local or abs(row["signed_angle_deg"]) > abs(local[key]["signed_angle_deg"]):
                        local[key] = candidate
                if kind == "single_arc" and (kind not in local or row["length_mm"] > local[kind]["length_mm"]):
                    local[kind] = candidate
                if kind == "compound_arc":
                    key = "multi_radius_compound" if len({r[1] for r in json.loads(row["members"])}) > 1 else kind
                    if key not in local or row["length_mm"] > local[key]["length_mm"]:
                        local[key] = candidate
                if kind == "transition":
                    key = f"transition_{abs(row['height_um']):.0f}um"
                    local.setdefault(key, candidate)

            for route in doc["routes"]:
                if route.get("status") in {"failed", "unrouted"} or not route.get("parts"):
                    counts["unrouted"] += 1
                    continue
                entries, error = primitives(route, emit, transitions)
                flat.extend(entries)
                if error is not None:
                    errors.append(error)
            events, expected_count, matches, overlap = crossing_items(
                flat, FINAL / f"board_results/04_geometry_mapping/{scheme}_events.csv")
            for event in events:
                kind = event.pop("record_type")
                rid = event.pop("route_a")
                emit(kind, rid, **event)
                if kind == "crossing":
                    sample = dict(route_a=rid, **event)
                    key = f"minimum_angle_{event['structure']}"
                    if key not in local or event["angle_deg"] < local[key]["angle_deg"]:
                        local[key] = sample
                    gaps = [event[k] for k in ("spacing_mm", "previous_b_mm") if k in event]
                    if gaps and ("closest_successive_crossings" not in local or
                                 min(gaps) < local["closest_successive_crossings"]["min_gap_mm"]):
                        local["closest_successive_crossings"] = dict(sample, min_gap_mm=min(gaps))
            for neighbour in neighbour_items(flat):
                kind = neighbour.pop("record_type")
                rid = neighbour.pop("route_a")
                emit(kind, rid, **neighbour)
                if kind not in local or neighbour["length_mm"] > local[kind]["length_mm"]:
                    local[kind] = dict(route_a=rid, **neighbour)
            for neighbour in transition_neighbours(flat, transitions):
                kind = neighbour.pop('record_type')
                rid = neighbour.pop('route_a')
                emit(kind, rid, **neighbour)
                if kind not in local or neighbour['length_mm'] > local[kind]['length_mm']:
                    local[kind] = dict(route_a=rid, **neighbour)
            record.update(status="parsed", records=dict(counts), radii=dict(radii),
                          released_crossing_count=expected_count or None,
                          matched_released_crossing_ids=matches if expected_count else None,
                          positive_overlap_flat_pairs=overlap, max_route_length_delta_mm=max(errors, default=None))
            print(scheme, record["records"], "IDs", matches, "/", expected_count, flush=True)
    return summaries, samples


if __name__ == "__main__":
    staging = OUT / "REAL_GEOMETRY_REQUIREMENTS.tmp"
    data, samples = review_geometry(staging)
    staging.replace(OUT / "REAL_GEOMETRY_REQUIREMENTS.csv")
    (OUT / "geometry_evidence.json").write_text(json.dumps({"schemes": data, "samples": samples},
                                                          indent=2, allow_nan=False) + "\n", encoding="utf-8")

