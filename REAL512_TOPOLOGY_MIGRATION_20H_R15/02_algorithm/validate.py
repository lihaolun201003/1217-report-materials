"""Fresh-process, export-only acceptance using the 1130 Native3D and G5 kernels."""
from __future__ import annotations

from collections import Counter
import math
import re
import time

import numpy as np

from common import *
from four_side_1024.fanout1024.xyzrouter.g5 import validate_g5_angle as detector
from four_side_1024.fslw import validate_fslw as d56
from four_side_1024.fsd25d import path3d


def radius_check(routes):
    result = native.check_radius(routes)
    index = {r["route_id"]: r for r in routes}
    others = []
    minimum = read_json(INPUT / "engineering_config.json")["radius_mm"]
    for violation in result["violations"]:
        if violation["kind"] != "flat_arc_radius_not_r15":
            others.append(violation)
            continue
        # This experiment specifies a minimum planar curvature radius.
        # Keep every transition test and the original tolerance.
        loc = re.match(r"part=(\d+) prim=(\d+)", violation["detail"])
        part, prim = map(int, loc.groups())
        radius = index[violation["route_id"]]["parts"][part]["primitives"][prim]["radius"]
        if not math.isfinite(radius) or radius < minimum - native.TOL_RADIUS_MM:
            others.append({**violation, "kind": "flat_arc_radius_below_minimum"})
    result["violations"] = others
    return result


def get_projection(routes):
    projected, transitions = [], {}
    for route in routes:
        rid = route["route_id"]
        parts = []
        for j, part in enumerate(route["parts"]):
            if part["kind"] == "flat":
                parts.append(part)
                continue
            # XY of an analytic vertical S-bend is exactly a straight segment.
            p0, p1 = part["start"], part["end"]
            tag = 2.0 + j / 100
            parts.append(dict(kind="flat", z_mm=tag, primitives=[dict(kind="line", p0=p0, p1=p1)]))
            transitions[(rid, tag)] = part
        projected.append(dict(route_id=rid, parts=parts))
    return detector.build_geometry(projected, {}), transitions


def z_on_primitive(prim, x, y, transitions):
    transition = transitions.get((prim.rid, prim.z))
    if transition is None:
        return prim.z
    sx, sy = transition["start"]
    dx, dy = transition["direction"]
    span = transition["footprint_mm"]
    distance = min(span, max(0., (x - sx) * dx + (y - sy) * dy))
    r = transition["radius_mm"]
    sin_leg = (distance if distance <= span / 2 else span - distance) / r
    sag = r * (1 - math.sqrt(1 - sin_leg ** 2))
    z0, z1 = transition["z0"], transition["z1"]
    direction = math.copysign(1., z1 - z0)
    return z0 + direction * sag if distance <= span / 2 else z1 - direction * sag


def crossing_recount(routes):
    (primitives, _, _, skipped), transitions = get_projection(routes)
    grid = detector.build_grid(range(len(primitives)), primitives)
    same, projection = {}, {}
    epsilon = d56.STRICT_SINE_MIN
    for i, j in detector.candidate_pairs(grid, primitives):
        a, b = primitives[i], primitives[j]
        status, hits = detector.intersect_prims(a, b)
        if status != "cross":
            continue
        r1, r2 = sorted((a.rid, b.rid))
        for hit in hits:
            x, y = hit["x"], hit["y"]
            angle = detector._angle_deg(a, b, x, y)
            za, zb = (z_on_primitive(p, x, y, transitions) for p in (a, b))
            key = (r1, r2, round(x, 5), round(y, 5))
            if abs(za - zb) > 1e-8:
                projection[key] = min(abs(za - zb), projection.get(key, float("inf")))
            elif (a.rid, a.z) not in transitions and (b.rid, b.z) not in transitions:
                if math.sin(math.radians(angle)) >= epsilon - 1e-10:
                    same[(r1, r2, round(za, 9), *key[2:])] = angle
    offboard = [
        (p.rid, p.part_i, p.prim_i)
        for p in primitives
        if min(p.bx0, p.by0) < -native.V21.TOL_GLASS_MM
        or max(p.bx1, p.by1) > 150 + native.V21.TOL_GLASS_MM
    ]
    return same, projection, offboard, skipped


def distribution(values):
    values = list(values)
    if not values:
        return dict(count=0, min=None, mean=None, median=None, p95=None, max=None)
    return dict(count=len(values), min=min(values), mean=float(np.mean(values)),
                median=float(np.median(values)), p95=float(np.percentile(values, 95)), max=max(values))


def audit_flat(routes):
    groups = {}
    for route in routes:
        for part in route["parts"]:
            if part["kind"] == "flat":
                height = round(part["z_mm"], 9)
                groups.setdefault(height, {}).setdefault(route["route_id"], []).extend(part["primitives"])
    results, events = {}, []
    for z, entries in sorted(groups.items()):
        result = d56.audit_route_pairs([d56.prepare_route(p, route_id=rid)
                                        for rid, p in sorted(entries.items())],
                                       clearance=native.V21.D56_CLEARANCE_MM, policy="strict")
        events.extend({**event, "z_mm": z} for event in result["crossings"])
        results[z] = result
    return results, events


def frozen_geometry_errors(before, after):
    errors = []
    for rid, old in before.items():
        if rid not in after:
            errors.append(dict(kind="frozen_route_missing", route_id=rid))
            continue
        a, b = old["parts"], after[rid]["parts"]
        if len(a) != len(b):
            errors.append(dict(kind="frozen_part_count", route_id=rid))
            continue
        for j, (p, q) in enumerate(zip(a, b)):
            if (p["kind"] != q["kind"] or p.get("z_mm") != q.get("z_mm")
                    or p.get("layer_id") != q.get("layer_id") or p.get("tag") != q.get("tag")):
                errors.append(dict(kind="frozen_layer_sequence", route_id=rid, part=j))
            elif p["kind"] == "transition" and p != q:
                errors.append(dict(kind="frozen_transition_geometry", route_id=rid, part=j))
            elif p["kind"] == "flat":
                first, last = p["primitives"][0], p["primitives"][-1]
                pnew, qnew = q["primitives"][0], q["primitives"][-1]
                gap = max(math.dist(first["p0"], pnew["p0"]), math.dist(last["p1"], qnew["p1"]),
                          math.dist(path3d.prim_tangent_at(first, 0), path3d.prim_tangent_at(pnew, 0)),
                          math.dist(path3d.prim_tangent_at(last, 1), path3d.prim_tangent_at(qnew, 1)))
                if gap > 1e-7 or (p.get("tag") == "lead" and p != q):
                    errors.append(dict(kind="frozen_flat_boundary_pose", route_id=rid, part=j, gap=gap))
    return errors


def export_against_checkpoint(out, key, indexed, count):
    problems = []
    expected_count = None
    if key == "E1":
        runtime = read_json(out / "runtime.json")
        expected = {}
        if runtime.get("polish"):
            paths = [out / "polish" / ("epoch_" + str(run["epoch"])) / str(run["interface"]) /
                     "routes_l3d.json" for run in runtime["polish"]]
            if not all(path.exists() for path in paths):
                paths = [out / "polish" / str(run["interface"]) / "routes_l3d.json"
                         for run in runtime["polish"]]
        else:
            paths = [out / "search" / str(run["interface"]) / str(run["seed"]) / "routes_l3d.json"
                     for run in runtime["selected"]]
        for path in paths:
            expected.update({r["route_id"]: r for r in read_json(path)["routes"]})
        if expected != indexed:
            problems.append(dict(kind="selected_E1_seed_geometry_mismatch"))
    elif key == "E2":
        selection = read_json(out / "selected_seed.json")
        seed_file = out / "seeds" / str(selection["seed"]) / "repaired_routes.json"
        if sha(seed_file) != sha(out / "routes_l3d.json"):
            problems.append(dict(kind="selected_E2_seed_geometry_mismatch"))
        expected_count = selection["strengthened_flat_events"]
    elif key == "E3":
        trace = read_csv(out / "optimization_history.csv")
        expected_count = int(trace[-1]["crossings"])
    elif key == "E4":
        run = read_json(out / "runtime.json")
        if "best_score" not in run:
            arm = run["main"]
            run = next(x for x in run["arms"] if x["arm"] == arm)
            if sha(out / arm / "routes_l3d.json") != sha(out / "routes_l3d.json"):
                problems.append(dict(kind="selected_E4_arm_geometry_mismatch"))
        expected_count = run["best_score"][0]
        if run["identical_start_routes_sha256"] != sha(stage("E3") / "routes_l3d.json"):
            problems.append(dict(kind="E3_start_of_E4_changed"))
    if expected_count is not None and expected_count != count:
        problems.append(dict(kind="export_crossing_count_mismatch", expected=expected_count, actual=count))
    return {"violations": problems, "details": {"search_crossing_count": expected_count,
                                                "export_crossing_count": count}}


def verify(out, key):
    start = time.perf_counter()
    records, ports, fp = frozen()
    route_file = out / "routes_l3d.json"
    payload = read_json(route_file)
    routes = payload["routes"]
    ids = [r["route_id"] for r in routes]
    failed = [r["route_id"] for r in payload["failed"]]
    indexed = {r["route_id"]: r for r in routes}
    coverage = []
    if payload["input_fingerprint"] != fp:
        coverage.append(dict(kind="input_fingerprint_changed"))
    if payload["planes"] != {str(k): v for k, v in PLANES.items()}:
        coverage.append(dict(kind="plane_profile_changed"))
    if (len(set(ids + failed)) != len(ids + failed) or set(ids + failed) != set(records)):
        coverage.append(dict(kind="coverage_partition_mismatch"))
    pairs = set()
    for route in routes:
        rid = route["route_id"]
        source = records.get(rid)
        pair = tuple(route[f"{role}_endpoint"] for role in ("source", "target"))
        if (source is None or pair in pairs or
                any(str(route[f"{role}_{field}"]) != source[f"{role}_{field}"]
                    for role in ("source", "target") for field in ("endpoint", "side", "row"))):
            coverage.append(dict(kind="ordered_connection_mismatch", route_id=rid))
        pairs.add(pair)
        if key == "E1" and (len(route["parts"]) != 1 or
                            route["parts"][0].get("z_mm") != ports[pair[0]]["z_mm"]):
            coverage.append(dict(kind="E1_not_fixed_interface_plane", route_id=rid))
    checks = {
        "coverage": {"violations": coverage},
        "structure": native.check_structure(routes, MODEL, ports),
        "metadata": native.check_native_metadata(routes, MODEL, indexed),
        "radius": radius_check(routes),
        "glass": native.check_glass(routes),
        "model": native.check_model(PLANES, "1130 frozen 20-height profile"),
    }
    if key == "E4":
        reference = read_json(stage("E3") / "routes_l3d.json")["routes"]
        checks["frozen_structure"] = {"violations": frozen_geometry_errors(
            {r["route_id"]: r for r in reference}, indexed)}
    groups, events = audit_flat(routes)
    checks["export_checkpoint_consistency"] = export_against_checkpoint(out, key, indexed, len(events))
    checks["strict_D56"] = {"violations": [dict(v, z_mm=z) for z, g in groups.items()
                                           for v in g["violations"]]}
    print(key, "structural and strict D56 done", len(events), flush=True)
    checks["clearance"] = native.check_clearance(routes, PLANES, log=lambda *_: None)
    print(key, "world and sampled clearance done", flush=True)
    second, projected, offboard, skipped = crossing_recount(routes)
    first = {(x["route_a"], x["route_b"], round(x["z_mm"], 9), round(x["x"], 5), round(x["y"], 5))
             for x in events}
    unmatched = []
    for a, b in ((first, second), (second, first)):
        missing = a.keys() - b if isinstance(a, dict) else a - b.keys()
        for identity in missing:
            alternatives = {(identity[0], identity[1], identity[2],
                             round(identity[3] + dx * 1e-5, 5), round(identity[4] + dy * 1e-5, 5))
                            for dx in (-1, 0, 1) for dy in (-1, 0, 1)}
            if not any(q in b for q in alternatives):
                unmatched.append(identity)
    checks["independent_events"] = {
        "details": dict(strict_events=len(events), analytic_events=len(second),
                        projection_cross_height_events=len(projected), skipped=skipped),
        "violations": [] if len(events) == len(second) and not unmatched and not any(skipped.values())
                      else [dict(kind="independent_crossing_mismatch", events=unmatched)],
    }
    checks["exact_xy_bounds"] = {"violations": [dict(kind="analytic_bbox_off_board", indices=x)
                                               for x in offboard]}
    per_route, per_layer = [], []
    by_route = Counter(r for event in events for r in (event["route_a"], event["route_b"]))
    assert sum(by_route.values()) == 2 * len(events)
    csv_out(out / "crossing_events.csv", events, ["route_a", "route_b", "x", "y", "angle_deg", "z_mm"])
    for route in routes:
        rid = route["route_id"]
        trans = [p for p in route["parts"] if p["kind"] == "transition"]
        arcs = [p for part in route["parts"] for p in part.get("primitives", []) if p["kind"] == "arc"]
        zs = [p["z_mm"] for p in route["parts"] if p["kind"] == "flat"]
        per_route.append(dict(route_id=rid, length_mm=route["length_mm"], crossings=by_route[rid],
                              up=sum(p["z1"] > p["z0"] for p in trans),
                              down=sum(p["z1"] < p["z0"] for p in trans), logical_transitions=len(trans),
                              transition_arcs=2 * len(trans), heights=len(set(zs)),
                              flat_arcs=len(arcs), arc_count=len(arcs) + 2 * len(trans),
                              radius_mm=min([p["radius"] for p in arcs] +
                                            [p["radius_mm"] for p in trans], default=None),
                              absolute_bend_deg=math.degrees(sum(abs(p["sweep"]) for p in arcs) +
                                                             sum(2*p["theta_rad"] for p in trans))))
    for pid, plane in sorted(PLANES.items(), key=lambda item: item[1]["z_mm"]):
        z = round(plane["z_mm"], 9)
        d = groups.get(z, {})
        per_layer.append(dict(layer_id=pid, z_mm=z,
                              routes=sum(any(p.get("z_mm") == z for p in route["parts"]) for route in routes),
                              primary_routes=sum(r["target_layer"] == pid for r in routes),
                              crossings=d.get("crossing_count", 0), crossing_pairs=d.get("crossing_pair_count", 0),
                              min_non_crossing_mm=d.get("min_non_crossing_centerline_mm")))
    csv_out(out / "per_route_metrics.csv", per_route)
    csv_out(out / "per_layer_metrics.csv", per_layer)
    csv_out(out / "layer_assignment.csv",
            [dict(route_id=r["route_id"], layer_id=r["target_layer"], z_mm=r["target_z_mm"],
                  physical_z_sequence=json.dumps(r["layer_z_sequence"]), input_fingerprint=fp)
             for r in routes])
    angles = [item["angle_deg"] for item in events]
    cross = dict(events=len(events), pairs=len({(a, b) for a, b, *_ in first}),
                 projected_cross_height_events=len(projected), per_route=distribution(by_route[r] for r in ids),
                 angles_deg=distribution(angles),
                 angles_below={str(n): sum(x < n for x in angles) for n in (10, 20, 30, 45)},
                 angles_histogram=dict(edges=[0, 5, 10, 20, 30, 45, 60, 75, 90],
                                       count=np.histogram(angles, [0,5,10,20,30,45,60,75,90])[0].tolist()))
    logical = [r["logical_transitions"] for r in per_route]
    transition_stats = dict(logical=sum(logical), rises=sum(r["up"] for r in per_route),
                            falls=sum(r["down"] for r in per_route),
                            vertical_arcs=2 * sum(logical), routes_with_transition=sum(n > 0 for n in logical),
                            transitions_per_route=distribution(logical),
                            routes_by_transition_count=dict(sorted(Counter(logical).items())),
                            routes_by_heights=dict(sorted(Counter(r["heights"] for r in per_route).items())),
                            height_switches_per_m=sum(logical)*1000/sum(r["length_mm"] for r in routes))
    csv_out(out / "failed_routes.csv", payload["failed"], ["route_id", "reason"])
    json_out(out / "crossing_stats.json", cross)
    json_out(out / "transition_stats.json", transition_stats)
    check_pass = {name: not check["violations"] for name, check in checks.items()}
    radii = [r["radius_mm"] for r in per_route if r["radius_mm"] is not None]
    clearance = checks["clearance"]["details"]
    mind = clearance["min_3d_clearance_lower_bound_mm"]
    # For E1 only the two known occupied flat heights have to be compared.
    if not transition_stats["logical"]:
        used = [l["z_mm"] for l in per_layer if l["routes"]]
        mind = min((b - a for a, b in zip(used, used[1:])), default=None)
    passed = all(check_pass.values())
    comparison = dict(stage=key, routed=len(routes), routes=len(records), complete=len(routes) == len(records),
                      geometry_pass=passed, final_legal_full=passed and len(routes) == len(records),
                      used_heights=sum(l["routes"] > 0 for l in per_layer), length_mm=sum(r["length_mm"] for r in routes),
                      length=distribution(r["length_mm"] for r in routes), min_radius_mm=min(radii, default=None),
                      min_3d_mm=mind, min_3d_transition_scan_mm=clearance["min_3d_clearance_mm"],
                      min_non_crossing_mm=min((l["min_non_crossing_mm"] for l in per_layer
                                               if l["min_non_crossing_mm"] is not None), default=None),
                      arc_count=sum(r["arc_count"] for r in per_route),
                      absolute_bend_deg=sum(r["absolute_bend_deg"] for r in per_route),
                      **cross, **transition_stats)
    report = dict(stage=key, passed=passed, full_solution_pass=comparison["final_legal_full"],
                  fingerprint=fp, routes_export_sha256=sha(route_file), check_pass=check_pass,
                  checks=checks, summary=comparison, runtime_seconds=time.perf_counter() - start)
    json_out(out / "validation.json", report)
    print(key, comparison["routed"], comparison["events"], check_pass, flush=True)
    return report


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["E1", "E2", "E3", "E4"])
    parser.add_argument("--arm", choices=["E4-A", "E4-B"])
    args = parser.parse_args()
    verify(stage(args.stage) / args.arm if args.arm else stage(args.stage), args.stage)
