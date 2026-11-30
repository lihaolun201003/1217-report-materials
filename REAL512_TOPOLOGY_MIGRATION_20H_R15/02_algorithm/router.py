"""Route the two MPO banks with the inherited 20-height geometry kernels."""
from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import math
import random
import time

from common import *
from four_side_1024 import geometry as planar
from four_side_1024.fanout1024 import layer2d
from four_side_1024.fanout1024.native3d import transition, route_model
from four_side_1024.fanout1024.nonc4.assign_opt import partition_min_intra
from four_side_1024.fanout1024.xyzrouter.g5.candidates import _finalise
from four_side_1024.fanout1024.xyzrouter.g6 import geometry as g6
from four_side_1024.fsd25d import path3d
from four_side_1024.fslw import validate_fslw as d56
from four_side_1024.l3d.world import World

RADIUS = native.R15_MM
CLEARANCE = native.V21.D56_CLEARANCE_MM
SEEDS = (51201, 51202, 51203, 51204, 51205)
LANDING = 10.0
STACK = native.V21.build_model_stack(PLANES)


def fillet(a, b, west=22.0, east=128.0, radius=RADIUS):
    left, right = (west, east) if a[0] < b[0] else (east, west)
    return planar.fillet_polyline([a, (left, a[1]), (right, b[1]), b], radius)


def make_route(record, ports, layer, west=22.0, east=128.0, radius=RADIUS):
    source = ports[record["source_endpoint"]]
    target = ports[record["target_endpoint"]]
    a, b = source["routing_xy"], target["routing_xy"]
    ds = source["inward"]
    dt = [-v for v in target["inward"]]
    z, z0 = HEIGHT[layer], source["z_mm"]
    body = g6._flat_part(z0, fillet(a, b, west, east, radius),
                        INTERFACE[source["row"]], "body")
    template = dict(route_id=int(record["route_id"]), plane=f'z{source["row"]}',
                    status="routed", source_endpoint=source["endpoint_id"],
                    target_endpoint=target["endpoint_id"], source_side=source["side"],
                    target_side=target["side"], source_row=source["row"], target_row=target["row"],
                    relation="opposite", start_z_mm=z0, end_z_mm=z0,
                    lead_source_mm=0.0, lead_target_mm=0.0, n_transitions=0,
                    direct=True, native_3d=False, parts=[body])
    if layer == INTERFACE[source["row"]]:
        return _finalise(template)
    lead = LANDING - transition.transition_footprint(z - z0)
    dissected = {**g6.dissect_route(template), "ds": ds, "dt": dt}
    pose = g6.body_pose(dissected, z_body=z, lead_s=lead, lead_t=lead)
    parts = fillet(pose["A"], pose["B"], west, east, radius)
    route = g6.assemble_lifted(template, dissected, z, lead, lead, parts, pose)
    if route is None:
        raise ValueError(f"R15 assembly failed for route {record['route_id']}")
    return route


def write_routes(path, routes, fp, failed=None):
    payload = dict(schema="real512_l3d_v1", input_fingerprint=fp, units="mm",
                   planes=PLANES, routes=[routes[i] for i in sorted(routes)], failed=failed or [])
    json_out(path, payload, compact=True)


def load_routes(path):
    return {r["route_id"]: r for r in read_json(path)["routes"]}


def by_height(route):
    groups = defaultdict(list)
    for part in route["parts"]:
        if part["kind"] == "flat":
            groups[round(part["z_mm"], 9)].extend(part["primitives"])
    return {z: d56.prepare_route(prims, route["route_id"]) for z, prims in groups.items()}


def flat_audit(routes):
    groups = defaultdict(list)
    for route in routes.values():
        for z, prepared in by_height(route).items():
            groups[z].append(prepared)
    violations, events = [], []
    distances = {}
    for z, entries in sorted(groups.items()):
        result = d56.audit_route_pairs(entries, clearance=CLEARANCE, policy="strict")
        violations.extend(dict(item, z_mm=z) for item in result["violations"])
        events.extend(dict(item, z_mm=z) for item in result["crossings"])
        distances[z] = result["min_non_crossing_centerline_mm"]
    return violations, events, distances


def chord_adjacency(ids, edges):
    index = {rid: i for i, rid in enumerate(ids)}
    adjacent = [set() for _ in ids]
    for a, b in edges:
        if a in index and b in index:
            adjacent[index[a]].add(index[b])
            adjacent[index[b]].add(index[a])
    return adjacent


def partition(job):
    seed, split, ids, edges = job
    start = time.perf_counter()
    heights = list(MODEL["plane_ids"])
    layouts = {}
    details = []
    for row, group, domain in zip((1, 2), ids, (heights[:split], heights[split:])):
        # Common-height boundary stays between the interface rows. This avoids
        # intersecting vertical fans at the same MPO column, without a legacy U mask.
        adj = chord_adjacency(group, edges)
        result = partition_min_intra(adj, len(domain), seed=seed + row, restarts=8,
                                     iters=32000, time_budget=float("inf"))
        # Select a label permutation that increases exposure of low-dz layers.
        colors = sorted(result["sizes"], key=lambda c: (-result["sizes"][c], c))
        ordered_domain = sorted(domain, key=lambda p: (abs(HEIGHT[p] - HEIGHT[INTERFACE[row]]), p))
        lookup = dict(zip(colors, ordered_domain))
        layouts.update({rid: lookup[code] for rid, code in zip(group, result["assignment"])})
        details.append(dict(row=row, domain=domain, groups=result["sizes"], chord_events=result["intra"],
                            restarts=8, proposals=256000))
    return dict(seed=seed, split=split, partition_seconds=time.perf_counter() - start,
                same_plane_chord_events=sum(x["chord_events"] for x in details),
                assignments=layouts, details=details)


def run_e2():
    records, ports, fp = frozen()
    out = stage("E2")
    history = []
    ids = tuple(tuple(r for r in records if int(records[r]["source_row"]) == row)
                for row in (1, 2))
    edges = [(int(r["route_a"]), int(r["route_b"]))
             for r in read_csv(TOPOLOGY / "chord_conflict_edges.csv")]
    jobs = [(seed, split, ids, edges) for seed, split in zip(SEEDS, (10, 10, 9, 11, 10))]
    path = out / "routes_l3d.json"
    best = None
    started = time.perf_counter()
    with ProcessPoolExecutor(max_workers=len(jobs)) as pool:
        for result in pool.map(partition, jobs):
            seed = result["seed"]
            seed_dir = out / "seeds" / str(seed)
            routes = {rid: make_route(records[rid], ports, pid) for rid, pid in result["assignments"].items()}
            bad, events, _ = flat_audit(routes)
            result.update(input_fingerprint=fp, flat_violations=len(bad), realized_flat_events=len(events))
            write_routes(seed_dir / "routes_l3d.json", routes, fp)
            json_out(seed_dir / "assignment.json", result)
            history.append({k: v for k, v in result.items() if k not in ("assignments", "details")})
            csv_out(out / "optimization_history.csv", history)
            score = (len(bad), len(events), sum(r["length_mm"] for r in routes.values()))
            if best is None or score < best:
                best = score
                write_routes(path, routes, fp)
                json_out(out / "selected_seed.json", result)
            print("E2", seed, score, flush=True)
    json_out(out / "runtime.json", dict(seconds=time.perf_counter() - started,
                                        random_seeds=list(SEEDS), proposals=sum(
                                            d["proposals"] for _ in jobs for d in result["details"]),
                                        stop="completed all seed budgets"))


def run_e1():
    records, ports, fp = frozen()
    out = stage("E1")
    started = time.perf_counter()
    routes = {rid: make_route(row, ports, INTERFACE[int(row["source_row"])])
              for rid, row in records.items()}
    bad, events, _ = flat_audit(routes)
    json_out(out / "initial_audit.json", dict(violations=bad, crossing_events=len(events),
                                             input_fingerprint=fp))
    print("E1 initial", len(bad), len(events), Counter(v["kind"] for v in bad), flush=True)
    if not bad:
        write_routes(out / "routes_l3d.json", routes, fp)
        csv_out(out / "optimization_history.csv", [dict(phase="initial", accepted=512)])
        json_out(out / "runtime.json", dict(seconds=time.perf_counter() - started,
                                            generated=512, stop="initial full geometry legal"))
    else:
        write_routes(out / "checkpoint_initial.json", routes, fp)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["E1", "E2"])
    args = parser.parse_args()
    {"E1": run_e1, "E2": run_e2}[args.stage]()
