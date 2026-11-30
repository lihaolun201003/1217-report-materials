"""Paired fixed-transition single-arc and combination-arc experiments."""
from __future__ import annotations

import copy
from functools import lru_cache

import local3d as local
from local3d import *
from validate import frozen_geometry_errors
from four_side_1024.fanout1024.native3d import common as native_model

SEED = 51401


def corner_only(prims, rng):
    windows = [j for j in range(1, len(prims)-1)
               if [p["kind"] for p in prims[j-1:j+2]] == ["line", "arc", "line"]]
    if not windows:
        return None
    j = rng.choice(windows)
    first, arc, last = prims[j-1:j+2]
    a, b = first["p0"], last["p1"]
    u, v = path3d.prim_tangent_at(first, 0), path3d.prim_tangent_at(last, 1)
    if abs(arc["sweep"]) >= math.pi - 1e-7:
        return None
    tangent_offset = arc["radius"] * math.tan(abs(arc["sweep"]) / 2)
    corner = tuple(x + tangent_offset * d for x, d in zip(first["p1"], u))
    avail = min(math.dist(a, corner), math.dist(b, corner))
    rmax = min(58., (avail - 0.0001) / math.tan(abs(arc["sweep"]) / 2))
    if rmax <= RADIUS + 1e-6:
        return None
    r = rng.uniform(RADIUS, rmax)
    chain = planar.fillet_polyline([a, corner, b], r)
    if sum(p["kind"] == "arc" for p in chain) != 1:
        return None
    return prims[:j-1] + chain + prims[j+2:]


def local_s_shape(prims, events, rng):
    lines = [p for p in prims if p["kind"] == "line" and planar.length([p]) >= 14.]
    if not lines:
        return None
    if events and rng.random() < 0.75:
        point = rng.choice(events)[-2:]
        chosen = min(lines, key=lambda p: math.dist(point, (
            (p["p0"][0] + p["p1"][0]) * 0.5, (p["p0"][1] + p["p1"][1]) * 0.5)))
    else:
        chosen = rng.choice(lines)
        point = tuple((a+b)*0.5 for a,b in zip(chosen["p0"], chosen["p1"]))
    i = prims.index(chosen)
    a, b = chosen["p0"], chosen["p1"]
    ux, uy = path3d.prim_tangent_at(chosen, 0)
    length = math.dist(a, b)
    desired = (point[0] - a[0]) * ux + (point[1] - a[1]) * uy
    span = min(length/2 - .05, rng.uniform(6., 23.))
    center = min(length - span - .05, max(span + .05, desired + rng.uniform(-4, 4)))
    start, end = center - span, center + span
    delta = rng.choice([-1., 1.]) * rng.uniform(0.14, min(3.6, span**2/23))
    corners = [(start, 0.), (center-span*.32, delta),
               (center+span*.32, delta), (end, 0.)]
    chain = planar.fillet_polyline(
        [a] + [(a[0] + s*ux - d*uy, a[1] + s*uy + d*ux) for s, d in corners] + [b],
        RADIUS)
    return prims[:i] + chain + prims[i+1:]


@lru_cache(maxsize=1024)
def g6_pool(rid, a, b, u, v, phase):
    signs = dict(dA=u, dB=(-v[0], -v[1]))
    record = dict(route_id=rid, relation="opposite", source_side="W" if u[0] > 0 else "E",
                  target_side="E" if u[0] > 0 else "W")
    pose = dict(A=a, B=b, **signs)
    dissected = dict(Ps=a, Pt=b, ds=u, dt=v, dA=u, arrival=v,
                    z_body=0.0, zs=0.0, zt=0.0, lead_s=0.0, lead_t=0.0)
    frame, specs, _ = g6.enumerate_specs(dissected, record, phase=phase, pose=pose)
    return g6.build_bodies(frame, specs, max_build=12, rng=random.Random(rid + int(phase*1000)),
                           self_check=True) if frame else []


def combination(prims, rid, events, rng):
    first, last = prims[0], prims[-1]
    a, b = tuple(first["p0"]), tuple(last["p1"])
    u = tuple(path3d.prim_tangent_at(first, 0))
    v = tuple(path3d.prim_tangent_at(last, 1))
    if rng.random() < 0.32 and abs(u[1]) < 1e-9 and abs(v[1]) < 1e-9 and u[0]*v[0] > 0:
        bodies = g6_pool(rid, a, b, u, v, rng.choice([0., 0.23, 0.47, 0.71]))
        if bodies:
            family, _, geometry = rng.choice(bodies)
            if sum(p["kind"] == "arc" for p in geometry) >= 2:
                return geometry, family
    return local_s_shape(prims, events, rng), "local_S_combination"


def candidate(layout, rid, arm, rng):
    route = layout.routes[rid]
    indices = [i for i, part in enumerate(route["parts"])
               if part["kind"] == "flat" and part.get("tag") != "lead"]
    if not indices:
        return None
    events = sorted(layout.incident[rid])
    if events and rng.random() < 0.85:
        route_crossing_z = rng.choice(events)[2]
        hits = [i for i in indices if abs(route["parts"][i]["z_mm"]-route_crossing_z) < 1e-9]
        if hits:
            indices = hits
    rng.shuffle(indices)
    for index in indices:
        flat = route["parts"][index]
        before = flat["primitives"]
        try:
            if arm == "E4-A" or rng.random() < 0.27:
                after, family = corner_only(before, rng), "single_arc_window"
            else:
                here = [k for k in events if k[2] == round(flat["z_mm"], 9)]
                after, family = combination(before, rid, here, rng)
        except ValueError:
            layout.rejections["fillet_fit"] += 1
            continue
        if not after:
            layout.rejections["no_eligible_window"] += 1
            continue
        if (len(after) > 19 or g6.body_signature(after) == g6.body_signature(before)
                or not layer2d._inside_board(after) or not layer2d._self_clearance_ok(after)):
            layout.rejections["canonical_body_gate"] += 1
            continue
        new = copy.deepcopy(route)
        new["parts"][index] = g6._flat_part(flat["z_mm"], after, flat["layer_id"], flat["tag"])
        new = native_model.rebuild_route_metadata(new)
        if frozen_geometry_errors({rid: route}, {rid: new}):
            layout.rejections["frozen_structure"] += 1
            continue
        return new, index, family
    return None


def score(layout):
    arcs, bend = 0, 0.
    for route in layout.routes.values():
        for part in route["parts"]:
            for prim in part.get("primitives", []):
                if prim["kind"] == "arc":
                    arcs += 1
                    bend += abs(prim["sweep"])
    return (len(layout.events), sum(n > 0 for n in layout.pair_total.values()),
            max(map(len, layout.incident.values()), default=0),
            sum(r["length_mm"] for r in layout.routes.values()), arcs, bend)


def run_arm(job):
    arm, budget, resume = job
    records, local.frozen_ports, fp = frozen()
    source = stage("E3") / "routes_l3d.json"
    source_hash = sha(source)
    output = stage("E4") / arm
    best_path = output / "routes_l3d.json"
    history_path = output / "optimization_history.csv"
    checkpoint_path = output / "checkpoint_origin.json"
    previous_runtime = {}
    history = []
    epoch = 0
    if resume:
        checkpoint = read_json(checkpoint_path) if checkpoint_path.exists() else {}
        if (output / "runtime.json").exists():
            previous_runtime = read_json(output / "runtime.json")
        stored_source = checkpoint.get("e3_sha256", previous_runtime.get("identical_start_routes_sha256"))
        if stored_source != source_hash or not best_path.exists():
            raise ValueError(f"{arm} has no matching E3 checkpoint")
        history = read_csv(history_path)
        epoch = previous_runtime.get("epoch", checkpoint.get("epoch", 0)) + 1
    offset = max([int(row["evaluation"]) for row in history] +
                 [previous_runtime.get("actual_evaluations", 0)])
    rng = random.Random(SEED + epoch)
    generated = valid = accepted = attempted = phase = 0
    aggregated_tally, aggregated_rejections = Counter(), Counter()
    start = time.perf_counter()
    layout = Layout(load_routes(best_path if resume else source))
    top = score(layout)
    write_routes(best_path, layout.routes, fp)
    json_out(checkpoint_path, {"e3_sha256": source_hash, "epoch": epoch})
    csv_out(history_path, history, [
        "evaluation", "phase", "route_id", "part", "family", "crossings",
        "delta_crossings", "delta_length_mm", "best_crossings"])
    while attempted < budget and generated < budget * 28:
        step = attempted / budget
        next_phase = 0 if step < .55 else 1
        if next_phase > phase:
            aggregated_tally.update(layout.tally)
            aggregated_rejections.update(layout.rejections)
            layout = Layout(load_routes(output / "routes_l3d.json"))
            phase = next_phase
        ids = list(layout.routes)
        if layout.events and rng.random() < (0.88 if phase == 0 else 0.95):
            ids = sorted((rid for rid in ids if layout.incident[rid]),
                         key=lambda rid: (-len(layout.incident[rid]), rid))
            ids = ids[:max(80, 3*len(ids)//4)]
        rid = rng.choice(ids)
        generated += 1
        built = candidate(layout, rid, arm, rng)
        if not built:
            continue
        new, index, family = built
        # Equal numbers of proposed changes assessed by the same strict gates.
        attempted += 1
        result = layout.test(new, arm="E4", strict_improve=False)
        if result is None:
            continue
        valid += 1
        delta = result[0]
        energy = delta[0] + .075*delta[1] + .018*delta[2] + .01*delta[3] + .002*delta[4]
        T = (0.39 * (1 - step/.55) + .015) if phase == 0 else 0.0
        if delta >= (0, 0, 0, 0, 0, 0) and (T <= 0 or rng.random() >= math.exp(-max(0., energy)/T)):
            layout.rejections["objective"] += 1
            continue
        if not layout.commit(new, result):
            continue
        accepted += 1
        current = score(layout)
        if current < top:
            top = current
            write_routes(output / "routes_l3d.json", layout.routes, fp)
        history.append(dict(evaluation=offset + attempted, phase=phase + epoch*2, route_id=rid, part=index, family=family,
                            crossings=len(layout.events), delta_crossings=delta[0],
                            delta_length_mm=delta[3], best_crossings=top[0]))
        if accepted % 25 == 0:
            csv_out(output / "optimization_history.csv", history)
    if history:
        csv_out(output / "optimization_history.csv", history)
    aggregated_tally.update(layout.tally)
    aggregated_rejections.update(layout.rejections)
    aggregated_tally.update(previous_runtime.get("tally", {}))
    aggregated_rejections.update(previous_runtime.get("rejections", {}))
    runtime = dict(arm=arm, seed=SEED, epoch=epoch,
                   requested_evaluations=budget+previous_runtime.get("requested_evaluations", 0),
                   actual_evaluations=attempted+previous_runtime.get("actual_evaluations", 0),
                   generation_calls=generated+previous_runtime.get("generation_calls", 0),
                   generated_valid=attempted+previous_runtime.get("generated_valid", 0),
                   flat_legal_scored=valid+previous_runtime.get("flat_legal_scored", 0),
                   accepted=accepted+previous_runtime.get("accepted", 0),
                   seconds=time.perf_counter()-start+previous_runtime.get("seconds", 0),
                   tally=aggregated_tally, rejections=aggregated_rejections,
                   input_fingerprint=fp, identical_start_routes_sha256=source_hash, best_score=top,
                   last_phase_tally=layout.tally, last_phase_rejections=layout.rejections,
                   g6_candidate_cache=dict(g6_pool.cache_info()._asdict()),
                   stop="evaluation budget" if attempted == budget else "candidate generation limit")
    json_out(output / "runtime.json", runtime)
    print(arm, "best", top, "accepted", accepted, "budget", attempted, flush=True)
    return top, arm, runtime


def main(budget, resume=False):
    out = stage("E4")
    start = time.perf_counter()
    with ProcessPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(run_arm, [(arm, budget, resume) for arm in ("E4-A", "E4-B")]))
    # Main arm is the combination family. Both arms remain independently auditable.
    for name in ("routes_l3d.json", "optimization_history.csv"):
        atomic_text(out / name, (out / "E4-B" / name).read_text(encoding="utf-8"))
    json_out(out / "runtime.json", dict(seconds=time.perf_counter()-start, main="E4-B",
                                        arms=[x[2] for x in results],
                                        stop="paired fixed-transition budgets"))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--evaluations", type=int, default=1600)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    main(args.evaluations, args.resume)
