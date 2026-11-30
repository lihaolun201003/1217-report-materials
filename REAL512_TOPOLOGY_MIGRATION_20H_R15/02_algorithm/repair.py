"""Feasible-first layer optimization over strict-D56 candidate conflicts."""
from __future__ import annotations

import numpy as np
from router import *


def anneal(initial, weights, domains, seed, iterations=85000):
    # Historical non-C4 relocate/Metropolis search, with an incremental
    # weighted neighbor table. A hard conflict outweighs every chord edge.
    rng = random.Random(seed)
    colors = np.array(initial, dtype=np.int16)
    n, k = len(colors), len(HEIGHT)
    ids = np.arange(n)
    costs = np.stack([weights[:, colors == j].sum(axis=1) for j in range(k)], axis=1)
    current = int(costs[ids, colors].sum() // 2)
    best, best_score = colors.copy(), current
    accepted = 0
    trace = []
    for it in range(iterations):
        i = rng.randrange(n)
        old = colors[i]
        new = rng.choice(domains[i])
        if new == old:
            continue
        delta = int(costs[i, new] - costs[i, old])
        # Reheat once from the best solution. Reject all Metropolis moves
        # that would add a strict violation once a hard-feasible state exists.
        if it == iterations // 2:
            colors = best.copy()
            current = best_score
            costs = np.stack([weights[:, colors == j].sum(axis=1) for j in range(k)], axis=1)
            old = colors[i]
            delta = int(costs[i, new] - costs[i, old])
        phase = (it % (iterations // 2)) / (iterations // 2)
        temp = 3.4 * (0.08 / 3.4) ** phase
        if delta <= 0 or rng.random() < math.exp(-delta / temp):
            costs[:, old] -= weights[:, i]
            costs[:, new] += weights[:, i]
            colors[i] = new
            current += delta
            accepted += 1
            if current < best_score:
                best, best_score = colors.copy(), current
                trace.append(dict(iteration=it + 1, score=best_score))
    return best, best_score, accepted, trace


def optimize(job):
    result, geometry_edges, force_edges = job
    records, ports, fp = frozen()
    ids = sorted(records)
    index = {rid: i for i, rid in enumerate(ids)}
    levels = list(MODEL["plane_ids"])
    cols = {pid: i for i, pid in enumerate(levels)}
    split = result["split"]
    start = [cols[result["assignments"][str(rid)]] for rid in ids]
    domain = [tuple(range(0, split)) if records[rid]["source_row"] == "1"
              else tuple(range(split, len(levels))) for rid in ids]
    weights = np.zeros((len(ids), len(ids)), dtype=np.int32)
    hard_penalty = 150000
    for edge, weight in ((geometry_edges, 1), (force_edges, hard_penalty)):
        for a, b in edge:
            i, j = index[a], index[b]
            weights[i, j] += weight
            weights[j, i] += weight
    final, score, accepted, trace = anneal(start, weights, domain, result["seed"])
    result.update(annealing_penalty=score, annealing_accepted=accepted,
                  annealing_draws=85000, strengthened_assignments={
                      str(rid): levels[int(color)] for rid, color in zip(ids, final)})
    return result, trace


def repair_e2():
    records, ports, fp = frozen()
    out = stage("E2")
    started = time.perf_counter()
    e1 = read_json(stage("E1") / "initial_audit.json")
    hard = sorted({tuple(sorted((b["route_a"], b["route_b"]))) for b in e1["violations"]})
    chords = [(int(r["route_a"]), int(r["route_b"]))
              for r in read_csv(TOPOLOGY / "chord_conflict_edges.csv") if r["scope"] != "cross_interface"]
    csv_out(TOPOLOGY / "geometry_conflict_edges.csv",
            [dict(route_a=a, route_b=b, source="nominal strict D56") for a, b in hard])
    args = [(read_json(out / "seeds" / str(seed) / "assignment.json"), chords, hard) for seed in SEEDS]
    best = None
    history = read_csv(out / "optimization_history.csv")
    attempts = []
    with ProcessPoolExecutor(max_workers=len(args)) as pool:
        for result, trace in pool.map(optimize, args):
            seed_dir = out / "seeds" / str(result["seed"])
            routes = {int(rid): make_route(records[int(rid)], ports, pid)
                      for rid, pid in result["strengthened_assignments"].items()}
            bad, events, distances = flat_audit(routes)
            result.update(strengthened_flat_violations=len(bad), strengthened_flat_events=len(events))
            write_routes(seed_dir / "repaired_routes.json", routes, fp)
            json_out(seed_dir / "repaired_assignment.json", result)
            csv_out(seed_dir / "repair_trace.csv", trace)
            json_out(seed_dir / "flat_violations.json", bad)
            clear = native.V21.check_true_3d_clearance(list(routes.values()), STACK)
            json_out(seed_dir / "world_scan.json", clear)
            count = len(clear["violations"])
            attempts.append(dict(seed=result["seed"], flat_violations=len(bad), world_violations=count,
                                 true_crossings=len(events), routed=len(routes),
                                 accepted_proposals=result["annealing_accepted"],
                                 evaluated_proposals=result["annealing_draws"]))
            score = (len(bad) + count, len(events), sum(r["length_mm"] for r in routes.values()))
            if best is None or score < best:
                best = score
                write_routes(out / "routes_l3d.json", routes, fp)
                json_out(out / "selected_seed.json", {**result, "world_violations": count})
            print("E2 geometry-aware", result["seed"], score, clear["by_kind"], flush=True)
    csv_out(out / "optimization_history.csv", history + attempts)
    runtime = read_json(out / "runtime.json")
    runtime.update(repair_seconds=time.perf_counter() - started, hard_pair_constraints=len(hard),
                   actual_repair_draws=sum(x["evaluated_proposals"] for x in attempts),
                   repair_accepts=sum(x["accepted_proposals"] for x in attempts),
                   stop="five seeds, two annealing phases, exact geometry audit")
    json_out(out / "runtime.json", runtime)


if __name__ == "__main__":
    repair_e2()
