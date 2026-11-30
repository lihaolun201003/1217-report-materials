"""Coverage-first repair of the same-interface planar baseline."""
from __future__ import annotations

from functools import lru_cache
from random import Random

from router import *


def fit_on_planar_bank(job):
    interface, seed, passes = job
    records, ports, fp = frozen()
    rng = Random(seed)
    recs = {i: r for i, r in records.items() if int(r["source_row"]) == interface}
    pid = INTERFACE[interface]
    initial = load_routes(stage("E1") / "checkpoint_initial.json")
    degree = Counter()
    for bad in read_json(stage("E1") / "initial_audit.json")["violations"]:
        degree.update((bad["route_a"], bad["route_b"]))
    order = list(recs)
    rng.shuffle(order)
    order.sort(key=degree.__getitem__)
    choices = [(22., 128., 15.)]
    choices.extend((w, e, r) for r in (15., 18., 22.)
                   for w, e in ((14., 136.), (13., 121.), (28., 137.), (18., 125.),
                                (27., 132.), (22., 128.), (12., 138.), (31., 119.)))
    choices.extend((rng.uniform(12, 34), rng.uniform(116, 138), rng.choice([15., 17., 21.]))
                   for _ in range(28))
    generated, geometry_illegal, evaluated, accepted = 0, 0, 0, 0
    reasons = Counter()
    bank = {}
    chosen = {}
    misses = []
    history = []
    started = time.perf_counter()

    @lru_cache(maxsize=8192)
    def candidate(rid, index):
        nonlocal generated, geometry_illegal
        generated += 1
        if index == 0:
            route = initial[rid]
        elif index < len(choices):
            try:
                route = make_route(recs[rid], ports, pid, *choices[index])
            except ValueError:
                geometry_illegal += 1
                reasons["fillet_fit"] += 1
                return None
        else:
            source = initial[rid]
            rng_local = Random(seed * 100000 + rid * 50 + index)
            pose = g6.dissect_route(source)
            frame, specs, _ = g6.enumerate_specs(pose, source, phase=rng_local.random())
            picked = rng_local.sample(specs, min(len(specs), 12))
            built = g6.build_bodies(frame, picked, max_build=12, rng=rng_local, self_check=True)
            if not built:
                geometry_illegal += 1
                reasons["multi_arc_build"] += 1
                return None
            route = g6.with_body(source, pose, built[0][2])
            if route is None:
                geometry_illegal += 1
                reasons["pose"] += 1
                return None
        return route, next(iter(by_height(route).values()))

    @lru_cache(maxsize=240000)
    def pair(first, fchoice, second, schoice):
        nonlocal evaluated
        evaluated += 1
        a, b = candidate(first, fchoice), candidate(second, schoice)
        result = d56.evaluate_pair(a[1], b[1], clearance=CLEARANCE, policy="strict")
        if result is None or result["valid"]:
            return ()
        return tuple(item["kind"] for item in result["violations"])

    def blockers(rid, index, cap=1):
        if candidate(rid, index) is None:
            return {rid}
        failed = set()
        for other, selected in chosen.items():
            if rid == other:
                continue
            args = (rid, index, other, selected) if rid < other else (other, selected, rid, index)
            kinds = pair(*args)
            if kinds:
                reasons.update(kinds)
                failed.add(other)
                if len(failed) >= cap:
                    break
        return failed

    # Insert low conflict-degree routes first. Reroute each unresolved route,
    # then try covered-route replacement and reinsertion in later sweeps.
    active_order = order
    best_count = 0
    for lap in range(passes):
        deferred = []
        for rid in active_order:
            try_ids = list(range(len(choices) + 5))
            if lap:
                rng.shuffle(try_ids)
            for index in try_ids:
                if not blockers(rid, index):
                    chosen[rid] = index
                    accepted += 1
                    break
            else:
                deferred.append(rid)
        if len(chosen) > best_count:
            best_count = len(chosen)
            bank = chosen.copy()
        if not deferred:
            history.append(dict(pass_index=lap, routed=len(chosen), unresolved=0, evaluated=evaluated))
            break
        if lap % 2 == 0:
            for rid in deferred:
                indices = list(range(len(choices) + 5))
                rng.shuffle(indices)
                for index in indices:
                    clashes = blockers(rid, index, cap=2)
                    if len(clashes) != 1 or rid in clashes:
                        continue
                    other = next(iter(clashes))
                    moved = chosen.pop(other)
                    chosen[rid] = index
                    alternates = [v for v in indices if v != moved]
                    for new in alternates:
                        if not blockers(other, new):
                            chosen[other] = new
                            accepted += 2
                            break
                    else:
                        del chosen[rid]
                        chosen[other] = moved
                    if rid in chosen:
                        break
        if len(chosen) > best_count:
            best_count = len(chosen)
            bank = chosen.copy()
        history.append(dict(pass_index=lap, routed=len(chosen), unresolved=len(recs) - len(chosen),
                            evaluated=evaluated))
        print("E1 bank", interface, seed, history[-1], flush=True)
        active_order = [rid for rid in recs if rid not in chosen]
        rng.shuffle(active_order)

    for rid in recs.keys() - bank.keys():
        misses.append(dict(route_id=rid, reason="strict_D56_conflict_in_searched_R15_candidate_domain"))
    output = stage("E1") / "search" / str(interface) / str(seed)
    routes = {rid: candidate(rid, pick)[0] for rid, pick in bank.items()}
    write_routes(output / "routes_l3d.json", routes, fp, misses)
    csv_out(output / "optimization_history.csv", history)
    runtime = dict(seed=seed, interface=interface, generated=generated, geometry_illegal=geometry_illegal,
                   pair_evaluations=evaluated, cached_pair_evaluations=pair.cache_info().hits,
                   accepted=accepted, elapsed_seconds=time.perf_counter() - started, reject_reasons=reasons)
    json_out(output / "runtime.json", runtime)
    return routes, misses, runtime


def main():
    _, _, fp = frozen()
    started = time.perf_counter()
    out = stage("E1")
    combined, failed, runtimes = {}, [], []
    jobs = [(1, 51101, 4), (1, 51103, 4), (2, 51102, 4), (2, 51104, 4)]
    best = {}
    with ProcessPoolExecutor(max_workers=len(jobs)) as pool:
        for routes, misses, runtime in pool.map(fit_on_planar_bank, jobs):
            interface = runtime["interface"]
            if interface not in best or len(routes) > len(best[interface][0]):
                best[interface] = routes, misses, runtime
    for routes, misses, runtime in best.values():
        combined.update(routes)
        failed.extend(misses)
        runtimes.append(runtime)
    write_routes(out / "routes_l3d.json", combined, fp, sorted(failed, key=lambda r: r["route_id"]))
    csv_out(out / "optimization_history.csv", runtimes)
    json_out(out / "runtime.json", dict(seconds=time.perf_counter() - started, selected=runtimes,
                                        stop="four independent bank budgets finished"))
    print("E1 coverage", len(combined), "missing", len(failed), flush=True)


if __name__ == "__main__":
    main()
