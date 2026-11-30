"""Refine failure hotspots from the best legal E1 checkpoint."""
from __future__ import annotations

from multiarc import local_s_shape
from router import *


def make_free_angle(base, rng, blocker=None, epoch=1):
    part = base["parts"][0]
    old = part["primitives"]
    a, b = old[0]["p0"], old[-1]["p1"]
    if epoch >= 3 and rng.random() < .52:
        # Close ranks sometimes need a short steep bend to clear the
        # geometric crossing test. Vary the position and size of this window.
        span = rng.uniform(5., 68.)
        center = rng.uniform(10 + span/2, 140 - span/2)
        if blocker and rng.random() < .55:
            center = min(140-span/2, max(10+span/2, blocker[0] + rng.uniform(-19, 19)))
        geometry = fillet(a, b, center-span/2, center+span/2, RADIUS)
    elif rng.random() < .32:
        events = [(0, 0, 0, *blocker)] if blocker else []
        geometry = local_s_shape(old, events, rng)
        if geometry is None:
            return None
    else:
        west, east = rng.uniform(7., 40.), rng.uniform(110., 143.)
        left, right = (west, east) if a[0] < b[0] else (east, west)
        if rng.random() < .48:
            geometry = fillet(a, b, west, east, rng.uniform(15., 21.))
        else:
            f = rng.uniform(.28, .72)
            x = left + f*(right-left)
            y = min(145., max(5., a[1] + f*(b[1]-a[1]) + rng.uniform(-9, 9)))
            geometry = planar.fillet_polyline([a, (left,a[1]), (x,y), (right,b[1]), b], RADIUS)
    if not layer2d._inside_board(geometry):
        return None
    return g6.with_body(base, g6.dissect_route(base), geometry)


def search_bank(job):
    row, budget, epoch, rounds = job
    records, ports, fp = frozen()
    output = stage("E1")
    base = load_routes(output / "checkpoint_initial.json")
    current = {rid:r for rid, r in load_routes(output / "routes_l3d.json").items() if r["source_row"] == row}
    prepared = {rid: next(iter(by_height(r).values())) for rid, r in current.items()}
    candidates = [rid for rid,r in records.items() if r["source_row"] == str(row) and rid not in current]
    rng = random.Random(51110 + row + 20*(epoch-1))
    initial_bad = read_json(output / "initial_audit.json")["violations"]
    hints = defaultdict(list)
    for v in initial_bad:
        if v["x"] is not None:
            point = v["x"], v["y"]
            hints[v["route_a"]].append((v["route_b"], point))
            hints[v["route_b"]].append((v["route_a"], point))
    tally, reasons = Counter(), Counter()
    history = []
    started = time.perf_counter()

    def generated(rid):
        tally["generated"] += 1
        try:
            guess = rng.choice(hints[rid])[1] if hints[rid] else None
            route = make_free_angle(base[rid], rng, guess, epoch)
        except ValueError:
            reasons["fillet_fit"] += 1
            return None, None
        if route is None:
            reasons["missing_geometry"] += 1
            return None, None
        tally["valid_geometry_candidate"] += 1
        return route, next(iter(by_height(route).values()))

    def failures(rid, cand, max_count):
        known = [other for other, _ in hints[rid] if other in prepared]
        trial_order = dict.fromkeys(known + list(prepared))
        found = []
        for other in trial_order:
            if rid == other:
                continue
            tally["pair_evaluations"] += 1
            trial = d56.evaluate_pair(cand, prepared[other], clearance=CLEARANCE, policy="strict")
            if trial is not None and not trial["valid"]:
                reasons.update(v["kind"] for v in trial["violations"])
                found.append(other)
                if len(found) == max_count:
                    break
        return found

    initial_count = len(current)
    for n in range(rounds):
        rng.shuffle(candidates)
        got = 0
        for rid in candidates:
            if rid in current:
                continue
            if time.perf_counter() - started > budget:
                break
            swaps = []
            for attempt in range(44*epoch + 16*n):
                route, box = generated(rid)
                if route is None:
                    continue
                blockers = failures(rid, box, 2)
                if not blockers:
                    current[rid], prepared[rid] = route, box
                    got += 1
                    break
                if len(blockers) == 1 and len(swaps) < 4:
                    swaps.append((route, box, blockers[0]))
            if rid in current:
                continue
            for route, box, other in swaps:
                prior = prepared.pop(other)
                prepared[rid] = box
                for _ in range(19*epoch + 6*n):
                    alt, alt_box = generated(other)
                    if alt and not failures(other, alt_box, 1):
                        current[rid], current[other], prepared[other] = route, alt, alt_box
                        tally["swap_accepts"] += 1
                        got += 1
                        break
                if rid in current:
                    break
                del prepared[rid]
                prepared[other] = prior
        history.append(dict(round=n, accepted_in_round=got, routed=len(current), **tally))
        print("E1 polish bank", row, history[-1], flush=True)
        if time.perf_counter() - started > budget or len(current) == 256:
            break
    elapsed = time.perf_counter() - started
    return row, current, dict(seed=51110+row+20*(epoch-1), interface=row, epoch=epoch, initial_routed=initial_count,
                              routed=len(current), seconds=elapsed, tally=tally, rejections=reasons,
                              history=history)


def main(seconds, epoch, rounds):
    records, _, fp = frozen()
    out = stage("E1")
    started = time.perf_counter()
    with ProcessPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(search_bank, [(1,seconds,epoch,rounds),(2,seconds,epoch,rounds)]))
    merged = {rid:r for _, bank, _ in results for rid,r in bank.items()}
    prior_stats = read_json(out / "runtime.json")
    failed = [dict(route_id=rid, reason="strict_D56_conflict_in_searched_R15_candidate_domain")
              for rid in sorted(records.keys() - merged.keys())]
    for interface, bank, info in results:
        target = out / "polish" / f"epoch_{epoch}" / str(interface)
        write_routes(target / "routes_l3d.json", bank, fp)
        csv_out(target / "optimization_history.csv", info["history"])
        json_out(target / "runtime.json", info)
    bad, events, _ = flat_audit(merged)
    if bad:
        raise ValueError(f"Polished E1 geometry failed strict audit: {len(bad)}")
    write_routes(out / "routes_l3d.json", merged, fp, failed)
    prior_stats["seconds"] += time.perf_counter() - started
    prior_stats.setdefault("polish_epochs", []).extend(info for _,_,info in results)
    prior_stats["polish"] = [info for _,_,info in results]
    prior_stats["stop"] = "initial bank budgets and two additional coverage-first hotspot searches"
    json_out(out / "runtime.json", prior_stats)
    csv_out(out / "optimization_history.csv", prior_stats["selected"] + [
        {"interface": row, "seed": info["seed"], "elapsed_seconds": info["seconds"],
         "routed": info["routed"], **info["tally"]} for row, _, info in results])
    print("E1 polished coverage", len(merged), "events", len(events), flush=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--seconds", type=float, default=110)
    parser.add_argument("--epoch", type=int, default=1)
    parser.add_argument("--rounds", type=int, default=4)
    args = parser.parse_args()
    main(args.seconds, args.epoch, args.rounds)
