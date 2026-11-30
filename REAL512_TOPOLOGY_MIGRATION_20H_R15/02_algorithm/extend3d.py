"""Continue from the best E3 checkpoint with disjoint excursions and rail moves."""
from __future__ import annotations

import local3d as local
from local3d import *


def extra_candidates(layout, rid, records, ports, sweep):
    route = layout.routes[rid]
    transitions = route["n_transitions"]
    if transitions == 0 or transitions > 6:
        return
    parts = route["parts"]
    zs = sorted(HEIGHT.values())
    for j in range(2, len(parts) - 2, 2):
        # Do not nest an excursion inside the middle plateau of an earlier one.
        if any(e["middle_part_index"] == j for e in route.get("excursions", [])):
            continue
        part = parts[j]
        z = part["z_mm"]
        prims = part["primitives"]
        hits = arc_positions(prims, [e for e in layout.incident[rid] if e[2] == round(z, 9)])
        if not hits:
            continue
        ranges = sorted({(a, b) for a in hits for b in hits if 0 <= b-a <= 16.0},
                        key=lambda p: (-sum(p[0] <= h <= p[1] for h in hits), p[1]-p[0]))
        target_heights = sorted((other for other in zs if abs(z-other) > 0.02),
                                key=lambda h: (round(abs(h-z), 3), len(layout.groups[h]), h))
        for k, other in enumerate(target_heights[:5 + sweep]):
            footprint = transition.transition_footprint(other - z)
            for s0, s1 in windows(prims, ranges[:4], footprint, k):
                layout.tally["generated"] += 1
                try:
                    proposal = local.excursion2.insert_excursion_general(route, j, s0, s1, other)["route"]
                except ValueError:
                    layout.rejections["invalid_excursion_anchor"] += 1
                    continue
                entries = proposal["excursions"]
                for entry in entries[:-1]:
                    for key in ("up_part_index", "middle_part_index", "down_part_index",
                                "prefix_part_index", "suffix_part_index", "body_part_index"):
                        if entry[key] > j or (entry[key] == j and key == "suffix_part_index"):
                            entry[key] += 4
                yield "local_excursion", proposal
    if transitions == 2:
        for pid in sorted(HEIGHT, key=lambda p: abs(HEIGHT[p] - route["target_z_mm"])):
            if pid == route["target_layer"]:
                continue
            layout.tally["generated"] += 1
            try:
                proposal = make_route(records[rid], ports, pid)
            except ValueError:
                layout.rejections["reheight_fit"] += 1
                continue
            yield "whole_route_reheight", proposal


def main(seconds):
    records, local.frozen_ports, fp = frozen()
    out = stage("E3")
    base = out / "routes_l3d.json"
    layout = Layout(load_routes(base))
    old = read_csv(out / "optimization_history.csv")
    runtime = read_json(out / "runtime.json")
    first_round = max(int(r["round"]) for r in old) + 1
    started = time.perf_counter()
    for lap in range(first_round, first_round + 5):
        changes = 0
        order = sorted(layout.routes, key=lambda r: (-len(layout.incident[r]), r))
        limit = 30 + (lap - first_round) * 10
        for rid in order:
            if time.perf_counter() - started >= seconds:
                break
            if not layout.incident[rid]:
                continue
            options = []
            for i, (move, route) in enumerate(extra_candidates(layout, rid, records, local.frozen_ports,
                                                                 lap - first_round)):
                if i >= limit:
                    break
                result = layout.test(route)
                if result is not None and result[0][0] < 0:
                    options.append((result[0], move, route, result))
                    if result[0][0] < -3:
                        break
            for score, move, route, result in sorted(options, key=lambda option: option[0]):
                before = set(layout.incident[rid])
                issues = native.check_native_metadata([route], MODEL, {rid: route})["violations"]
                if issues:
                    layout.rejections.update(v["kind"] for v in issues)
                    continue
                if not layout.commit(route, result):
                    continue
                after = layout.incident[rid]
                changes += 1
                old.append(dict(round=lap, route_id=rid, move=move, crossings=len(layout.events),
                                removed_events=len(before - after), added_events=len(after - before),
                                delta_length_mm=score[3], delta_transitions=score[4],
                                removed=json.dumps(sorted(before - after)),
                                added=json.dumps(sorted(after - before)),
                                excursion=(route.get("excursions") or [None])[-1]))
                if changes % 12 == 0:
                    write_routes(base, layout.routes, fp)
                    csv_out(out / "optimization_history.csv", old)
                break
        write_routes(base, layout.routes, fp)
        csv_out(out / "optimization_history.csv", old)
        print("E3 extended round", lap, "accepted", changes, "crossings", len(layout.events),
              "time", round(time.perf_counter()-started), flush=True)
        if changes == 0 or time.perf_counter() - started >= seconds:
            break
    runtime["seconds"] += time.perf_counter() - started
    runtime["extra_seconds"] = runtime.get("extra_seconds", 0) + time.perf_counter() - started
    runtime["tally"] = dict(Counter(runtime["tally"]) + layout.tally)
    runtime["rejections"] = dict(Counter(runtime["rejections"]) + layout.rejections)
    runtime["stop"] = "initial and extended hotspot budgets"
    json_out(out / "runtime.json", runtime)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--seconds", type=float, default=120)
    args = parser.parse_args()
    main(args.seconds)
