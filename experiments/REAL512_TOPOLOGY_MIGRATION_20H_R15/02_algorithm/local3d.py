"""Incremental strict event scoring and Native3D local excursion search."""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations
import math
import time

from router import *
from four_side_1024.fanout1024.native3d import excursion2


def event_key(a, b, z, x, y):
    return (min(a, b), max(a, b), round(z, 9), round(x, 5), round(y, 5))


class Layout:
    """An atomic replacement view over D56 prepared flats and the Native3D world."""

    def __init__(self, routes):
        self.routes = routes.copy()
        self.groups = defaultdict(dict)
        self.prepared = {}
        self.world = World(STACK, clearance=native.MIN_3D_CLEARANCE_MM)
        self.rejections = Counter()
        self.tally = Counter()
        for rid, route in self.routes.items():
            self.world.add_route(route)
            self.prepared[rid] = by_height(route)
            for z, prepared in self.prepared[rid].items():
                self.groups[z][rid] = prepared
        bad, crossings, _ = flat_audit(self.routes)
        if bad:
            raise ValueError(f"Input has {len(bad)} strict D56 violations")
        self.events = {event_key(c["route_a"], c["route_b"], c["z_mm"], c["x"], c["y"]):
                       c["angle_deg"] for c in crossings}
        self.incident = defaultdict(set)
        for key in self.events:
            self.incident[key[0]].add(key)
            self.incident[key[1]].add(key)
        self.pair_total = Counter(key[:2] for key in self.events)

    def test(self, route, arm="E3", strict_improve=True):
        rid = route["route_id"]
        self.tally["route_evaluations"] += 1
        prepared = by_height(route)
        events = {}
        for z, first in prepared.items():
            old_flat = self.prepared[rid].get(z)
            if old_flat is not None and [p.raw for p in old_flat.prims] == [p.raw for p in first.prims]:
                self.tally["unchanged_height_cache_hits"] += 1
                events.update((key, self.events[key]) for key in self.incident[rid] if key[2] == z)
                continue
            for other, second in self.groups[z].items():
                if rid == other:
                    continue
                self.tally["pair_evaluations"] += 1
                result = d56.evaluate_pair(first, second, clearance=CLEARANCE, policy="strict")
                if result is None:
                    continue
                if not result["valid"]:
                    self.rejections.update(item["kind"] for item in result["violations"])
                    return None
                for event in result["crossings"]:
                    x, y = event["point"]
                    events[event_key(rid, other, z, x, y)] = math.degrees(math.asin(event["sine"]))
        old = self.incident[rid]
        before = self.routes[rid]
        d_events = len(events) - len(old)
        removed, added = set(old) - events.keys(), events.keys() - old
        d_pairs = len({k[:2] for k in events}) - len({k[:2] for k in old})
        changed = Counter()
        changed.update(x[0] if x[1] == rid else x[1] for x in added)
        changed.subtract(x[0] if x[1] == rid else x[1] for x in removed)
        changed[rid] = d_events
        old_worst = max(map(len, self.incident.values()), default=0)
        new_worst = max((len(self.incident[x]) + changed[x] for x in self.routes), default=0)
        d_length = route["length_mm"] - before["length_mm"]
        d_transition = route["n_transitions"] - before["n_transitions"]
        d_arcs = sum(p["kind"] == "arc" for part in route["parts"]
                     for p in part.get("primitives", [])) - sum(
                         p["kind"] == "arc" for part in before["parts"]
                         for p in part.get("primitives", []))
        d_bend = sum(abs(p["sweep"]) for part in route["parts"]
                     for p in part.get("primitives", []) if p["kind"] == "arc") - sum(
                         abs(p["sweep"]) for part in before["parts"]
                         for p in part.get("primitives", []) if p["kind"] == "arc")
        score = (d_events, d_pairs, new_worst - old_worst, round(d_length, 9),
                 d_transition if arm == "E3" else d_arcs, round(d_bend, 10))
        if strict_improve and score >= (0, 0, 0, 0, 0, 0):
            self.rejections["objective"] += 1
            return None
        return score, prepared, events

    def commit(self, route, result):
        rid = route["route_id"]
        bad = native.check_structure([route], MODEL, frozen_ports)["violations"]
        if bad:
            self.rejections.update(item["kind"] for item in bad)
            return False
        self.tally["world_evaluations"] += 1
        self.world.ignore_route(rid)
        try:
            violations = self.world.check_route(route, check_self=True)
        finally:
            self.world.restore_route(rid)
        if violations:
            self.rejections.update(item["kind"] for item in violations)
            return False
        self.world.replace_route(rid, route)
        self.routes[rid] = route
        _, prepared, events = result
        self.tally["accepted"] += 1
        for z in self.prepared[rid]:
            del self.groups[z][rid]
        for z, p in prepared.items():
            self.groups[z][rid] = p
        self.prepared[rid] = prepared
        for key in tuple(self.incident[rid]):
            del self.events[key]
            self.pair_total[key[:2]] -= 1
            for v in key[:2]:
                self.incident[v].discard(key)
        for key, angle in events.items():
            self.events[key] = angle
            self.pair_total[key[:2]] += 1
            for v in key[:2]:
                self.incident[v].add(key)
        return True


frozen_ports = None


def arc_positions(primitives, events):
    prepared = d56.prepare_route(primitives)
    offsets = []
    for key in events:
        xy = key[-2:]
        distances = []
        for i, prim in enumerate(prepared.prims):
            parameter = min(1., max(0., prim.parameter(xy)))
            pos = prim.point(parameter)
            distances.append((math.dist(xy, pos), prepared.offsets[i] + prim.length * parameter))
        distance, arclength = min(distances)
        if distance < 2e-5:
            offsets.append(arclength)
    return sorted(set(offsets))


def windows(primitives, points, footprint, radius_index):
    total = path3d.path_length(primitives)
    lines = path3d.straight_intervals(primitives)
    for lo, hi in points:
        for margin in (0.55, 1.45, 2.6) if radius_index == 0 else (0.8, 2.0):
            starts, stops = [], []
            for a, b, _ in lines:
                left = min(lo - footprint - margin, b - footprint - 0.02)
                right = max(hi + footprint + margin, a + footprint + 0.02)
                if left > max(a + 0.02, 0.08):
                    starts.append(left)
                if right < min(b - 0.02, total - 0.08):
                    stops.append(right)
            if starts and stops:
                begin, end = max(starts), min(stops)
                if end - begin <= 65.0 and end - begin > 2.0 * footprint + 1.01:
                    yield begin, end


def search_windows(layout, rid, lap):
    route = layout.routes[rid]
    if route["n_transitions"] != 2:
        return
    body = route["parts"][2]
    z = body["z_mm"]
    prims = body["primitives"]
    points = arc_positions(prims, [k for k in layout.incident[rid] if k[2] == round(z, 9)])
    if not points:
        return
    adjacent = [(points[i], points[j]) for i in range(len(points))
                for j in range(i, min(i + 7, len(points))) if points[j] - points[i] < 20.0]
    adjacent.sort(key=lambda q: (-(sum(q[0] <= p <= q[1] for p in points)), q[1] - q[0]))
    candidate_heights = sorted((value for value in HEIGHT.values() if abs(value - z) > 1e-9),
                               key=lambda value: (int(round(abs(z - value) / 0.05)),
                                                  len(layout.groups[value]), value))
    seen = set()
    for dz_index, target in enumerate(candidate_heights[:min(4 + 2 * lap, 12)]):
        footprint = transition.transition_footprint(target - z)
        for a, b in windows(prims, adjacent[:min(15, 5 + 2 * lap)], footprint, dz_index):
            signature = (round(a, 6), round(b, 6), target)
            if signature in seen:
                continue
            seen.add(signature)
            layout.tally["generated"] += 1
            try:
                yield excursion2.insert_excursion_general(route, 2, a, b, target)["route"]
            except ValueError as error:
                layout.rejections[str(error).split("(")[0].strip()] += 1


def main(budget, resume=False):
    global frozen_ports
    records, frozen_ports, fp = frozen()
    out = stage("E3")
    source = stage("E2") / "routes_l3d.json"
    checkpoint = out / "routes_l3d.json"
    if resume and checkpoint.exists():
        source = checkpoint
    layout = Layout(load_routes(source))
    old = read_csv(out / "optimization_history.csv") if resume and checkpoint.exists() else []
    prior_laps = max((int(r["round"]) for r in old), default=-1) + 1
    started = time.perf_counter()
    for lap in range(prior_laps, prior_laps + 6):
        change = 0
        order = sorted(layout.routes, key=lambda r: (-len(layout.incident[r]), r))
        for rid in order:
            if time.perf_counter() - started > budget:
                break
            if not layout.incident[rid]:
                continue
            candidates = []
            for index, route in enumerate(search_windows(layout, rid, lap)):
                if index >= min(22 + 7 * lap, 55):
                    break
                result = layout.test(route)
                if result is not None:
                    candidates.append((result[0], route, result))
                    if result[0][0] < -3:
                        break
            for score, route, result in sorted(candidates, key=lambda row: row[0]):
                before = set(layout.incident[rid])
                if not layout.commit(route, result):
                    continue
                after = layout.incident[rid]
                change += 1
                old.append(dict(round=lap, route_id=rid, crossings=len(layout.events),
                                removed_events=len(before - after), added_events=len(after - before),
                                delta_length_mm=score[3], delta_transitions=score[4],
                                removed=json.dumps(sorted(before - after)),
                                added=json.dumps(sorted(after - before)), excursion=route["excursions"][-1]))
                if change % 12 == 0:
                    write_routes(checkpoint, layout.routes, fp)
                    csv_out(out / "optimization_history.csv", old)
                break
        print("E3 round", lap, "accepted", change, "crossings", len(layout.events),
              "tally", dict(layout.tally), "seconds", round(time.perf_counter() - started), flush=True)
        write_routes(checkpoint, layout.routes, fp)
        csv_out(out / "optimization_history.csv", old)
        if (not change and lap >= 2) or time.perf_counter() - started > budget:
            break
    previous = read_json(out / "runtime.json") if resume and (out / "runtime.json").exists() else {}
    for key, count in previous.get("tally", {}).items():
        layout.tally[key] += count
    layout.rejections.update(previous.get("rejections", {}))
    elapsed = time.perf_counter() - started
    json_out(out / "runtime.json", dict(seconds=elapsed + previous.get("seconds", 0),
                                        latest_seconds=elapsed, tally=layout.tally,
                                        rejections=layout.rejections, budget_seconds=budget,
                                        stop="wall budget" if elapsed >= budget else "completed hotspot rounds"))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--seconds", type=float, default=150)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    main(args.seconds, args.resume)
