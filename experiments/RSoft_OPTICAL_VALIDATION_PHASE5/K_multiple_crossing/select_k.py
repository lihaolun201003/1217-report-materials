"""Select Task K geometry cases from the frozen J inventory; no solver or optical estimates."""
import argparse
import csv
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

OUT = Path(__file__).resolve().parent
J = OUT.parent / "J_real_geometry_crossing"
ROOT = OUT.parents[2]
SCHEMES = ("G4", "variable_radius")
EXPECTED = {"G4": (1283, 1919), "variable_radius": (1266, 1885)}
SHALLOW_DEG = 25.0
K2_SCREEN_UM = 1000.0


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def arm(event, route):
    matches = [name for name in ("a", "b") if event[f"{name}_route_id"] == route]
    if len(matches) != 1:
        raise ValueError(f"Invalid arm for {route}: {event['scheme']}/{event['event_id']}")
    return matches[0]


def station(event, route):
    return float(event[f"{arm(event, route)}_station_mm"])


def pair_id(row):
    return tuple(row[k] for k in ("scheme", "shared_route", "event_1", "event_2"))


def shared_aligned_angle(event, route):
    theta = float(event["theta_b_deg"])
    return theta if arm(event, route) == "a" else -theta


def gap(row):
    return float(row["center_spacing_um"])


def max_angle(row):
    return max(float(row["angle_deg_1"]), float(row["angle_deg_2"]))


def check_rosters(events, pairs):
    event_index = {(e["scheme"], e["event_id"]): e for e in events}
    if len(event_index) != len(events):
        raise ValueError("Duplicate event ID within a scheme")
    by_route = defaultdict(list)
    for event in events:
        for name in ("a", "b"):
            by_route[event["scheme"], event[f"{name}_route_id"]].append(event)
    expected = set()
    for (scheme, route), route_events in by_route.items():
        route_events.sort(key=lambda event: station(event, route))
        for before, after in zip(route_events, route_events[1:]):
            expected.add((scheme, route, before["event_id"], after["event_id"]))
    actual = set(map(pair_id, pairs))
    if actual != expected or len(actual) != len(pairs):
        raise ValueError("J pairs disagree with adjacency independently rebuilt from the event inventory")
    for row in pairs:
        scheme, route, before, after = pair_id(row)
        for index, event_id in enumerate((before, after), 1):
            event = event_index[scheme, event_id]
            shared = arm(event, route)
            other = "b" if shared == "a" else "a"
            expected = {
                f"event_{index}_station_mm": float(event[f"{shared}_station_mm"]),
                f"angle_deg_{index}": float(event["angle_deg"]),
                f"native_kappa_shared_mm_inv_{index}": float(event[f"{shared}_kappa_native_mm_inv"]),
                f"native_kappa_other_mm_inv_{index}": float(event[f"{other}_kappa_native_mm_inv"]),
            }
            if row[f"shared_arm_{index}"] != shared or row[f"other_route_{index}"] != event[f"{other}_route_id"]:
                raise ValueError(f"Arm identities disagree for {pair_id(row)}")
            if any(not math.isclose(float(row[k]), v, abs_tol=1e-9) for k, v in expected.items()):
                raise ValueError(f"Event metadata disagree for {pair_id(row)}")
        actual_gap = 1000 * (station(event_index[scheme, after], route) - station(event_index[scheme, before], route))
        if not math.isclose(gap(row), actual_gap, abs_tol=1e-8) or actual_gap <= 0:
            raise ValueError(f"Pair spacing disagrees for {pair_id(row)}")
    return event_index, by_route


def select_pairs(pairs, event_index):
    selected = defaultdict(list)
    scheme_summary = {}
    for scheme in SCHEMES:
        roster = sorted((r for r in pairs if r["scheme"] == scheme), key=lambda row: (gap(row), pair_id(row)))
        shallow = [row for row in roster if max_angle(row) <= SHALLOW_DEG]
        scheme_summary[scheme] = {}
        for label, subset in (("all", roster), ("both_angles_le_25", shallow)):
            summary = {"count": len(subset), "station_spacing_order_statistics_um": {}}
            for percentile in (0, 1, 5, 10, 25, 50, 75, 90, 95, 100):
                rank = round(percentile * (len(subset) - 1) / 100)
                row = subset[rank]
                reason = f"{label}:p{percentile:02d}"
                summary["station_spacing_order_statistics_um"][f"p{percentile:02d}"] = {
                    "spacing_um": gap(row), "rank_1_based": rank + 1, "pair": list(pair_id(row)),
                }
                selected[pair_id(row)].append(reason)
            scheme_summary[scheme][label] = summary
        risk = {
            "minimum_t14_edge_gap": (roster, lambda r: float(r["t14_edge_gap_um"])),
            "smallest_event_angle_then_shortest_spacing": (roster, lambda r: min(float(r[f"angle_deg_{i}"]) for i in (1, 2))),
            "shortest_same_branch": ([r for r in roster if r["other_route_1"] == r["other_route_2"]], gap),
            "shallow_shared_curvature_change": ([
                r for r in shallow if not math.isclose(float(r["native_kappa_shared_mm_inv_1"]),
                                                        float(r["native_kappa_shared_mm_inv_2"]), abs_tol=1e-9)
            ], gap),
            "shallow_both_branch_radii_differ_from_shared": ([
                r for r in shallow if all(
                    not math.isclose(abs(float(r[f"native_kappa_shared_mm_inv_{i}"])),
                                     abs(float(r[f"native_kappa_other_mm_inv_{i}"])), abs_tol=1e-9)
                    for i in (1, 2)
                )
            ], gap),
        }
        for reason, (rows, criterion) in risk.items():
            if rows:
                row = min(rows, key=lambda r: (criterion(r), gap(r), pair_id(r)))
                selected[pair_id(row)].append(reason)
        by_local_direction = defaultdict(list)
        for row in shallow:
            _, route, first, second = pair_id(row)
            directions = tuple(
                "CCW" if shared_aligned_angle(event_index[scheme, index], route) > 0 else "CW"
                for index in (first, second)
            )
            by_local_direction[directions].append(row)
        for directions, rows in sorted(by_local_direction.items()):
            selected[pair_id(rows[0])].append("shortest_shallow_branch_order_" + "_then_".join(directions))
    nominated = {
        ("G4", "417", "341", "342"): "planned_K1_short_shallow",
        ("G4", "432", "341", "347"): "triangle_third_side",
        ("G4", "435", "347", "342"): "triangle_second_side",
        ("G4", "623", "652", "653"): "planned_K2_three_consecutive",
        ("G4", "623", "653", "656"): "planned_K2_three_consecutive",
    }
    by_id = set(map(pair_id, pairs))
    if not nominated.keys() <= by_id:
        raise ValueError("A nominated pilot was not found in the verified J adjacency")
    for key, reason in nominated.items():
        selected[key].append(reason)
    return selected, scheme_summary


def chain_cases(scheme, by_route, event_count):
    cases = []
    for (route_scheme, route), events in by_route.items():
        if route_scheme != scheme:
            continue
        stations = [station(event, route) for event in events]
        branches = [event["b_route_id"] if arm(event, route) == "a" else event["a_route_id"] for event in events]
        for i in range(len(events) - event_count + 1):
            stop = i + event_count
            gaps = [(stations[j + 1] - stations[j]) * 1000 for j in range(i, stop - 1)]
            cases.append({
                "route": route, "events": [e["event_id"] for e in events[i:stop]],
                "other_routes": branches[i:stop], "center_gaps_um": gaps,
                "angles_deg": [float(e["angle_deg"]) for e in events[i:stop]],
                "maximum_gap_um": max(gaps), "span_um": sum(gaps),
            })
    return sorted(cases, key=lambda row: (row["maximum_gap_um"], row["span_um"], int(row["route"]), row["events"]))


def triangle_cases(scheme, pairs, event_index):
    edges = defaultdict(list)
    for (event_scheme, event_id), event in event_index.items():
        if event_scheme == scheme:
            edges[tuple(sorted((event["a_route_id"], event["b_route_id"])))].append(event)
    triangles = {}
    for row in pairs:
        if row["scheme"] != scheme or row["other_route_1"] == row["other_route_2"]:
            continue
        scheme, route, first_id, second_id = pair_id(row)
        first_branch, second_branch = row["other_route_1"], row["other_route_2"]
        for third in edges[tuple(sorted((first_branch, second_branch)))]:
            events = [event_index[scheme, first_id], event_index[scheme, second_id], third]
            event_ids = sorted((event["event_id"] for event in events), key=int)
            gaps = {
                route: gap(row),
                first_branch: 1000 * abs(station(events[0], first_branch) - station(third, first_branch)),
                second_branch: 1000 * abs(station(events[1], second_branch) - station(third, second_branch)),
            }
            triangles[tuple(event_ids)] = {
                "routes": sorted(gaps, key=int), "events": event_ids, "route_leg_gaps_um": gaps,
                "maximum_leg_gap_um": max(gaps.values()),
                "angles_deg_by_event": {event["event_id"]: float(event["angle_deg"]) for event in events},
            }
    return sorted(triangles.values(), key=lambda row: (row["maximum_leg_gap_um"], row["events"]))


def downstream_cases(scheme, by_route, routes, kind):
    candidates = []
    for (event_scheme, route), events in by_route.items():
        if event_scheme != scheme:
            continue
        pieces = routes[scheme][int(route)].pieces
        for event in events:
            name = arm(event, route)
            event_s = station(event, route)
            token = event[f"{name}_segment"]
            piece_index = next(i for i, piece in enumerate(pieces) if piece.token == token)
            next_index = next((i for i in range(piece_index + 1, len(pieces)) if pieces[i].kind == kind), None)
            if next_index is None:
                continue
            nxt = pieces[next_index]
            distance_um = 1000 * max(0.0, nxt.start - event_s)
            candidates.append({
                "route": route, "event": event["event_id"], "angle_deg": float(event["angle_deg"]),
                "crossing_primitive": token, "crossing_primitive_kind": event[f"{name}_kind"],
                "downstream_primitive": nxt.token, "downstream_primitive_kind": nxt.kind,
                "intervening_piece_count": next_index - piece_index - 1,
                "distance_um_along_increasing_route": distance_um,
            })
    return sorted(candidates, key=lambda row: (row["distance_um_along_increasing_route"], row["route"], row["event"]))


def k2_selection(pairs, event_index, by_route, routes):
    result = {}
    for scheme in SCHEMES:
        triple = chain_cases(scheme, by_route, 3)
        quadruple = chain_cases(scheme, by_route, 4)
        unique_quadruple = [r for r in quadruple if len(set(r["other_routes"])) == 4]
        shallow_three = [r for r in triple if max(r["angles_deg"]) <= SHALLOW_DEG]
        repeated = [row for row in pairs if row["scheme"] == scheme and row["other_route_1"] == row["other_route_2"]]
        repeated.sort(key=lambda row: (gap(row), pair_id(row)))
        triangle = triangle_cases(scheme, pairs, event_index)
        shallow_triangle = [r for r in triangle if max(r["angles_deg_by_event"].values()) <= SHALLOW_DEG]
        lift = downstream_cases(scheme, by_route, routes, "transition")
        arc = downstream_cases(scheme, by_route, routes, "arc")
        line_to_arc = [r for r in arc if r["crossing_primitive_kind"] == "line"]
        result[scheme] = {
            "three_consecutive": {"count": len(triple), "shortest_max_gap": triple[0],
                                    "all_angles_le_25_count": len(shallow_three),
                                    "shallow_shortest_max_gap": next(iter(shallow_three), None)},
            "same_two_routes_adjacent_crossings": {
                "count_oriented_route_occurrences": len(repeated),
                "count_unique_event_pairs": len({tuple(sorted((r["event_1"], r["event_2"]))) for r in repeated}),
                "shortest": dict(repeated[0]) if repeated else None,
            },
            "three_route_triangle_with_at_least_one_adjacent_leg": {
                "count": len(triangle), "shortest_max_leg": next(iter(triangle), None),
                "all_angles_le_25_count": len(shallow_triangle),
                "shallow_shortest_max_leg": next(iter(shallow_triangle), None),
                "max_leg_le_1000_um_count": sum(r["maximum_leg_gap_um"] <= K2_SCREEN_UM for r in triangle),
            },
            "four_consecutive_distinct_branches": {
                "count": len(unique_quadruple), "shortest_max_gap": next(iter(unique_quadruple), None),
            },
            "crossing_then_arc_from_line": {
                "within_1000_um_count_route_occurrences": sum(r["distance_um_along_increasing_route"] <= K2_SCREEN_UM for r in line_to_arc),
                "shortest": next(iter(line_to_arc), None),
                "shortest_angle_le_25": next((r for r in line_to_arc if r["angle_deg"] <= SHALLOW_DEG), None),
            },
            "crossing_then_lift": {
                "within_1000_um_count_route_occurrences": sum(r["distance_um_along_increasing_route"] <= K2_SCREEN_UM for r in lift),
                "shortest": next(iter(lift), None),
                "shortest_angle_le_25": next((r for r in lift if r["angle_deg"] <= SHALLOW_DEG), None),
            },
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Compute and validate without writing")
    args = parser.parse_args()
    handoff_path = J / "K_HANDOFF.json"
    handoff = read_json(handoff_path)
    event_path = J / handoff["geometry_inventory"]
    pair_path = J / handoff["all_adjacent_pair_geometry"]
    events, pairs = read_csv(event_path), read_csv(pair_path)
    event_count = Counter(e["scheme"] for e in events)
    pair_count = Counter(p["scheme"] for p in pairs)
    if len(events) != handoff["counts"]["verified_crossings"] or len(pairs) != handoff["counts"]["adjacent_pairs"]:
        raise ValueError("J handoff total counts changed")
    if {scheme: (event_count[scheme], pair_count[scheme]) for scheme in SCHEMES} != EXPECTED:
        raise ValueError("J handoff per-scheme counts changed")
    event_index, by_route = check_rosters(events, pairs)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(J))
    from geometry_j import read_sources
    routes, provenance = read_sources()
    if provenance != handoff["sources"]:
        raise ValueError("Frozen native route provenance changed")
    selected, distribution = select_pairs(pairs, event_index)
    summary = {
        "scope": "Geometry-only derived K sampling from verified, coplanar released crossings; no new solver outcomes.",
        "source_sha256": {path.relative_to(ROOT).as_posix(): file_hash(path) for path in (handoff_path, event_path, pair_path)},
        "frozen_route_sources": provenance,
        "validation": {"event_count_by_scheme": dict(event_count), "pair_count_by_scheme": dict(pair_count),
                       "all_adjacent_pairs_rebuilt_from_J_event_inventory": True, "native_route_hashes_verified": True},
        "screening": {
            "scalar_angle_deg_max_inclusive": SHALLOW_DEG,
            "angle_scope": "Geometry screen only; inspect monitor isolation, branch trajectories and launch before native solve.",
            "local_context_um": K2_SCREEN_UM,
            "context_scope": "Arclength plan-selection rule; no optical spacing threshold is implied.",
            "order_statistics": "Ascending center chainage; index round(p*(n-1)/100), zero-based, ties by scheme/route/event key.",
            "branch_sign": "CCW positive from the increasing shared tangent to the forward-aligned branch tangent; J's frozen marker retains its native a/b convention.",
            "independence": "Rows are oriented along a shared route. Shared events, repeated branches, cross-scheme geometry reuse and shared clusters can correlate rows.",
        },
        "spacing_distribution": distribution,
        "selected_pairs": [{"pair": list(key), "reasons": reasons} for key, reasons in sorted(selected.items())],
        "k2_real_geometry": k2_selection(pairs, event_index, by_route, routes),
    }
    if not args.check:
        target = OUT / "geometry_coverage.csv"
        with target.open("w", newline="", encoding="utf-8") as stream:
            fields = [*pairs[0], "both_angles_le_25_geom_screen", "same_other_route",
                      "shared_aligned_theta_deg_1", "shared_aligned_theta_deg_2", "selection_reasons"]
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            for row in pairs:
                scheme, route, before, after = pair_id(row)
                writer.writerow({
                    **row, "both_angles_le_25_geom_screen": int(max_angle(row) <= SHALLOW_DEG),
                    "same_other_route": int(row["other_route_1"] == row["other_route_2"]),
                    "shared_aligned_theta_deg_1": shared_aligned_angle(event_index[scheme, before], route),
                    "shared_aligned_theta_deg_2": shared_aligned_angle(event_index[scheme, after], route),
                    "selection_reasons": "|".join(selected.get(pair_id(row), ())),
                })
        (OUT / "geometry_selection.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
        )
    print(json.dumps({"validation": summary["validation"], "selected_pair_rows": len(selected),
                      "shallow_pair_counts": {s: distribution[s]["both_angles_le_25"]["count"] for s in SCHEMES}},
                     indent=2))


if __name__ == "__main__":
    main()
