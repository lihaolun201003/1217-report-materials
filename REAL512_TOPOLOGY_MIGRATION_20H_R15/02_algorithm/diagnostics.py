"""Summarize geometric conflict evidence from the exported experiment files."""
from collections import Counter, defaultdict

from common import *


def main():
    scopes = {}
    for key in ("E0", "E1", "E2", "E3", "E4"):
        rows = read_csv(stage(key) / "crossing_events.csv")
        counts = Counter(tuple(sorted((int(r["route_a"]), int(r["route_b"])))) for r in rows)
        scopes[key] = dict(
            crossing_events=len(rows), crossing_route_pairs=len(counts),
            route_pairs_with_multiple_events=sum(count > 1 for count in counts.values()),
            max_events_per_pair=max(counts.values(), default=0),
            multiplicity_histogram=dict(sorted(Counter(counts.values()).items())))
    initial = read_json(stage("E1") / "initial_audit.json")
    details = defaultdict(Counter)
    for row in initial["violations"]:
        pair = tuple(sorted((int(row["route_a"]), int(row["route_b"]))))
        details[pair][row["kind"]] += 1
    csv_out(TOPOLOGY / "nominal_geometry_violations_by_pair.csv",
            [dict(route_a=pair[0], route_b=pair[1],
                  tangent_touch=kinds["tangent_touch"], spacing=kinds["spacing"],
                  other=sum(v for k, v in kinds.items() if k not in ("spacing", "tangent_touch")))
             for pair, kinds in sorted(details.items())])
    seeds = []
    for folder in sorted((stage("E2") / "seeds").iterdir()):
        data = read_json(folder / "repaired_assignment.json")
        clear = read_json(folder / "world_scan.json")
        seeds.append(dict(seed=int(folder.name), split_index=data["split"],
                          flat_violations=data["strengthened_flat_violations"],
                          flat_events=data["strengthened_flat_events"],
                          fanout_flat_conflicts=clear["by_kind"].get("transition_vs_flat", 0),
                          fanout_transition_conflicts=clear["by_kind"].get("transition_vs_transition",0),
                          all_world_violations=len(clear["violations"])))
    csv_out(stage("E2") / "seed_comparison.csv", seeds)
    for key in ("E2", "E3", "E4"):
        rows = read_json(stage(key) / "routes_l3d.json")["routes"]
        groups = defaultdict(set)
        for route in rows:
            for part in route["parts"]:
                if part["kind"] == "flat" and part.get("tag") != "lead":
                    groups[part["z_mm"]].add(route["plane"])
        scopes[key]["mixed_interface_body_heights_mm"] = sorted(z for z, rows in groups.items() if len(rows) == 2)
    json_out(TOPOLOGY / "geometry_conflict_summary.json", scopes)


if __name__ == "__main__":
    main()
