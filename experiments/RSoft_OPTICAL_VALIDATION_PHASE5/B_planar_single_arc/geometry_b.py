"""Read exact actual single-arc rows and choose supplemental cases without interpolation."""
import collections
import csv
import math
import json
from native_b import ROOT, PHASE, sha, write_json

def main():
    audit = PHASE / "00_audit"
    src = audit / "REAL_GEOMETRY_REQUIREMENTS.csv"
    priority = audit / "EXPERIMENT_PRIORITY.json"
    selected = json.loads(priority.read_text(encoding="utf-8"))["selected_planar_samples"]["B_G4_R15_right_angle"]
    plan = {"priority_sample": selected, "audit_csv_sha256": sha(src),
            "priority_sha256": sha(priority), "lead_um_each": 300, "schemes": {},
            "supplemental": [], "criteria": "two most frequent nonstandard exact radii in variable_radius, and two largest exact R in 512_E4; three small-angle exact actual R15 samples"}
    found = {}
    ranks = collections.defaultdict(collections.Counter)
    records = collections.defaultdict(list)
    with src.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            scheme, typ = row["scheme"], row["record_type"]
            if scheme == "G4" and row["route_a"] == "5" and row["segment_a"] in ("2:2", "2:3", "2:4"):
                if typ in ("line", "single_arc"):
                    found[row["segment_a"]] = row
            if typ != "single_arc":
                continue
            radius = float(row["radius_mm"])
            angle = abs(float(row["signed_angle_deg"]))
            ranks[scheme][(radius, angle)] += 1
            if scheme in ("variable_radius", "512_E2", "512_E4"):
                records[scheme].append(row)
    for scheme, counts in ranks.items():
        pairs = list(counts)
        plan["schemes"][scheme] = {
            "physical_arcs": sum(counts.values()), "unique_exact_pairs": len(counts),
            "radius_range_mm": [min(p[0] for p in pairs), max(p[0] for p in pairs)],
            "angle_range_deg": [min(p[1] for p in pairs), max(p[1] for p in pairs)],
            "R15_90_count": counts[(15, 90)],
        }
    key = lambda row: (float(row["radius_mm"]), abs(float(row["signed_angle_deg"])))
    standard = {15, 20, 25, 30, 40, 50}
    variable = [p for p, count in ranks["variable_radius"].most_common() if p[0] not in standard][:2]
    edge = sorted(ranks["512_E4"], key=lambda p: p[0], reverse=True)
    edge = list(dict.fromkeys(p[0] for p in edge))[:2]
    cases = collections.defaultdict(set)
    picks = []
    for p in variable:
        picks.append(next(r for r in records["variable_radius"] if key(r) == p))
    for radius in edge:
        picks.append(next(r for r in records["512_E4"] if key(r)[0] == radius))
    for target in (2, 25, 45):
        picks.append(min(records["512_E2"], key=lambda r: abs(key(r)[1]-target)))
    for row in picks:
        radius, angle = key(row)
        cases[radius].add(angle)
        row["represented_physical_rows_in_scheme"] = ranks[row["scheme"]][(radius, angle)]
    plan["supplemental_samples"] = picks
    plan["supplemental"] = [{"radius_mm": radius, "angles_deg": sorted(angles)}
                            for radius, angles in sorted(cases.items())]
    solved = {(r, a) for r in standard for a in (5, 10, 15, 20, 30, 45, 60, 90, 120, 180)}
    solved.update((r, a) for r, angles in cases.items() for a in angles)
    solved.add((15, 2))
    for scheme, counts in ranks.items():
        plan["schemes"][scheme]["exact_pairs_in_candidate_plan"] = sum(p in solved for p in counts)
        plan["schemes"][scheme]["physical_arcs_in_candidate_plan"] = sum(n for p, n in counts.items() if p in solved)
    plan["G4_route5_source_rows"] = found
    assert abs(float(found["2:3"]["length_mm"]) - 15*math.pi/2) < 1e-10
    write_json(ROOT / "real_geometry_samples.json", plan)

if __name__ == "__main__":
    main()

