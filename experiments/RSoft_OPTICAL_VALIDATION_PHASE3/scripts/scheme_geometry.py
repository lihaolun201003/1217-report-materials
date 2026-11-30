"""Record the frozen comparison inputs and actual radii without ranking optical performance."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

from convergence_runs import ROOT
from run_rsoft import write_json
from summarize import csv_table


CANDIDATES = (
    ("G4", "1130", "experiments/COLD_START_20_HEIGHT_1024/10_best_valid/routes_l3d.json",
     "experiments/COLD_START_20_HEIGHT_1024/10_best_valid/crossing_stats.json", 1283),
    ("variable_radius", "1217", "experiments/variable_bend_radius_1024/routes_l3d.json",
     "experiments/variable_bend_radius_1024/crossing_stats.json", 1266),
    ("G5", "1130", "experiments/G5_ANGLE45_NATIVE3D_20H_1024/best_partial_v5_cleanup/round_0/routes_l3d.json",
     "experiments/G5_ANGLE45_NATIVE3D_20H_1024/best_partial_v5_cleanup/validation_0/validation.json", 4136),
    ("G6", "1130", "experiments/G6_ANGLE45_MULTIARC_SA_20H_1024/03_best_feasible/routes_l3d.json",
     "experiments/G6_ANGLE45_MULTIARC_SA_20H_1024/03_best_feasible/g6_validation_verdict.json", 4578),
    ("G7", "1130", "experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/03_best_valid/routes_l3d.json",
     "experiments/G7_FIXED_LAYER_MULTIARC_CROSSING_OPT_1024/03_best_valid/g7_validation_verdict.json", 4353),
)


def git(repo,*args):
    return subprocess.check_output(["git","-C",str(repo),*args])


def radii(value,key_path=()):
    if isinstance(value, list):
        for part in value:
            yield from radii(part,key_path)
    elif isinstance(value, dict):
        has_kind = value.get("kind","") in {"arc","transition","connector","body"}
        for key,item in value.items():
            if isinstance(item,(int,float)) and (key in {"radius_mm","bend_radius_mm","radius"} and has_kind):
                yield round(float(item),8)
            elif isinstance(item,(dict,list)) and key in {"routes","parts","primitives","body","segments",
                                                          "geometry","waveguides","connectors","transition"}:
                yield from radii(item,key_path+(key,))


def recorded_count(value,target):
    if isinstance(value,dict):
        for key,item in value.items():
            if key in {"crossings","crossing_count","same_plane_crossings","total_crossings"} and item==target:
                return True
            if key=="crossing_events" and isinstance(item,list) and len(item)==target:
                return True
            if isinstance(item,dict) and recorded_count(item,target):
                return True
    return False



def minimum_angle(data,count):
    events=data.get("crossing_events")
    if isinstance(events,list) and len(events)==count and all("angle_deg" in r for r in events):
        return min(float(r["angle_deg"]) for r in events)
    totals=data.get("totals",{})
    if totals.get("crossings")==count and isinstance(totals.get("min_crossing_angle_deg"),(int,float)):
        return float(totals["min_crossing_angle_deg"])
    levels=[data]
    while levels:
        candidates=[float(row[key]) for row in levels
                    for key in ("min_angle_deg","min_crossing_angle_deg")
                    if isinstance(row.get(key),(int,float))]
        if candidates and max(candidates)-min(candidates)<1e-8:
            return candidates[0]
        if candidates:
            return None
        levels=[x for row in levels for x in row.values() if isinstance(x,dict)]
    return None

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo1130",type=Path)
    parser.add_argument("repo1217",type=Path)
    args=parser.parse_args()
    repos={"1130":args.repo1130,"1217":args.repo1217}
    rows=[]
    for name,k,route,stats,count in CANDIDATES:
        repo=repos[k]
        if k == "1217":
            commit="c32fa7c7eb32b208424721aaa2611d5937c2359f"
        else:
            commit=git(repo,"rev-parse","HEAD").decode().strip()
        raw=git(repo,"show",f"{commit}:{route}")
        evidence=git(repo,"show",f"{commit}:{stats}")
        parsed=json.loads(raw.decode("utf-8-sig"))
        evidence_data=json.loads(evidence.decode("utf-8-sig"))
        histogram=Counter(radii(parsed))
        if not recorded_count(evidence_data,count):
            raise ValueError(f"Frozen crossing count missing in {stats}")
        routes=parsed.get("routes") or parsed.get("waveguides") or []
        rows.append(dict(scheme=name,repository=k,commit=commit,crossings=count,
                         route_count=len(routes) if routes else None,min_angle_deg=minimum_angle(evidence_data,count),
                         radii_in_typed_primitives_mm=json.dumps(dict(sorted(histogram.items()))),
                         routes_source=route,routes_sha256=hashlib.sha256(raw).hexdigest(),
                         count_source=stats,count_source_sha256=hashlib.sha256(evidence).hexdigest(),
                         optical_ranking_status="not_comparable_without_validated_optics"))
    csv_table(ROOT/"09_scheme_comparison"/"frozen_geometry_evidence.csv",rows)
    write_json(ROOT/"09_scheme_comparison"/"availability.json",
               dict(schemes=len(rows),comparison_ready=False,
                    reason="Common curve, crossing and directional guided optical series incomplete"))


if __name__=="__main__":
    main()



