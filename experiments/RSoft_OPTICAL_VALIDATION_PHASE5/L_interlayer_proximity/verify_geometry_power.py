"""Independent reconciliation of all reported coordinates, coverage and power joins."""
import csv
import json
import math
from collections import Counter
from pathlib import Path

L = Path(__file__).resolve().parent
BOARDS = ("G4","variable_radius","G5","G6","G7","512_E4")


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def check():
    meta = {s:json.loads((L/"geometry"/(s+".json")).read_text(encoding="utf-8")) for s in BOARDS}
    seen=Counter()
    max_coordinate_error=0
    max_enclosure_width=0
    ids_by_board=set()
    current=None
    mapped=list(rows(L/"mapping/board_parallel_mapping.csv"))
    stress=list(rows(L/"mapping/board_parallel_extrapolations.csv"))
    assert all(r["evidence"]=="B" for r in mapped) and all(r["evidence"]=="D" for r in stress)
    keyed={row["event_id"]:row for row in mapped+stress}
    assert len(keyed)==len(mapped)+len(stress)
    matched=set()
    for r in rows(L/"board_proximity_events.csv"):
        scheme=r["scheme"]
        if current!=scheme:
            assert scheme not in seen and scheme in BOARDS
            current=scheme
            ids_by_board.clear()
        event=r["event_id"]
        assert event not in ids_by_board and r["route_a"]!=r["route_b"], event
        ids_by_board.add(event)
        seen[scheme]+=1
        measured=math.dist([float(r[v+"_a_mm"]) for v in "xyz"],[float(r[v+"_b_mm"]) for v in "xyz"])*1000
        dist=float(r["center_distance_um"])
        lower=float(r["distance_lower_um"])
        upper=float(r["distance_upper_um"])
        err=abs(measured-dist)
        assert err<2e-6 and -1e-8<=lower<=dist+1e-7 and dist<=upper+1e-7, event
        assert lower<=105.0001, event
        for side in "ab":
            l=float(r["s_"+side+"_min_mm"])
            h=float(r["s_"+side+"_max_mm"])
            z=float(r["s_"+side+"_closest_mm"])
            assert l-1e-6<=z<=h+1e-6 and abs(h-l-float(r["action_"+side+"_geom_mm"]))<1e-6, event
        max_coordinate_error=max(err,max_coordinate_error)
        max_enclosure_width=max(max_enclosure_width,upper-lower)
        co = r["event_class"]=="parallel" and float(r["signed_angle_deg"])<.001
        assert co==(event in keyed), event
        if co:
            m=keyed[event]
            assert r["event_class"]=="parallel" and r["kind_a"]==r["kind_b"]=="line"
            assert float(r["signed_angle_deg"])<.001
            length=float(m["overlap_mm"])
            assert abs(float(r["overlap_parallel_mm"])-length)<1e-7 and length>0, event
            value=math.sin(float(m["kappa_um_inv"])*1000*length)**2
            assert math.isclose(float(m["isolated_pair_power"]),value,rel_tol=1e-9,abs_tol=1e-55), event
            matched.add(event)
    assert set(keyed)==matched and set(seen)==set(BOARDS)
    coverage=list(rows(L/"mapping/board_optical_coverage.csv"))
    assert len(coverage)==6
    for r in coverage:
        key=r["scheme"]
        count=sum(m["scheme"]==key for m in mapped)
        assert int(r["geometry_event_denominator"])==seen[key]==meta[key]["counts"]["events"]
        assert count==int(r["conditional_pair_scenarios"]) and r["qualified_absolute_board_xt_events"]=="0"
    return {"geometry_rows":dict(seen),"conditional_optical_mapping_rows":len(mapped),"out_of_range_model_rows":len(stress),
            "all_codirected_parallel":len(matched),
            "unique_routes":sum(x["counts"]["routes"] for x in meta.values()),
            "peak_witness_xyz_distance_residual_um":max_coordinate_error,
            "max_recorded_enclosure_width_um":max_enclosure_width,
            "mapped_power_checked":"sin^2(kappa*1000*overlap_mm)",
            "geometric_selection_radius_um":105,"absolute_directional_board_rows":0}


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
