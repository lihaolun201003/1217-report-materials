"""Optionally recheck the figure inputs against a read-only router checkout."""
import argparse
import json
from pathlib import Path
import sys
from common.data_loader import (ARC_TYPES, BASELINE, MIN_CROSS_ANGLE, ROOT, SAGITTA,
                                endpoint, read_json, routes)
from common.geometry import check_equal, crossing_window_rule

PICKS = ((2,2),(4,2),(233,0),(31,2),(836,2),(634,2),(947,2))


def check_d56(rules):
    from four_side_1024.d56.index import D56Index, prepare

    w=rules["waveguide_width_mm"]
    gap=rules["same_layer_2d_clearance_mm"]-w
    examples=(
        (((-.155,-.04),(.033,-.04)),((-.155,.04),(.033,.04)),True,None),
        (((-.149,0),(.149,0)),((0,-.129),(0,.129)),True,None),
        (((-.143,-.03),(.064,-.03)),((-.143,.03),(.064,.03)),False,"spacing"),
        (((-.150,0),(.048,0)),((-.045,0),(.150,0)),False,"overlap"),
    )
    for i,(first,second,valid,reason) in enumerate(examples):
        index=D56Index(width=w,gap=gap,sagitta=SAGITTA,min_cross_angle_deg=MIN_CROSS_ANGLE,
                       crossing_policy="strict")
        a,b=(prepare([dict(kind="line",p0=p0,p1=p1,layer=0)]) for p0,p1 in (first,second))
        index.add(1,a)
        result=index.evaluate(b)
        assert (result.valid,result.reason)==(valid,reason)
        assert len(result.crossings)==int(i==1)
        if i==1:
            check_equal(index.window_max_mm,crossing_window_rule(w+gap,SAGITTA))
            check_equal(result.crossings[0]["angle_deg"],90)
        if i==2:
            check_equal(result.min_spacing_mm,.06)


def audit(router_root):
    sys.dont_write_bytecode=True
    sys.path.insert(0,str(router_root))
    from four_side_1024.fanout1024.coldstart20 import model20
    from four_side_1024.fanout1024.patent_structures import analyze_primitives
    from four_side_1024.fslw.ports import build_plane_endpoints

    original=router_root/"experiments/COLD_START_20_HEIGHT_1024/10_best_valid"
    names=("routes_l3d","layer_planes","process_rules","crossing_stats","validation")
    for name in names:
        file=name+".json"
        assert read_json(original/file)==read_json(BASELINE/file), file
    check_d56(read_json(original/"process_rules.json"))
    layers=read_json(original/"layer_planes.json")
    assert {int(k):v for k,v in layers["body_planes"].items()}==model20.BODY_PLANES
    check_equal([layers["interfaces"]["z1"],layers["interfaces"]["z2"]],
                [model20.Z1_INTERFACE_MM,model20.Z2_INTERFACE_MM])
    ports=build_plane_endpoints()
    assert len(ports)==2048
    for key,port in ports.items():
        check_equal(endpoint(key),(*port["routing_xy"],port["z_mm"]+.025))
    records=routes()
    results={}
    for typ,(rid,i) in zip(ARC_TYPES,PICKS):
        flat=records[rid]["parts"][i]
        assert flat["kind"]=="flat"
        instance,=analyze_primitives(flat["primitives"])["instances"]
        assert instance["type"]==typ
        units=[dict(kind="S",first=s["first"],last=s["last"]) for s in instance["s_blocks"]]
        units.extend(dict(kind="Z",first=z["first"],last=z["last"]) for z in instance["z_blocks"])
        units.extend(dict(kind="Q",first=q["first"],last=q["first"]) for q in instance["turn_quarters"])
        units.sort(key=lambda u:u["first"])
        results[typ]=dict(route_id=rid,flat_part_index=i,units=units)
    return results


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--router-root",type=Path,required=True)
    parser.add_argument("--write-fixture",action="store_true",help="write only the figure index in data/")
    args=parser.parse_args()
    manifest=audit(args.router_root.resolve())
    dest=ROOT/"data/structure_examples.json"
    if args.write_fixture:
        dest.write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")
    else:
        assert read_json(dest)==manifest
    print("PASS: 5 frozen payloads, model20, 2048 port coordinates, 7 classified structures and 4 strict D56 examples")
