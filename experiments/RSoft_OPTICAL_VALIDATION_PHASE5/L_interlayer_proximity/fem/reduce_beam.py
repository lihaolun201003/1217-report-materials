"""Paired forward BeamPROP monitors for two projected crossing lengths; no backward ports."""
import csv
import json
import math
from collections import defaultdict
from native_l import HERE,L,sha

def reduce():
    groups=defaultdict(dict)
    for mark in HERE.glob("bpm_runs/*/attempt-*/result.json"):
        r=json.loads(mark.read_text())
        if not r["usable"]: continue
        assert all(sha(mark.parent/n)==h for n,h in r["sha256"].items())
        c=json.loads((mark.parent/"case.json").read_text())
        groups[(c["propagation_length_um"],c["grid_um"],c["step_um"])][c["present"]]=(mark.parent,r["monitors"][1])
    rows=[]
    for (length,h,step),pair in sorted(groups.items()):
        if set(pair)!={True,False}: continue
        p,cm=pair[True],pair[False]
        a=p[1]["last"];b=cm[1]["last"]
        assert a[0]==b[0] and abs(a[0]-length)<=1.05
        through=lambda v:v[1]+v[4]+v[5]
        cross=lambda v:sum(v[8:11])
        # Ref = output of matched single-arm control, read with same normalization/endpoint.
        thru=through(a)/through(b);cg=cross(a)/through(b);p0=a[8]/b[1];cg0=cross(b)/through(b);zero=b[8]/b[1]
        rows.append(dict(length_um=length,endpoint_um=a[0],interlayer_y_um=10,edge_y_um=3,angle_deg=5,
            grid_um=h,step_um=step,pair_input_0=p[1]["first"][1],control_input_0=cm[1]["first"][1],
            pair_total=a[2],control_total=b[2],pair_through0=a[1],control_through0=b[1],
            pair_through3=through(a),control_through3=through(b),
            pair_cross0=a[8],pair_cross1=a[9],pair_cross2=a[10],
            control_cross0=b[8],control_cross1=b[9],control_cross2=b[10],
            paired_through0_ratio=a[1]/b[1],paired_through3_ratio=thru,
            IL_forward3_db=-10*math.log10(thru),
            relative_cross0_power=p0,relative_cross3_power=cg,relative_control0=zero,relative_control3=cg0,
            signal_over_control0_db=10*math.log10(p0/zero),signal_over_control3_db=10*math.log10(cg/cg0),
            relative_cross0_db=10*math.log10(p0),relative_cross3_db=10*math.log10(cg),
            residual_window_minus_six_endpoint_projections=a[2]-through(a)-cross(a),
            paired_case=p[0].relative_to(L).as_posix(),control_case=cm[0].relative_to(L).as_posix()))
    if not rows: raise RuntimeError("No completed pair")
    with (HERE/"beam_coupling.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print([(r["length_um"],r["grid_um"],r["step_um"],r["relative_cross0_db"],r["signal_over_control0_db"],r["relative_cross3_db"]) for r in rows])
if __name__=="__main__":
    reduce()
