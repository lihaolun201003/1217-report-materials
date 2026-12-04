"""Read the retained vector fields and check the uniform trimer supermodes."""
import csv
import json
import math
from pathlib import Path
import numpy as np
from native_l import HERE, L, save, sha

def component(raw,mode,tag,core_y):
    with (raw/f"out_{tag}.m{mode:02}").open() as f:
        head=[next(f).split() for _ in range(4)]
        x=np.linspace(float(head[2][1]),float(head[2][2]),int(head[2][0]))
        y=np.linspace(float(head[3][1]),float(head[3][2]),int(head[3][0]))
        field=np.loadtxt(f)
    means=np.asarray([np.mean(field[np.ix_(abs(x)<=3.5,abs(y-c)<=3.5)]) for c in core_y])
    means/=max(abs(means))
    return means

def reduce():
    rows=[]; modes=[]
    for raw_result in sorted(HERE.glob("runs/*/attempt-*/result.json")):
        raw=raw_result.parent
        c=json.loads((raw/"case.json").read_text())
        gap2=c.get("third_gap_um",0)
        if not gap2: continue
        post=raw/"post_validation.json"
        result=json.loads((post if post.is_file() else raw_result).read_text())
        if not result["usable"]: continue
        assert all(sha(raw/k)==v for k,v in result["sha256"].items())
        indices=np.asarray(result["neff"])[:6]
        physical_y=np.array([0,c["dy_um"],c["dy_um"]+gap2])-(c["dy_um"]+gap2)/2
        widths=[np.ptp(a) for a in indices.reshape(3,2)]
        floor=max(1.2e-7,max(widths))
        rank=indices.reshape(3,2).mean(axis=1)
        resolved=min(-np.diff(rank))>1.05*floor
        base=dict(gap12_um=c["dy_um"],gap23_um=gap2,grid_um=c["grid_um"],
                  center_to_wall_um=c["center_to_wall_um"],dneff_resolution_heuristic=floor,
                  first_second_cluster_split=rank[0]-rank[1],second_third_cluster_split=rank[1]-rank[2],
                  resolved_clusters=bool(resolved),native_exit=result["return_code"],path=raw.relative_to(L).as_posix())
        uniform=c["dy_um"]==gap2
        each=[]
        for group in range(3):
            pair=list(range(2*group,2*group+2))
            def fraction(i):
                f=result["fields"][i]
                return f["ex"]["l2_sum"]/(f["ex"]["l2_sum"]+f["ey"]["l2_sum"])
            index_x=max(pair,key=fraction)
            index_y=next(i for i in pair if i!=index_x)
            for mode in pair:
                tag="ex" if fraction(mode)>=.5 else "ey"
                weights=component(raw,mode,tag,physical_y)
                ideal=np.asarray([[.5,.5**.5,.5],[.5**.5,0,-.5**.5],[.5,-.5**.5,.5]][group])
                score=(weights@ideal)**2/(weights@weights)
                modes.append(dict(**base,mode=mode,raw_neff=indices[mode],Ex_fraction=fraction(mode),
                     sampled_component=tag,core_mean_signed_relative="|".join(f"{x:.8g}" for x in weights),
                     ideal_CMT_pattern_fidelity=float(score) if uniform and resolved else "",
                     reflection_y=result["fields"][mode][tag]["parity_y"]))
            each.append(dict(x_id=index_x,y_id=index_y,x_neff=indices[index_x],y_neff=indices[index_y]))
        # Mean-of-polarizations is invariant to polarization basis rotation within each cluster.
        row=dict(**base,raw_six_neff="|".join(f"{x:.9f}" for x in indices),evidence="B" if resolved else "D",
            high_mid_low_neff="|".join(f"{x:.10f}" for x in rank),
            strongest_Ex_modes="|".join(str(q["x_id"]) for q in each) if resolved else "",
            Ex_like_neff="|".join(f"{q['x_neff']:.9f}" for q in each) if resolved else "",
            strongest_Ey_complement_modes="|".join(str(q["y_id"]) for q in each) if resolved else "",
            Ey_like_neff="|".join(f"{q['y_neff']:.9f}" for q in each) if resolved else "",
            trimer_implied_NN_kappa_um_inv=(2*math.pi/1.31)*(rank[0]-rank[-1])/(2*math.sqrt(2)) if resolved and uniform else "")
        rows.append(row)
    for name,items in (("triple_spectra.csv",rows),("triple_mode_checks.csv",modes)):
        if items:
            with (HERE/name).open("w",encoding="utf-8",newline="") as f:
                w=csv.DictWriter(f,list(items[0]));w.writeheader();w.writerows(items)
    print(json.dumps({"checked_triple_cases":len(rows),"eigenfunctions":len(modes)}))
if __name__=="__main__":
    reduce()
