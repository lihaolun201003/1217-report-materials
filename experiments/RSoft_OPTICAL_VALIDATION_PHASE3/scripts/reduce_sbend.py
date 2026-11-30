"""Reduce matched S bends and crosschecks to signed losses and tested sensitivity."""
import csv
import json
import math
import re

import numpy as np
from scipy.interpolate import RegularGridInterpolator

import run_rsoft as rs
from convergence_runs import ROOT,BASE
from summarize import csv_table,field,monitors,native_files


def numeric_projection(run,h):
    x,y,w=field(run/"out.fld")
    xx,yy=np.meshgrid(x-h,y)
    modes=[]
    for i in range(3):
        sx,sy,b=field(run/f"basis{i}.dat")
        interp=RegularGridInterpolator((sy,sx),b,bounds_error=False,fill_value=0)
        modes.append(interp((yy,xx)).ravel())
    vectors=np.asarray(modes)
    area=(x[1]-x[0])*(y[1]-y[0])
    gram=vectors.conj()@vectors.T*area
    v,vectors_gram=np.linalg.eigh(gram)
    if min(v)<.9:
        raise ValueError("Invalid projected modal Gram matrix")
    ortho=(vectors_gram/np.sqrt(v))@vectors_gram.conj().T@vectors
    proj=abs(ortho.conj()@w.ravel()*area)**2
    return proj,float(np.max(abs(gram-np.eye(3)))),float(np.sum(abs(w)**2)*area)


def sbend():
    cases=dict(native_files("07_s_bend_final"))
    rows=[]
    for name,b in cases.items():
        m=re.fullmatch(r"h(\d+)_g([0-9.]+)_z([0-9.]+)_p([0-9.]+)_o([0-9.]+)_(BC_[A-Z]+)_bend",name)
        if not m or name[:-4]+"straight" not in cases:
            continue
        c=cases[name[:-4]+"straight"]
        h=int(m[1])
        _,n=monitors(b)
        _,r=monitors(c)
        ap=n[-1,[1,3,4]]
        bp=r[-1,[1,3,4]]
        ar,ag,aw=numeric_projection(b,h)
        br,bg,bw=numeric_projection(c,0)
        loss=-10*np.log10([ap[0]/bp[0],ap.sum()/bp.sum()])
        independent=-10*np.log10([ar[0]/br[0],ar.sum()/br.sum()])
        rows.append(dict(height_um=h,arc_length_um=2*rs.RADIUS*math.acos(1-h/(2*rs.RADIUS)),
                         dx_um=float(m[2]),dz_um=float(m[3]),pad_um=float(m[4]),grid_offset=float(m[5]),boundary=m[6],
                         lfund_db=loss[0],lguided_db=loss[1],lfund_final_field_db=independent[0],
                         lguided_final_field_db=independent[1],projection_fund_delta_db=independent[0]-loss[0],
                         projection_guided_delta_db=independent[1]-loss[1],
                         modal_gram_max_error=max(ag,bg),bend_fund=ap[0],bend_guided=ap.sum(),bend_window=n[-1,2],
                         straight_fund=bp[0],straight_guided=bp.sum(),straight_window=r[-1,2],
                         bend_z_last=n[-1,0],straight_z_last=r[-1,0],
                         bend_field_window=aw,straight_field_window=bw,
                         path_bend=b.relative_to(ROOT).as_posix(),path_straight=c.relative_to(ROOT).as_posix()))
    csv_table(ROOT/"07_s_bend_final"/"all_cases.csv",rows)
    previous=ROOT.parent/"RSoft_OPTICAL_VALIDATION_PHASE2"/"01_s_bend_convergence"/"all_cases.csv"
    if not previous.exists():
        previous=ROOT/"00_baseline_audit"/"phase2_sbend_cases.csv"
    with previous.open(encoding="utf-8-sig", newline="") as source:
        for old in csv.DictReader(source):
            for key, value in old.items():
                if key.startswith("path_"):
                    old[key]="phase2:"+value
                elif key!="boundary":
                    old[key]=int(value) if key=="height_um" else float(value)
            if not any(all(old[k]==new[k] for k in ("height_um","dx_um","dz_um","pad_um","grid_offset","boundary")) for new in rows):
                rows.append(old)
    result=[]
    criteria=(.005,.002)
    keys=("lfund_db","lguided_db")
    for h in rs.HEIGHTS:
        family=[r for r in rows if r["height_um"]==h]
        matched=sorted([r for r in family if (r["dz_um"],r["pad_um"],r["grid_offset"],r["boundary"])==(1,24,0,"BC_STBC")],
                       key=lambda r:-r["dx_um"])
        if not matched:
            continue
        main=matched[-1]
        tail=matched[-3:]
        recent_deltas=[max(abs(a[k]-b[k]) for a,b in zip(tail,tail[1:])) if len(tail)>1 else None for k in keys]
        control=[r for r in family if r["dx_um"]==main["dx_um"] and r is not main]
        configuration_study={name:any(r[name]!=main[name] and all(r[other]==main[other] for other in ("dz_um","pad_um","grid_offset","boundary") if other!=name) for r in control)
                             for name in ("dz_um","pad_um","grid_offset","boundary")}
        matched_by_grid={r["dx_um"]:r for r in tail}
        nearby=[(r,matched_by_grid[r["dx_um"]]) for r in family
                if r["dx_um"] in matched_by_grid and r is not matched_by_grid[r["dx_um"]]]

        settings=("dz_um","pad_um","grid_offset","boundary")
        controls_nearby={key for trial,base in nearby for key in settings
                         if trial[key]!=base[key] and all(trial[x]==base[x] for x in settings if x!=key)}

        uncertainty=[max([abs(main[k]-r[k]) for r in tail]+
                         [abs(x[k]-reference[k]) for x,reference in nearby]+[abs(main[k]-main[p])])
                     for k,p in zip(keys,("lfund_final_field_db","lguided_final_field_db"))]
        passed=len(tail)>=3 and all(u<=c for u,c in zip(uncertainty,criteria))
        status=("tested_controls_within_target" if passed and all(configuration_study.values()) else
                "tested_nearby_controls_within_target" if passed and len(controls_nearby)==len(settings) else
                "mesh_within_target_controls_incomplete" if passed else
                "above_target" if len(tail)>=3 else "mesh_sequence_incomplete")
        result.append(dict(**main,observed_fund_uncertainty_db=uncertainty[0],
                           observed_guided_uncertainty_db=uncertainty[1],
                           tested_grid_levels=len(matched),
                           last_two_fund_max_step_db=recent_deltas[0],last_two_guided_max_step_db=recent_deltas[1],
                           controls=" ".join(k for k,v in configuration_study.items() if v),
                           controls_in_finest_mesh_sequence=" ".join(sorted(controls_nearby)),
                           single_factor_control_pairs_nearby=len(nearby),status=status))
    csv_table(ROOT/"s_bend_final.csv",result)


def baseline():
    names=("EXPERIMENT_REPORT.md","CONVERGENCE_REPORT.md","BOARD_OPTICAL_PERFORMANCE.md",
           "05_s_bend_loss/transmission.csv","06_crossing/bpm_crossing.csv","06_crossing/fullwave_pilot.csv",
           "01_mode_analysis/weak_guidance_basis.json","04_mode_mismatch/vector_straight_flux_gram.json",
           "03_bending_loss/bend_arc_loss_envelope.csv","07_interlayer_coupling/parallel_green_overlap.csv",
           "08_board_prediction/geometry_audit.json","08_board_prediction/routes_geometry.csv",
           "08_board_prediction/crossings_geometry.csv","08_board_prediction/transition_geometry.csv",
           "08_board_prediction/nominal_propagation_budget.csv","scripts/run_rsoft.py","scripts/summarize.py",
           "scripts/crossing.py","scripts/network.py")
    manifest=json.loads((BASE/"MANIFEST.json").read_text(encoding="utf-8"))["files"]
    items=[]
    for n in names:
        sha=rs.digest(BASE/n)
        if sha!=manifest[n]["sha256"]:
            raise ValueError(f"Phase 1 manifest differs: {n}")
        items.append({"path_in_phase1":n,"sha256":sha,"bytes":(BASE/n).stat().st_size})
    csv_table(ROOT/"00_baseline_audit"/"phase1_inputs.csv",items)


if __name__=="__main__":
    if (BASE/"MANIFEST.json").is_file():
        baseline()
    sbend()


