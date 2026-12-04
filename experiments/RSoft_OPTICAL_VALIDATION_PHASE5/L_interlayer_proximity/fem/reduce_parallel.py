"""Audit native dual-core FemSIM outputs and merge them with isolated-mode Green models.
Run python -B fem/reduce_parallel.py after both scalar scripts and the native queues.
"""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
from scipy.interpolate import RegularGridInterpolator

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/"scalar"))
from green_scan import NATIVE, field, sha

L = HERE.parent
EXE_SHA="161d6c065e3c3ba0d2185f7a20cded42e2cd0cd278b06c14d88a166dd2ec27b3"
FLOOR=1.2e-7
WAVELENGTH=1.31


def readj(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def table(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def save_table(path, rows):
    columns = list(dict.fromkeys(c for r in rows for c in r))
    tmp=path.with_suffix(".tmp")
    with tmp.open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def verify_inputs():
    provenance=readj(HERE/"scalar"/"scalar_verification.json")["inputs"]["g0.25_p24"]
    src=NATIVE/provenance["directory"]/f"out_ey.m{provenance['mode']:02}"
    assert sha(src)==provenance["hashes"][str(src.relative_to(NATIVE))]
    x,y,v=field(src)
    v=(v+v[::-1]+v[:,::-1]+v[::-1,::-1])/4
    return RegularGridInterpolator((y,x),v,bounds_error=False,fill_value=0)


def inspect(directory,origin,expected,exec_status,key,fund):
    input_file=directory/"design.ind"
    deck=input_file.read_text()
    params=dict(re.findall(r"^([a-z_]+)\s*=\s*(\S+)",deck,re.M))
    assert params["bc_type"]=="BC_DIRICHLET" and params["sim_tool"]=="ST_FEMSIM"
    for k,v in dict(free_space_wavelength=1.31,width=7,height=7,delta=.0065,
                    background_index=1.5,alpha=0,background_alpha=0).items():
        assert abs(float(params[k])-v)<1.e-10
    xy=np.array([[float(s) for s in re.findall(rf"^\s*begin\.{a} = (\S+)",deck,re.M)] for a in ("x","y")])
    ending=np.array([[float(s) for s in re.findall(rf"^\s*end\.{a} = (\S+)",deck,re.M)] for a in ("x","y")])
    assert xy.shape==(2,2) and np.allclose(ending,xy) and np.max(abs(xy.sum(axis=1)))<1.e-8
    coords=xy.T
    dx,dy=abs(coords[1]-coords[0])
    d=math.hypot(dx,dy)
    sample_dir=str(directory.relative_to(L) if origin=="L" else directory.relative_to(NATIVE))
    files=["out.nef"]+[f"out_{c}.m{j:02}" for j in range(4) for c in ("ex","ey")]
    for name in files:
        assert name in expected and sha(directory/name)==expected[name], directory/name
    eig=np.loadtxt(directory/"out.nef",ndmin=2)
    assert len(eig)>=5 and np.isfinite(eig).all() and eig[3,1]-eig[4,1]>.0005
    r=eig[:4,1]
    p=[]
    for j,n in enumerate(r):
        x,y,ex=field(directory/f"out_ex.m{j:02}")
        _,_,ey=field(directory/f"out_ey.m{j:02}")
        if j==0:
            xx,yy=np.meshgrid(x,y)
            a,b=[fund((yy-yc,xx-xc)) for xc,yc in coords]
            refs=[(a+b)/np.linalg.norm(a+b),(a-b)/np.linalg.norm(a-b)]
        components=np.array([ex,ey])
        norm=np.linalg.norm(components)
        sign=1 if j<2 else -1
        ref=refs[0 if j<2 else 1]
        amp=np.array([np.vdot(ref,v)/norm for v in components])
        # Central inversion swaps the two cores for any separation vector.
        parity=np.vdot(components,components[:,::-1,::-1]).real/norm**2
        p.append((parity,float(np.sum(abs(amp)**2)),amp, np.linalg.norm(ey)**2/norm**2))
    fidelity=min(e[1] for e in p)
    parity_min=min((1 if j<2 else -1)*e[0] for j,e in enumerate(p))
    # Check both independent polarization directions survive each projection.
    ranks=[np.linalg.svd(np.array([p[j][2],p[j+1][2]]),compute_uv=False) for j in (0,2)]
    cond=min(s[-1]/s[0] if s[0]>0 else 0. for s in ranks)
    high,low=float(np.mean(r[:2])),float(np.mean(r[2:]))
    split=high-low
    floor=max(FLOOR,float(np.ptp(r[:2])),float(np.ptp(r[2:])))
    accepted=split>2*floor and parity_min>.8 and fidelity>.8 and cond>.2
    kappa=math.pi*split/WAVELENGTH if accepted else None
    q=dict(source=origin,input_key=key,source_directory=sample_dir,deck_sha256=sha(input_file),
           verified_output_sha256=json.dumps({f:expected[f] for f in files}),solver_sha256=EXE_SHA,
           exec_status=exec_status,dx_um=dx,dy_um=dy,center_spacing_um=d,
           minimum_square_edge_gap_um=math.hypot(max(dx-7,0),max(dy-7,0)),grid_um=float(params["grid_size"]),
           window_x_um=2*float(params["boundary_max"]),window_y_um=2*float(params["boundary_max_y"]),
           neff_top_doublet_mean=high,neff_second_doublet_mean=low,raw_delta_neff=split,
           conditional_delta_neff_floor=floor,delta_neff_over_floor=split/floor,
           raw_neff_0_to_3="|".join(f"{v:.9f}" for v in r),
           imag_neff_0_to_3="|".join(str(v) for v in eig[:4,2]),
           central_parity_0_to_3="|".join(f"{e[0]:.9f}" for e in p),
           matched_template_projected_fraction_0_to_3="|".join(f"{e[1]:.9f}" for e in p),
           fraction_Ey_0_to_3="|".join(f"{e[3]:.9f}" for e in p),
           min_rank_ratio_of_even_odd_polarization_subspaces=cond,
           native_status="resolved_matching_even_odd_subspaces" if accepted else "unresolved_or_near_floor",
           native_grade="B" if accepted else "D",native_kappa_um_inv=kappa,
           first_transfer_mm=math.pi/(2*kappa*1000) if accepted else None)
    return q


def native_runs():
    fund=verify_inputs()
    rows=[]
    for marker in sorted((NATIVE/"07_interlayer_coupling").glob("d*_g*/*/success.json")):
        cache=readj(marker)
        raw=marker.parent/cache["attempt"]
        x=readj(raw/"execution.json")
        assert x["success"] and x["parameters"]["solver_sha256"]==EXE_SHA and sha(raw/"design.ind")==x["parameters"]["input_sha256"]
        rows.append(inspect(raw,"historical",cache["output_sha256"],str(x["return_code"]),marker.parent.name,fund))
    keys=set()
    for marker in sorted((HERE/"runs").glob("*/attempt-*/result.json")):
        raw=marker.parent
        case=readj(raw/"case.json")
        if case.get("third_gap_um",0):
            continue
        result=readj(marker)
        if not result["usable"]:
            continue
        ident={k:case[k] for k in ("version","executable_sha256","args","deck_sha256")}
        key=hashlib.sha256(json.dumps(ident,sort_keys=True).encode()).hexdigest()
        assert ident["version"]=="2020.03" and ident["executable_sha256"]==EXE_SHA
        assert key==result["input_key"]==case["input_key"] and sha(raw/"design.ind")==ident["deck_sha256"]
        assert sha(raw/"case.json")==result["sha256"]["case.json"]
        if key not in keys:
            keys.add(key)
            row=inspect(raw,"L",result["sha256"],result["status"],key,fund)
            assert abs(row["dx_um"]-abs(case["dx_um"]))<1.e-8 and abs(row["dy_um"]-abs(case["dy_um"]))<1.e-8
            rows.append(row)
    return rows


def main():
    native=native_runs()
    summary=table(HERE/"scalar"/"scalar_summary.csv")+table(HERE/"scalar"/"scalar_additional.csv")
    rows=[]
    for entry in summary:
        d=float(entry["center_spacing_um"])
        dx=float(entry.get("dx_um") or 0)
        dy=float(entry.get("dy_um") or d)
        samples=[r for r in native if abs(r["center_spacing_um"]-d)<1.e-6]
        # Only the indicated separation vector supports direct native attribution.
        matched=[r for r in samples if abs(r["dx_um"]-dx)<1.e-6 and abs(r["dy_um"]-dy)<1.e-6]
        historical_x=[r for r in samples if r["source"]=="historical" and abs(r["dx_um"]-d)<1.e-6]
        def principal(group):
            return sorted(group,key=lambda r:(r["grid_um"],-r["window_x_um"]-r["window_y_um"]))[0] if group else {}
        p=principal(matched)
        h=principal(historical_x)
        basis={k:entry.get(k) for k in ("scalar_kappa_um_inv","scalar_lc_mm","scalar_delta_neff","scalar_Ptransfer_1mm",
                   "scalar_mode_amplitude_overlap","scalar_mode_intensity_overlap","kappa_grid_window_min","kappa_grid_window_max",
                   "overlap_grid_window_min","overlap_grid_window_max","native_isolated_scalar_Ey_shift_overlap")}
        resolved=[r["native_kappa_um_inv"] for r in matched if r["native_kappa_um_inv"] is not None]
        hx=[r["native_kappa_um_inv"] for r in historical_x if r["native_kappa_um_inv"] is not None]
        rows.append(dict(center_spacing_um=d,dx_um=dx,dy_um=dy,
            edge_gap_um=math.hypot(max(0.,dx-7),max(0.,dy-7)),route_pairs=entry.get("route_pairs",""),
            native_cases=len(matched),native_grade=p.get("native_grade","E"),
            native_status=p.get("native_status","no_identical_displacement_native_case"),
            neff_top_doublet_mean=p.get("neff_top_doublet_mean"),neff_second_doublet_mean=p.get("neff_second_doublet_mean"),
            raw_delta_neff=p.get("raw_delta_neff"),conditional_floor_delta_neff=p.get("conditional_delta_neff_floor"),
            native_kappa_um_inv=p.get("native_kappa_um_inv"),native_transfer_length_mm=p.get("first_transfer_mm"),
            native_raw_delta_min=min((r["raw_delta_neff"] for r in matched),default=None),
            native_raw_delta_max=max((r["raw_delta_neff"] for r in matched),default=None),
            native_kappa_min=min(resolved,default=None),native_kappa_max=max(resolved,default=None),
            native_primary_key=p.get("input_key"),native_case_keys="|".join(r["input_key"] for r in matched),
            native_conditional_kappa_resolution_scale=math.pi*p["conditional_delta_neff_floor"]/WAVELENGTH if p else None,
            native_minus_scalar_relative_to_scalar=(p["native_kappa_um_inv"]/float(entry["scalar_kappa_um_inv"])-1) if p.get("native_kappa_um_inv") else None,
            historical_transverse_cases=len(historical_x),historical_transverse_grade=h.get("native_grade","E"),
            historical_transverse_kappa_min=min(hx,default=None),historical_transverse_kappa_max=max(hx,default=None),
            historical_transverse_primary_key=h.get("input_key"),
            historical_transverse_primary_neff_top=h.get("neff_top_doublet_mean"),
            historical_transverse_primary_neff_second=h.get("neff_second_doublet_mean"),
            historical_transverse_raw_delta=h.get("raw_delta_neff"),
            historical_transverse_conditional_floor=h.get("conditional_delta_neff_floor"),
            scalar_grade="B",scalar_status="conditional_engineering_model",
            **basis))
    assert len(rows)==18 and all(r["scalar_kappa_um_inv"] for r in rows)
    save_table(HERE/"dual_core_native_audit.csv",native)
    save_table(L/"parallel_coupling_v2.csv",sorted(rows,key=lambda r:r["center_spacing_um"]))
    meta=dict(solver="FemSIM 2020.03",wavelength_um=1.31,indices=[1.5065,1.5],square_core_um=7,
        mode="Isolated fundamental doublet; same-polarization scalar Green model. Top four native vector modes projected against translated even/odd isolated fundamental fields.",
        observable="No launch, propagation, PML, port power or time step for this transverse Dirichlet-boundary eigenproblem. Output ordered real and imaginary effective indices and Ex/Ey fields.",
        calibration="Historical native x-axis data retained separately from y or oblique displacements. Top doublet labels are raw ordering in unresolved cases.",
        rule="split > 2*max(1.2e-7, within-doublet spreads); signed inversion overlap >0.8 for each ordered even/odd group; squared fundamental-template projection >0.8 and projected polarization subspace singular-value ratio >0.2.",
        uncertainty="Within-grid and window observed spreads are sensitivities. Printed-index floor is an empirical resolution criterion; neither supplies a physical bound. B grades are conditional engineering results. No v2.0 promotion.",
        matched_scalar="Squared amplitude overlap, unit reconstructed scalar L2 norm. Identical co-propagating straight guides only. Kappa from local perturbation; sin^2(kappa*L) is isolated two-port matched prediction.",
        provenance="Historical directories relative to the designated native RSoft_OPTICAL_VALIDATION_1024; new directories relative to L.",
        n_historical=sum(r["source"]=="historical" for r in native),n_L=sum(r["source"]=="L" for r in native),
        rows=len(rows),sha256={p.name:sha(p) for p in (HERE/"dual_core_native_audit.csv",L/"parallel_coupling_v2.csv",Path(__file__))})
    tmp=HERE/"dual_core_verification.tmp"
    tmp.write_text(json.dumps(meta,indent=2),encoding="utf-8")
    tmp.replace(HERE/"dual_core_verification.json")
    print(meta["n_historical"],meta["n_L"],meta["rows"])


if __name__=="__main__":
    main()
