"""Reduce immutable native outputs and keep diagnostic and release quantities distinct."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
import msvcrt
import os
import re
from pathlib import Path
import sys
import threading
import time

# Small matrix products run within each independent case, without nested BLAS concurrency.
for option in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[option] = "1"

import numpy as np
import psutil

import queue_i as q
from queue_i import g
from reduce_g import db, field, flux, integrate, modal, port, scalar_series, vectors, window

ROOT = q.ROOT
EXPERIMENTS = q.PHASE.parent
REPO = EXPERIMENTS.parent
FINAL = EXPERIMENTS/"RSoft_FINAL"
AUDIT = q.PHASE/"00_audit"
H = q.PHASE/"H_crossing_loss_convergence"
SOURCES = {
    "priority":AUDIT/"EXPERIMENT_PRIORITY.json",
    "audit_missing":AUDIT/"MISSING_EXPERIMENTS.csv",
    "frozen_xt":FINAL/"optical_database/crossing_crosstalk_final.csv",
    "frozen_xt_selection":FINAL/"optical_database/crossing_crosstalk_selection.json",
    "frozen_coverage":FINAL/"board_results/05_board_prediction/coverage.csv",
    "frozen_events":FINAL/"board_results/crossing_event_mapping.csv",
    "frozen_event_geometry":AUDIT/"REAL_GEOMETRY_REQUIREMENTS.csv",
    "historical_xt":EXPERIMENTS/"RSoft_OPTICAL_VALIDATION_PHASE4/02_crossing_crosstalk/native_and_inherited_evidence.csv",
    "G_verification":g.ROOT/"G_verification.json", "H_handoff":H/"I_HANDOFF.json",
    "H_priorities":H/"real_angle_priorities.csv",
}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def digest(path):
    import hashlib
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024**2),b""):
            h.update(block)
    return h.hexdigest()


def save(path, obj):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    tmp.replace(path)


def write(name,rows):
    if not rows:
        return
    fields=list(dict.fromkeys(k for row in rows for k in row))
    path=ROOT/name
    temp=path.with_suffix(".tmp")
    with temp.open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fields)
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def from_repo(path):
    return path.relative_to(REPO).as_posix()


def records():
    summary = load(ROOT/"native_queue_summary.json")
    for name, entry in summary["native_cases"].items():
        if entry["status"] not in ("completed","cache_hit"):
            continue
        path = ROOT/entry["path"]
        cfg = load(path/"case.json")
        result = load(path/"result.json")
        assert result["success"] and result["native_returncode"]==0 and cfg["input_key"]==entry["input_key"]
        actual = {p.name:digest(p) for p in path.iterdir() if p.is_file() and p.name!="result.json"}
        if actual!=result["sha256"]:
            raise RuntimeError(f"Native output changed after solve: {path}")
        yield name,path,cfg,result


def reduce_native(entry,basis):
    name,path,cfg,_=entry
    common=dict(case=name,angle_deg=cfg["angle_deg"],source_port=cfg["source"],
        geometry=cfg["geometry"],requested_mode=cfg["requested_mode"],grid_um=cfg["grid_um"],
        case_path=from_repo(path),solver=cfg["solver"],input_key=cfg["input_key"])
    if "BeamPROP" in cfg["solver"]:
        with (path/"out.mon").open() as f:
            header=[f.readline().strip() for _ in range(5)]
            values=np.loadtxt(f,ndmin=2)
        assert np.all(np.diff(values[:,0])>0) and np.isfinite(values).all() and values.shape[1]==8
        incident=values[0,1 if cfg["requested_mode"]==0 else 3]
        assert values[0,2]>0
        purity=float(incident/values[0,2])
        valid=.98<=purity<=1.02
        return [dict(common, port=p,mode_scope=s,monitor_header=json.dumps(header),
                incident_scalar_power=float(incident),incident_total_window=float(values[0,2]),
                output_raw=float(values[-1,cols].sum()),ratio=float(values[-1,cols].sum()/incident) if valid else None,
                requested_mode_fraction=purity,incidence_verified=valid,
                output_total_window=float(values[-1,2]),port_z_um=float(values[-1,0]),
                z_step_um=cfg["z_step_um"],pad_um=cfg["pad_um"],pade_order=cfg["pade_order"],
                configuration=cfg["configuration"])
                for p,scopes in (("P2",(("fund",[1]),("guided_scalar_three",[1,3,4]))),
                                 ("P3",(("fund",[5]),("guided_scalar_three",[5,6,7])))) for s,cols in scopes]
    t,y,masks=scalar_series(path)
    assert set(masks)=={m["net"] for m in cfg["monitors"].values()} and all(mask==128 for mask in masks.values())
    assert t[-1]-16*1.31>=t[0] and np.isfinite(t).all()
    means={p:[window(t,y[m["net"]],t[-1]-8*1.31*k,1.31) for k in (0,1)]
           for p,m in cfg["monitors"].items()}
    rows=[]
    for p,m in cfg["monitors"].items():
        x,y,f,_=port(path,m["field"])
        theta=math.radians(m["phi_deg"])
        ef=math.cos(theta)*f[0]-math.sin(theta)*f[2]
        hf=math.cos(theta)*f[3]-math.sin(theta)*f[5]
        tangent=np.stack((ef,f[1],hf,f[4]))
        guess=modal(y,x,tangent,basis)
        result=dict(common,port=p,mode_scope="net_window_and_vector_fit",
            net_tail=means[p][0],net_previous=means[p][1],net_four_port_sum=sum(v[0] for v in means.values()),
            four_port_sum_scope="four cropped windows; excludes radiation elsewhere; not a closed surface",
            input_net_inward=-means[cfg["source"]][0],port_xyz=json.dumps(m["xyz_um"]),
            port_normal=json.dumps(m["normal"]),port_phi_deg=m["phi_deg"],
            flux_dft_outward=integrate(flux(tangent),x,y),
            flux_dft_no_rotation=integrate(flux(f[[0,1,3,4]]),x,y),
            stop_actual_ct_um=float(t[-1]),dt_actual_ct_um=float(t[1]-t[0]),
            aperture_um=cfg["aperture_um"],pml_um=cfg["pml_um"],xz_half_um=cfg["xz_half_um"],
            launch_power_requested=cfg["launch_power_requested"],source_xyz=json.dumps(cfg["source_xyz_um"]),
            field_scope="global components rotated into outward normal; G vector reference; direction fit uncalibrated")
        amp=np.asarray(json.loads(guess["coefficients_ri"]))
        result.update(guess,fit_fund_inward_unscaled=float(np.sum(amp[6:8]**2)))
        rows.append(result)
    return rows


def reduce_parallel(entries,basis,workers):
    active=0
    peak=0
    activity=threading.Lock()
    done=threading.Event()
    samples=[]

    def run(entry):
        nonlocal active,peak
        with activity:
            active+=1
            peak=max(peak,active)
        try:
            return reduce_native(entry,basis)
        finally:
            with activity:
                active-=1

    def sample():
        psutil.cpu_percent()
        while not done.wait(.15):
            with activity:
                n=active
            samples.append(dict(utc=g.now(),workers=workers,active=n,cpu_percent=psutil.cpu_percent(),
                available_bytes=psutil.virtual_memory().available, disk_free_bytes=psutil.disk_usage(str(ROOT.anchor)).free,
                current_rss=psutil.Process().memory_info().rss))

    before=time.monotonic()
    monitor=threading.Thread(target=sample)
    monitor.start()
    try:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            groups=list(pool.map(run,entries))
    finally:
        done.set()
        monitor.join()
    return [x for group in groups for x in group], samples, dict(
        concurrency_peak=peak, seconds=time.monotonic()-before, sample_count=len(samples),
        cpu_mean=float(np.mean([s["cpu_percent"] for s in samples])) if samples else None,
        cpu_peak=max((s["cpu_percent"] for s in samples),default=None))


def port_calibration(fw):
    rows=[]
    for label in ("cal_","untilted_"):
        for source in q.PORTS:
            sample=fw.get(label+source,{})
            if not sample:
                continue
            through=q.THROUGH[source]
            incoming=sample[source]
            outgoing=sample[through]
            incident=incoming["input_net_inward"]
            ratio=outgoing["net_tail"]/incident if incident>0 else None
            blank=max(abs(sample[p]["net_tail"]/incident) for p in q.CROSS[source]) if incident>0 else None
            direction=(incoming["net_tail"]<0 and outgoing["net_tail"]>0 and
                       incoming["flux_dft_outward"]<0 and outgoing["flux_dft_outward"]>0)
            scale_db=db(ratio)
            fit_reverse=outgoing["projected_back_6"]/outgoing["projected_fwd_6"]
            rows.append(dict(group=label.rstrip("_"),source_port=source,through_port=through,
                inward_net=incident,outward_net=outgoing["net_tail"],through_to_input=ratio,
                through_to_input_db=scale_db,sign_mapping_pass=direction,
                strongest_nominal_blank_net_ratio=blank,
                through_wrong_direction_fit_ratio=fit_reverse,
                through_DFT_to_native_net=outgoing["flux_dft_outward"]/outgoing["net_tail"],
                absolute_through_pass=direction and scale_db is not None and abs(scale_db)<=.005,
                weak_direction_gate_ratio=1e-9,weak_direction_pass=fit_reverse<=1e-9,
                input_6mode_coefficients_ri=incoming["coefficients_ri"],
                output_6mode_coefficients_ri=outgoing["coefficients_ri"],source=incoming["case_path"]))
    return rows


def relative_observations(fw):
    candidates=[]
    for name, sample in fw.items():
        base=next(iter(sample.values()))
        if base["geometry"] not in ("crossing","noncrossing"):
            continue
        source=base["source_port"]
        if name.startswith(("oblique_","fileglobal_")):
            ref=name.removesuffix("_crossing")+"_blank"
        elif name.startswith("orth_P1_crossing_"):
            ref=name.replace("_crossing_","_blank_")
        elif name=="untilted_P1_cross":
            ref="untilted_P1"
        else:
            ref="cal_"+source+("_mode2" if base["requested_mode"]==2 else "")
        if ref not in fw:
            continue
        control=fw[ref]
        incoming=control[source]["input_net_inward"]
        if incoming<=0:
            continue
        for p in q.CROSS[source]:
            a,b=sample[p],control[p]
            for scope,k in (("fund_pair","projected_fund_pair"),("guided_vector_six","projected_fwd_6"),
                            ("signed_net_window","net_tail")):
                denom=control[source]["projected_back_6"] if scope!="signed_net_window" else incoming
                if denom<=0:
                    continue
                power,background=a[k]/denom,b[k]/denom
                tail_variation=max(abs(a["net_tail"]-a["net_previous"]),
                                   abs(b["net_tail"]-b["net_previous"]))/incoming
                candidates.append(dict(case=name,angle_deg=base["angle_deg"],source_port=source,
                    output_port=p,requested_mode=base["requested_mode"],geometry=base["geometry"],
                    observable=scope,linear_diagnostic_cross=power,linear_blank=background,
                    signed_pair_minus_blank=power-background,db_diagnostic=db(power),
                    net_tail_window_variation=tail_variation if scope=="signed_net_window" else None,
                    diagnostic_line_linear=10*max(abs(background),tail_variation) if scope=="signed_net_window" else None,
                    crossing_source=a["case_path"],blank_source=b["case_path"],
                    normalization="same launched blank incident proxy; vector fit or signed net window; uncalibrated"))
    return candidates


def bpm_observations(bpm):
    out=[]
    key=lambda r:(r["case"],r["port"],r["mode_scope"])
    base={key(r):r for r in bpm if r["geometry"]=="blank"}
    for r in bpm:
        if r["geometry"]!="crossing":
            continue
        ref=base.get(key(dict(r,case=r["case"].removesuffix("_crossing")+"_blank")))
        if ref is None or not r["incidence_verified"] or not ref["incidence_verified"]:
            continue
        out.append(dict(r, blank_case_path=ref["case_path"], blank_ratio=ref["ratio"],
            blank_input_power=ref["incident_scalar_power"],
            blank_window_ratio=ref["output_total_window"]/ref["incident_total_window"],
            relative_db=db(r["ratio"]),background_line_db=db(10*ref["ratio"]),
            resolvable_in_pair=r["ratio"]>10*ref["ratio"],
            observation="one-polarization scalar, forward-only",admitted=False))
    return out


def g4_audit():
    rows=read(SOURCES["frozen_events"])
    summary={}
    for scope in ("fund","guided"):
        totals=Counter(r[f"{scope}_xt_coverage"] for r in rows)
        by_port={p:dict(Counter(r[f"{scope}_xt_coverage"] for r in rows if r["branch"]==p))
                 for p in ("P3","P4")}
        values=totals["engineering_proxy"]+totals["actual_event"]+totals["direct_angle"]
        actual=totals["actual_event"]
        summary[scope]=dict(frozen_categories=dict(totals),frozen_by_branch=by_port,
            frozen_populated=values,frozen_populated_percent=values/len(rows)*100,
            frozen_actual_direct=actual,frozen_actual_percent=actual/len(rows)*100,
            after_I_actual_direct=actual,new_direct=0)
    ids={"610","138","857","535","662","581"}
    events={}
    segments={}
    with SOURCES["frozen_event_geometry"].open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            if r["scheme"]!="G4":
                continue
            if r["record_type"]=="crossing" and r["id"] in ids:
                events[r["id"]]=r
            if r["record_type"] in ("line","arc"):
                segments[r["route_a"],r["segment_a"]]=r
    priorities={round(float(x["representative_angle_deg"]),6):int(x["event_count"])
                for x in read(SOURCES["H_priorities"]) if x["scheme"]=="G4"}
    mapping=[]
    for event_id,r in sorted(events.items(),key=lambda v:int(v[0])):
        xy=np.array([float(r["x_mm"]),float(r["y_mm"])])
        tangents=[]
        for leg in ("a","b"):
            seg=segments[r[f"route_{leg}"],r[f"segment_{leg}"]]
            geom=json.loads(seg["members"])
            if "center" in geom and geom["kind"]=="arc":
                radius=xy-np.array(geom["center"])
                tangent=np.array([-radius[1],radius[0]])*np.sign(float(r[f"kappa_{leg}_mm_inv"]))
            else:
                tangent=np.array(geom["p1"])-np.array(geom["p0"])
            tangents.append(tangent/np.linalg.norm(tangent))
        ta,tb=tangents
        dot=float(ta@tb)
        # At 90 degrees the frozen sign-of-dot tie has no direction information.
        # Choose B-forward as P3 by explicit route chainage and preserve the handedness.
        sign=1 if dot>=-1e-8 else -1
        assert abs(math.degrees(math.acos(min(1.,abs(dot))))-float(r["angle_deg"]))<.01
        for p,leg,direction,normal in (("P1","a",-1,-ta),("P2","a",1,ta),
              ("P3","b",sign,sign*tb),("P4","b",-sign,-sign*tb)):
            mapping.append(dict(event_id=event_id,angle_deg=float(r["angle_deg"]),
                occurrence_count=priorities.get(round(float(r["angle_deg"]),6)),
                structure=r["structure"],frozen_branch=r["direction"],port=p,
                route=r[f"route_{leg}"],segment=r[f"segment_{leg}"],chainage_mm=r[f"s_{leg}_mm"],
                outward_chainage_direction=direction,outward_board_x=float(normal[0]),
                outward_board_y=float(normal[1]),kappa_mm_inv=r[f"kappa_{leg}_mm_inv"],
                signed_dot=dot,board_x_mm=r["x_mm"],board_y_mm=r["y_mm"],board_z_mm=r["z_a_mm"],
                use="geometric only; at 90 degrees route +s ties to P3",source=r["source"]))
    return dict(undirected_events=len(rows)//2,directed_events=len(rows),**summary),mapping



def historical_fullwave():
    """Re-audit the original Phase 1 files before using historical directional monitor diagnostics."""
    sources={}
    origin=g.ORIGINAL/"06_crossing"
    pattern=re.compile(r"fdtd_cross_a([\d.]+)_d0_g([\d.]+)_z1_p([\d.]+)_(control|pair)")
    for folder in sorted(origin.iterdir()):
        match=pattern.fullmatch(folder.name)
        if not match:
            continue
        angle,grid,margin=map(float,match.groups()[:3])
        markers=sorted(folder.glob("*/success.json"))
        if not markers:
            continue
        candidates=[(marker,load(marker)) for marker in markers]
        marker,manifest=max(candidates,key=lambda item:int(item[1]["attempt"].removeprefix("attempt-")))
        directory=marker.parent/manifest["attempt"]
        if not all(digest(directory/n)==v for n,v in manifest["output_sha256"].items()):
            raise RuntimeError(f"Original native file hash mismatch: {directory}")
        deck=(directory/"design.ind").read_text(encoding="ascii")
        launches=re.findall(r"\nlaunch_field [0-9]+\n(.*?)end launch_field",deck,re.S)
        assert len(launches)==1 and "launch_pathway = 1" in launches[0] and "launch_type = LAUNCH_WGMODE" in launches[0]
        monitors=re.findall(r"\ntime_monitor (\d+)\n(.*?)end time_monitor",deck,re.S)
        assert len(monitors)==4
        names={int(index):p for p,(index,_) in zip(("P2","P3","P4","P1"),monitors)}
        with (directory/"out.tmn").open() as f:
            headings=[[int(tok) for tok in f.readline().split(":",1)[1].split()] for _ in range(3)]
            a=np.loadtxt(f)
        t=a[:,0]
        assert np.isfinite(a).all() and np.all(np.diff(t)>0) and len(headings[1])==a.shape[1]-1
        measures={}
        for mask,idx,v in zip(headings[1],headings[2],a[:,1:].T):
            signed=v*np.abs(v) if mask==128 else v*v
            measures[names[idx],mask]=[window(t,signed,t[-1]-1.31*8*k,1.31) for k in (0,1)]
        assert len(measures)==8
        sources[angle,grid,margin,match[4]]=(directory,measures,digest(directory/"design.ind"),
             manifest["output_sha256"]["out.tmn"],float(t[-1]),float(t[1]-t[0]))
    rows=[]
    for (angle,grid,margin,kind), own in sources.items():
        if kind!="pair":
            continue
        blank=sources[angle,grid,margin,"control"]
        for port_name in ("P3","P4"):
            for mask in (1024,128):
                def incident(obs):
                    return [abs(x) for x in obs[1]["P1",mask]]
                cross_in,blank_in=incident(own),incident(blank)
                cross_out=own[1][port_name,mask]
                blank_out=blank[1][port_name,mask]
                pair=[a/b if b>0 else None for a,b in zip(cross_out,cross_in)]
                control=[a/b if b>0 else None for a,b in zip(blank_out,blank_in)]
                floor=max(abs(control[0]),abs(control[0]-control[1]),abs(pair[0]-pair[1])) if all(
                    x is not None for x in pair+control) else None
                rows.append(dict(angle_deg=angle,grid_um=grid,window_half_um=margin,
                    solver="RSoft FullWAVE 2020.03",source_port="P1",output_port=port_name,
                    observable="unseparated modal overlap" if mask==1024 else "signed cropped net window",
                    cross_incident_raw=cross_in[0],blank_incident_raw=blank_in[0],
                    crossing_power_raw=cross_out[0],blank_power_raw=blank_out[0],
                    cross_incident_proxy_ratio=pair[0],blank_incident_proxy_ratio=control[0],
                    tail8_previous8_difference=abs(pair[0]-pair[1]) if None not in pair else None,
                    conditional_diagnostic_line=10*floor if floor is not None else None,
                    crossing_original_path=str(own[0]),blank_original_path=str(blank[0]),
                    crossing_deck_sha256=own[2],blank_deck_sha256=blank[2],
                    crossing_tmn_sha256=own[3],blank_tmn_sha256=blank[3],
                    crossing_end_ct_um=own[4],crossing_sampling_ct_um=own[5],
                    status="historical same-deck observable; no direction or scale release"))
    return rows

def main():
    entries=list(records())
    history=historical_fullwave()
    write("historical_original_port_recalculation.csv",history)
    base, modal_hashes=vectors()
    a,x,one=reduce_parallel(entries,base,1)
    if psutil.virtual_memory().available >= 3.5*2**30 and psutil.cpu_percent(interval=.25)<85:
        b,y,two=reduce_parallel(entries,base,2)
        assert a==b, "Independent postprocessing changed numeric results"
    else:
        b,y,two=a,[],dict(status="host admission deferred")
    write("postprocess_resource_usage.csv",x+y)
    fw={}
    bp=[]
    for r in b:
        if "BeamPROP" in r["solver"]:
            bp.append(r)
        else:
            fw.setdefault(r["case"],{})[r["port"]]=r
    calibrations=port_calibration(fw)
    relatives=relative_observations(fw)
    bpdiag=bpm_observations(bp)
    write("native_port_observables.csv",b)
    write("directional_calibration.csv",calibrations)
    write("fullwave_relative_diagnostics.csv",relatives)
    write("beamprop_forward_diagnostics.csv",bpdiag)
    write("beamprop_input_mode_checks.csv",[dict(case=x["case"],requested_mode=x["requested_mode"],
        requested_mode_ratio=x["requested_mode_fraction"],native_input_total=x["incident_total_window"],
        input_verified=x["incidence_verified"],case_path=x["case_path"]) for x in bp if x["port"]=="P2" and x["mode_scope"]=="fund"])
    resources=read(ROOT/"native_resource_usage.csv")
    results=load(ROOT/"native_queue_summary.json")
    coverage,mapping=g4_audit()
    write("board_port_mapping.csv",mapping)
    save(ROOT/"g4_coverage_vs_frozen.json",coverage)
    save(ROOT/"postprocess_verification.json",dict(native_verified=len(entries),historical_original_paired_port_rows=len(history),native_cases=results["native_cases"],
        native_samples=len(resources),native_peak_concurrency=1 if resources else 0,
        native_cpu_mean=float(np.mean([float(r["cpu_percent"]) for r in resources])) if resources else None,
        native_cpu_max=max((float(r["cpu_percent"]) for r in resources),default=None),
        min_memory_gib=min((int(r["available_bytes"])/2**30 for r in resources),default=None),
        free_disk_min_gib=min((int(r["disk_free_bytes"])/2**30 for r in resources),default=None),
        max_native_rss_mib=max((int(r["rss_bytes"])/2**20 for r in resources),default=None),
        light_worker_trial_1=one,light_worker_trial_2=two,modal_source_sha256=modal_hashes,
        source_files={k:{"path":from_repo(p),"sha256":digest(p)} for k,p in SOURCES.items()},
        native_result_sha256={n:digest(p/"result.json") for n,p,*_ in entries}))


if __name__=="__main__":
    main()

