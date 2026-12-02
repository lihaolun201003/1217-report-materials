"""Reduce H results and compile the 21-angle gate table without writing the optical database."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

H = Path(__file__).resolve().parent
P = H.parent
E = P.parent
S = E/"RSoft_OPTICAL_VALIDATION_PHASE3"
A = P/"00_audit"
G = P/"G_fullwave_power_normalization"
V1 = E/"RSoft_FINAL/optical_database/crossing_loss_final.csv"
LEDGER = E/"RSoft_FINAL/evidence/native_run_ledger.csv"
PH4 = E/"RSoft_OPTICAL_VALIDATION_PHASE4/crossing_database_final.csv"
BPM = S/"05_crossing_database/native_modal_metrics.csv"
FW = S/"02_fullwave_convergence/native_port_metrics.csv"
GPOWER = G/"absolute_power_calibration.csv"
ORIG = E.parent.parent/"\u4eff\u771f/RSoft_OPTICAL_VALIDATION_1024"
OUTPUTS = ("crossing_loss_final_v2.csv","native_paired_power.csv","historical_configuration_evidence.csv",
           "convergence_checks.csv","real_angle_priorities.csv","raw_data_index.csv","independent_recalculation.csv")


def read(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write(name, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(k for r in rows for k in r))
    path=H/name
    temp=path.with_suffix(".tmp")
    with temp.open("w",encoding="utf-8",newline="") as stream:
        table=csv.DictWriter(stream,fields)
        table.writeheader()
        table.writerows(rows)
    temp.replace(path)


def save(name, obj):
    dst=H/name
    tmp=dst.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
    tmp.replace(dst)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest() if hasattr(hashlib,"file_digest") else streamhash(stream)


def streamhash(stream):
    h=hashlib.sha256()
    for chunk in iter(lambda:stream.read(1024**2),b""):
        h.update(chunk)
    return h.hexdigest()


def db(ratio):
    return -10*math.log10(ratio) if ratio>0 else None


def source(path):
    return path.relative_to(E.parent).as_posix()


def angle(value):
    return round(float(value),10)


def decimal_loss(numbers):
    values=[Decimal(str(n)) for n in numbers]
    with localcontext() as ctx:
        ctx.prec=45
        a,b,c,d=values
        return float(-10*((a*d)/(b*c)).log10())


def read_trace(path, skip):
    with path.open() as stream:
        headers=[stream.readline().split(":",1)[1].split() for _ in range(skip)]
        data=np.loadtxt(stream,ndmin=2)
    assert np.isfinite(data).all() and len(data)>1 and np.all(np.diff(data[:,0])>0), path
    return headers,data


def mean(t, v, end):
    start=end-8*1.31
    assert t[0]<=start and end<=t[-1]
    nodes=np.r_[start,t[(t>start)&(t<end)],end]
    return float(np.trapezoid(np.interp(nodes,t,v),nodes)/(end-start))


def fw_trace(run, cfg):
    headers,data=read_trace(run/"out.tmn",3)
    masks,ids=([int(v) for v in row] for row in headers[1:])
    assert len(ids)==data.shape[1]-1 and set(ids)==set(cfg["monitors"].values()), run
    channels={}
    for name, identifier in cfg["monitors"].items():
        i=ids.index(identifier)
        assert masks[i]==(128 if name.startswith("flux") else 1024), (run,name)
        signal=data[:,i+1]
        channels[name]=np.sign(signal)*signal**2 if masks[i]==128 else signal**2
    return data[:,0],channels


def read_cases():
    queue=load(H/"native_queue_summary.json")
    found=[]
    for name,r in queue["native_cases"].items():
        if r["status"] not in ("completed","cache_hit"):
            continue
        run=H/r["path"]
        cfg=load(run/"case.json")
        result=load(run/"result.json")
        assert result["success"] and result["native_returncode"]==0
        for filename in ["case.json","design.ind","log.txt",*(["out.mon","out.fld"] if cfg["solver"]=="bpm" else ["out.tmn","out.ptm"])]:
            assert digest(run/filename)==result["sha256"][filename], (run,filename)
        found.append((name,run,cfg,result))
    return found


def raw_observation(solver, kind, a, run, ctrl, pc, pi, sc, si, **metadata):
    ratio=(pc/pi)/(sc/si) if pi>0 and si>0 and sc>0 else 0.0
    return dict(angle_deg=a,solver=solver,observable=kind,pair=run,control=ctrl,
                cross_output_power=pc,cross_input_power=pi,straight_output_power=sc,straight_input_power=si,
                cross_raw_il_db=db(pc/pi) if pi>0 else None,straight_raw_il_db=db(sc/si) if si>0 else None,
                excess_il_db=db(ratio),output_only_excess_il_db=db(pc/sc) if sc>0 else None,**metadata)


def native():
    cases=read_cases()
    names={c[0]:c for c in cases}
    out=[]
    seen=set()
    for name,run,config,_ in cases:
        if not config["pair"] or not name.endswith("_pair"):
            continue
        ctl=names.get(name.removesuffix("_pair")+"_control")
        if ctl is None:
            continue
        _,ref,control,_=ctl
        if (run,ref) in seen:
            continue
        seen.add((run,ref))
        meta_keys=(["grid_um","step_um","pad_um","pade_order"] if config["solver"]=="bpm" else
                   ["grid_um","stop_time_um","pml_um","half","dt_requested","domain_um","source_z","aperture_um","monitor_step_requested"])
        assert not control["pair"]
        assert all(config[k]==control[k] for k in meta_keys+["version","exe_sha256","args","aux_sha256"]), run
        a=config["angle_deg"]
        meta={k:config[k] for k in meta_keys}
        if config["solver"]=="bpm":
            phead,p=read_trace(run/"out.mon",5)
            chead,c=read_trace(ref/"out.mon",5)
            assert phead==chead and p.shape[1]==c.shape[1]==8 and p[0,0]==c[0,0]==0 and p[-1,0]==c[-1,0]
            for scope,ids in [("fund",[1]),("guided_scalar_three",[1,3,4])]:
                r=raw_observation("BeamPROP",scope,a,source(run),source(ref),float(sum(p[-1,ids])),
                                  float(p[0,1]),float(sum(c[-1,ids])),float(c[0,1]),**meta)
                out.append(dict(r,port_z_um=float(p[-1,0]),cross_window_total=float(p[-1,2]),
                                straight_window_total=float(c[-1,2]),series="normal_core",origin="H_native"))
            continue
        tp,p=fw_trace(run,config)
        tc,c=fw_trace(ref,control)
        assert np.array_equal(tp,tc), (run,ref)
        tend=float(tp[-1])
        # Common physical timestamps. The first interval in this native trace equals the output step.
        log=(run/"log.txt").read_text(errors="replace")
        nums=re.search(r"NX=(\d+) NY=(\d+) NZ=(\d+), NT=(\d+)",log)
        dt_auto=re.search(r"Auto Time Step = ([0-9.eE+-]+)",log)
        code=tuple(map(int,nums.groups())) if nums else None
        actual=float(dt_auto[1]) if dt_auto else (config["dt_requested"] if code and abs(code[3]*config["dt_requested"]-config["stop_time_um"])<config["dt_requested"] else None)
        fix="fixed_step_global_source" if config.get("source_location_request") else "auto_step_pathway_only_pilot"
        for kind in ("flux","fund_overlap","ey_file_overlap"):
            if f"{kind}_-9" not in p:
                continue
            for port in (9,11):
                for w in (0,1):
                    stop=tend-8*1.31*w
                    pin=mean(tp,p[f"{kind}_-9"],stop)
                    pout=mean(tp,p[f"{kind}_{port}"],stop)
                    cin=mean(tc,c[f"{kind}_-9"],stop)
                    cout=mean(tc,c[f"{kind}_{port}"],stop)
                    row=raw_observation("FullWAVE",kind,a,source(run),source(ref),pout,pin,cout,cin,**meta)
                    out.append(dict(row,port_z_um=port,window_age=w,window_begin_ct_um=stop-8*1.31,
                                    window_end_ct_um=stop,actual_dt_ct_um=actual,
                                    trace_interval_ct_um=float(np.median(np.diff(tp))),grid_counts=code,
                                    source_z_request=config["source_z"],
                                    incident_readout_gate="pass" if min(pin,cin)>=.01 else "weak_below_0.01",
                                    series=fix,origin="H_native"))
    return out


def archived():
    ledger={r["input_project"].removesuffix("/design.ind"):r for r in read(LEDGER)
            if r["phase"]=="3" and r["status"]=="success"}
    result=[]
    for fname,solver in ((BPM,"BeamPROP"),(FW,"FullWAVE")):
        for r in read(fname):
            a=angle(r["angle_deg"])
            if not 5<=a<=90 or r.get("port","through")!="through":
                continue
            for scope in ([r["scope"]] if solver=="BeamPROP" else ["fund","guided"]):
                case,ctrl=r["pair"],r["control"]
                ld,lc=ledger.get(case,{}),ledger.get(ctrl,{})
                base=dict(angle_deg=a,solver=solver,mode_scope=scope,pair=case,control=ctrl,
                          pair_input_sha256=ld.get("input_sha256"),control_input_sha256=lc.get("input_sha256"),
                          solver_sha256=ld.get("solver_sha256"),archive=source(fname),
                          grid_um=r["grid_um"],record_type="archived_native_derived")
                if solver=="BeamPROP":
                    result.append(dict(base,step_um=r["step_um"],pad_um=r["pad_um"],pade_order=r["pade_order"],
                                       cross_norm_power=r["through_power"],control_norm_power=r["through_control"],
                                       raw_il_db=r["raw_il_db"],excess_il_db=r["excess_il_db"]))
                else:
                    result.append(dict(base,**{k:r[k] for k in ("port_distance_um","half","modal","orthogonal","mpi",
                        "dt","shift","xpad_um","vertical_pad_um","stop_time_um","pad_um","pml_um","guided_reference_state")},
                        cross_norm_power=r[f"{scope}_power"],control_norm_power=r[f"{scope}_control"],
                        raw_il_db=r[f"{scope}_raw_il_db"],excess_il_db=r[f"{scope}_excess_il_db"],
                        tail_il_db=r[f"{scope}_tail_il_db"],incident_power=r["incident_power"],
                        control_incident_power=r["control_incident_power"]))
    return result


def selected_archive(archive):
    # Phase 3 selected +12 um for 45/60/75 degree fundamental and +10 um at 90.
    # Its guided monitor was available at the middle (10 um) port for 60/75.
    targets={"fund":{45:12,60:12,75:12,90:10},"guided":{45:12,60:10,75:10,90:10}}
    return {(r["pair"],r["mode_scope"]):r for r in archive if r["excess_il_db"] and
            (r["solver"]=="BeamPROP" or float(r["port_distance_um"])==targets[r["mode_scope"]].get(r["angle_deg"]))}


def recompute(archive, native_rows, db_rows):
    by_source=selected_archive(archive)
    derived=[]
    for row in archive:
        p,c=row["cross_norm_power"],row["control_norm_power"]
        v=row["excess_il_db"]
        if p and c and v and min(float(p),float(c))>0:
            new=decimal_loss((p,1,c,1))
            derived.append(dict(group="historical_"+row["solver"],angle_deg=row["angle_deg"],scope=row["mode_scope"],
                                source=row["pair"],stored_db=v,recomputed_db=new,delta_db=new-float(v)))
    for row in native_rows:
        if row["excess_il_db"] is not None:
            vals=[row[k] for k in ("cross_output_power","cross_input_power","straight_output_power","straight_input_power")]
            new=decimal_loss(vals)
            derived.append(dict(group="H_"+row["solver"],angle_deg=row["angle_deg"],scope=row["observable"],
                                source=row["pair"],stored_db=row["excess_il_db"],recomputed_db=new,
                                delta_db=new-row["excess_il_db"]))
    for row in db_rows:
        a,scope=angle(row["angle_deg"]),row["mode_scope"]
        cases=[p.split("RSoft_OPTICAL_VALIDATION_PHASE3/",1)[-1] for p in row["source"].split(" | ")]
        matched=[by_source.get((c,scope)) for c in cases]
        if any(not v for v in matched):
            continue
        if len(matched)>1:
            x,y=matched
            v=float(x["excess_il_db"])+(a-x["angle_deg"])/(y["angle_deg"]-x["angle_deg"])*(
                float(y["excess_il_db"])-float(x["excess_il_db"]))
        else:
            v=float(matched[0]["excess_il_db"])
        derived.append(dict(group="FINAL_v1",angle_deg=a,scope=scope,source=row["source"],
                            stored_db=row["value_db"],recomputed_db=v,delta_db=v-float(row["value_db"])))
    for row in read(GPOWER):
        if row["kind"]!="paired_native_window_flux_scenario":
            continue
        vals=[row[k] for k in ("flux_out","flux_in","reference_flux_out","reference_flux_in")]
        v=decimal_loss(vals)
        derived.append(dict(group="G_paired_window_flux_D",angle_deg=90,scope="flux",source=row["case"],
                            stored_db=-float(row["output_input_db"]),recomputed_db=v,
                            delta_db=v+float(row["output_input_db"])))
    return derived


def hist_settings(r):
    return (float(r["grid_um"]),float(r["step_um"]),float(r["pad_um"]),int(r["pade_order"]))


def bp_gate(a, scope, archive, native_rows, observed):
    historical=[r for r in archive if r["solver"]=="BeamPROP" and r["mode_scope"]==scope and r["angle_deg"]==a]
    fresh=[r for r in native_rows if r["solver"]=="BeamPROP" and angle(r["angle_deg"])==a
           and r["observable"]==("guided_scalar_three" if scope=="guided" else scope)]
    points={hist_settings(r):dict(r,value=float(r["excess_il_db"]),origin="archive") for r in historical}
    dup=[]
    for r in fresh:
        key=hist_settings(r)
        if key in points:
            dup.append(abs(points[key]["value"]-r["excess_il_db"]))
        points[key]=dict(r,value=r["excess_il_db"],origin="H_native")

    same={g:points[(g,.35,24,2)] for g in (.25,.175,.125) if (g,.35,24,2) in points}
    center=points.get((.175,.35,24,2))
    best=points.get((.125,.35,24,2))
    changes=[]
    for coarse,fine in zip((.25,.175),(.175,.125)):
        if coarse in same and fine in same:
            changes.append(same[fine]["value"]-same[coarse]["value"])
    controls={}
    if center:
        for name,key in (("step",(.175,.175,24,2)),("pad",(.175,.35,30,2)),("pade",(.175,.35,24,3))):
            if key in points:
                controls[name]=points[key]["value"]-center["value"]
    samples=[x["value"] for x in points.values() if x.get("value") is not None]
    envelope=max([abs(best["value"]-x) for x in samples],default=0) if best and len(samples)>1 else None
    # Sum of measured factor excursions around fixed controls, a deterministic diagnostic.
    u=(sum(map(abs,changes))+sum(map(abs,controls.values()))+
       max(dup,default=0.0)) if len(changes)==2 and len(controls)==3 else None
    evidence=bool(best and 5<=a<=30 and u is not None and best["value"]>0 and
                  u<=min(.005,best["value"]/3) and (envelope or 0)<=min(.005,best["value"]/3) and
                  all(p.get("pair") and p.get("control") for p in points.values()))
    if best and (envelope is None or envelope==0):
        envelope=observed if observed and observed>0 else None
    return dict(angle_deg=a,mode_scope=scope,solver="BeamPROP",fixed_spatial_levels=" ".join(map(str,same)),
                adjacent_coarse_to_mid_db=changes[0] if len(changes)==2 else None,
                adjacent_mid_to_fine_db=changes[-1] if len(changes)==2 else None,
                step_ofat_db=controls.get("step"),window_ofat_db=controls.get("pad"),pade_ofat_db=controls.get("pade"),
                max_cross_replication_difference_db=max(dup,default=None),observed_envelope_db=envelope,
                summed_factor_excursions_db=u,full_h_numeric_gate=evidence,
                source_pairs=" | ".join(x["pair"] for x in points.values()),
                outcome="fully_checked" if evidence else "incomplete_or_outside_forward_validation_domain"),best


def fw_gate(a, native_rows):
    group=[r for r in native_rows if r["solver"]=="FullWAVE" and angle(r["angle_deg"])==a
           and r["series"]=="fixed_step_global_source"]
    actual={r["actual_dt_ct_um"] for r in group if r["dt_requested"]==.081875}
    def select(grid=.27,stop=190,pml=2,half=True,dt=.081875,kind="fund_overlap",port=11,age=0):
        return next((r for r in group if (r["grid_um"],r["stop_time_um"],r["pml_um"],r["half"],
            r["dt_requested"],r["observable"],r["port_z_um"],r["window_age"])==(grid,stop,pml,half,dt,kind,port,age)),None)
    levels={g:r for g in (.32,.27,.24) if (r:=select(grid=g)) and r["excess_il_db"] is not None}
    center=levels.get(.27)
    best=levels.get(.24)
    changes={}
    if center:
        cases={"port":select(port=9),"time_window":select(age=1),"stop_time":select(stop=240),
               "pml":select(pml=3),"full_domain":select(half=False),"time_step":select(dt=.0655),
               "projection":select(kind="ey_file_overlap")}
        for k,r in cases.items():
            if r and r["excess_il_db"] is not None and center["excess_il_db"] is not None:
                changes[k]=r["excess_il_db"]-center["excess_il_db"]
        if center["output_only_excess_il_db"] is not None:
            changes["reference_definition"]=center["output_only_excess_il_db"]-center["excess_il_db"]
    d1=levels[.27]["excess_il_db"]-levels[.32]["excess_il_db"] if .27 in levels and .32 in levels else None
    d2=levels[.24]["excess_il_db"]-levels[.27]["excess_il_db"] if .24 in levels and .27 in levels else None
    max_change=max([abs(x) for x in [d1,d2,*changes.values()] if x is not None],default=None)
    u=(abs(d1)+abs(d2)+sum(map(abs,changes.values()))) if d1 is not None and d2 is not None and len(changes)==8 else None
    inputs=[r for r in group if r["observable"] in ("fund_overlap","ey_file_overlap")]
    minimum=min((min(r["cross_input_power"],r["straight_input_power"]) for r in inputs),default=None)
    full_checks=(u is not None and len(actual)==1 and None not in actual and minimum is not None and minimum>=.01)
    evidence=bool(full_checks and best and best["excess_il_db"]>0 and u<=min(.005,best["excess_il_db"]/3))
    return dict(angle_deg=a,mode_scope="fund",solver="FullWAVE",
                fixed_spatial_levels=" ".join(map(str,levels)),validated_time_steps=" ".join(str(t) for t in sorted(actual,key=str)),
                adjacent_coarse_to_mid_db=d1,adjacent_mid_to_fine_db=d2,**{k+"_ofat_db":v for k,v in changes.items()},
                observed_envelope_db=max_change,summed_factor_excursions_db=u,min_input_readout=minimum,
                matched_port_z_um=11,matched_window_periods=8,
                full_h_numeric_gate=evidence,source_pairs=" | ".join(r["pair"] for r in levels.values()),
                outcome="relative_fundamental_qualified" if evidence else "incomplete_or_unresolved"),(best or center or next(iter(levels.values()),None))


def priorities():
    idx=A/"REAL_GEOMETRY_REQUIREMENTS.csv"
    counts=defaultdict(Counter)
    reps={}
    projected=Counter()
    with idx.open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            record=r["record_type"]
            scheme=r["scheme"]
            if record not in ("crossing","projected_crossing") or not r["angle_deg"]:
                continue
            a=float(r["angle_deg"])
            if record=="projected_crossing":
                projected[scheme]+=a<5
                continue
            key=round(a,8)
            counts[scheme][key]+=1
            reps.setdefault((scheme,key),r)
    out=[]
    for scheme,group in counts.items():
        for a in dict.fromkeys([k for k,_ in group.most_common(8)]+sorted(group)[:3]):
            r=reps[scheme,a]
            out.append(dict(scheme=scheme,angle_bin_deg=a,representative_angle_deg=r["angle_deg"],
                            event_count=group[a],total_coplanar_events=sum(group.values()),minimum_angle_deg=min(group),
                            coplanar_events_below_5=sum(n for t,n in group.items() if t<5),
                            projected_events_below_5_excluded=projected[scheme],event_id=r["id"],route_a=r["route_a"],
                            route_b=r["route_b"],structure=r["structure"],source=r["source"]))
    return out


def rawindex(cases):
    files=[A/"EXPERIMENT_PRIORITY.json",A/"geometry_evidence.json",A/"database_evidence.json",
           A/"REAL_GEOMETRY_REQUIREMENTS.csv",G/"G_verification.json",G/"FULLWAVE_POWER_NORMALIZATION_REPORT.md",
           GPOWER,V1,LEDGER,PH4,BPM,FW,S/"02_fullwave_convergence/single_factor_differences.csv",
           S/"01_fullwave_solver_audit/index_rasterization.csv",
           S/"BEAMPROP_FULLWAVE_COMPARISON.md"]
    paths=[]
    for p in files:
        paths.append((p,"derived_archive_source",""))
    for _,run,meta,result in cases:
        fset=["case.json","result.json","design.ind","log.txt","stdout.log","stderr.log",
              *(["out.mon","out.fld"] if meta["solver"]=="bpm" else ["out.tmn","out.ptm"]),
              *meta["aux_sha256"]]
        paths.extend((run/f,"H_native",result["sha256"].get(f,"")) for f in fset if (run/f).is_file())
        modes=Path(meta["source_mode_dir"])
        paths.extend((p,"original_FemSIM_basis_source","") for p in modes.glob("out_*") if p.suffix in (".m00",".m01",".m02"))
    legacy=ORIG/"06_crossing"
    paths.extend((legacy/name,"original_Phase1_derived_pilot","")
                 for name in ("bpm_crossing.csv","fullwave_pilot.csv"))
    for pattern in ("bpm_cross_a*","wide_cross_a*","fdtd_cross_a*"):
        for case in legacy.glob(pattern):
            for p in case.rglob("*"):
                if p.is_file() and p.name in ("design.ind","execution.json","out.mon","out.tmn","out.ptm"):
                    paths.append((p,"original_Phase1_native_legacy_inventory",""))
    out=[]
    seen=set()
    for path,kind,claimed in paths:
        if path in seen:
            continue
        seen.add(path)
        sha=claimed or digest(path)
        if kind.startswith("original"):
            locator="authorized-original/"+path.relative_to(ORIG).as_posix()
        else:
            locator=source(path)
        out.append(dict(locator=locator,kind=kind,bytes=path.stat().st_size,sha256=sha))
    return out


def verify_archived_mesh(archive):
    sys.path.insert(0,str(H))
    from queue_h import BPM_ARGS, INSTALL, configuration
    from beamprop_normal_core import normal_width, remove_phase
    from convergence_runs import symbols
    from crossing import bpm_cross
    _,aux = configuration()
    aux_expected={name:hashlib.sha256(value).hexdigest() for name,value in aux.items()}
    exe_hash=digest(INSTALL/"bsimw32.exe")
    expected_options=dict(opt.split("=",1) for opt in BPM_ARGS)
    outcomes={}
    for row in archive:
        a=row["angle_deg"]
        if row["solver"]!="BeamPROP" or row["mode_scope"]!="fund" or a not in (7.5,12.5,25.) or hist_settings(row)!=(.25,.35,24,2):
            continue
        for pair,label in ((True,"pair"),(False,"control")):
            native=symbols(remove_phase(normal_width(bpm_cross(a,.25,.35,24,pair,0,True),a)),
                           {"pade_order":2,"pade_order_denominator":2})
            deck_hash=hashlib.sha256(native).hexdigest()
            evidence=S/row[label]/"execution.json"
            options=load(evidence)["parameters"]
            assert (row[f"{label}_input_sha256"]==deck_hash==options["input_sha256"] and
                    row["solver_sha256"]==exe_hash==options["solver_sha256"] and
                    aux_expected==options["auxiliary_sha256"] and
                    {k:str(v) for k,v in options["options"].items()}==expected_options), evidence
            outcomes[f"{a:g}_{label}"]={"design_sha256":deck_hash,
                                        "execution_record":source(evidence),"execution_sha256":digest(evidence)}
    assert len(outcomes)==6
    return outcomes


def historical_fw_grids(archive):
    settings=("port_distance_um","half","modal","orthogonal","mpi","dt","shift","xpad_um",
              "vertical_pad_um","stop_time_um","pad_um","pml_um","guided_reference_state")
    groups=defaultdict(dict)
    for r in archive:
        if r["solver"]=="FullWAVE" and r["excess_il_db"]:
            groups[(r["angle_deg"],r["mode_scope"],*(r[k] for k in settings))][float(r["grid_um"])]=r
    result=[]
    for (a,scope,*cfg),series in groups.items():
        if len(series)<2:
            continue
        fixed=sorted(series,reverse=True)
        dv=[float(series[f]["excess_il_db"])-float(series[c]["excess_il_db"]) for c,f in zip(fixed,fixed[1:])]
        result.append(dict(angle_deg=a,mode_scope=scope,solver="FullWAVE archive",
                           fixed_spatial_levels=" ".join(map(str,fixed)),
                           adjacent_coarse_to_mid_db=dv[0],adjacent_mid_to_fine_db=dv[1] if len(dv)>1 else None,
                           observed_envelope_db=max(map(abs,dv)),full_h_numeric_gate=False,
                           outcome="archive_config_grid_factor_auto_dt_not_verified_fixed",
                           source_pairs=" | ".join(series[g]["pair"] for g in fixed),
                           archived_settings=json.dumps(dict(zip(settings,cfg)),sort_keys=True)))
    return result


def main():
    gv=G/"G_verification.json"
    gdata=load(gv)
    gstate=load(P/"checkpoint.json")["task_G"]
    assert digest(gv)==gstate["verification_sha256"] and not gdata["calibrated_absolute"]
    base=read(V1)
    assert len(base)==42 and len({angle(r["angle_deg"]) for r in base})==21
    arch=archived()
    observations=native()
    certification=verify_archived_mesh(arch)
    priority=priorities()
    checks=[]
    out=[]
    fw_checks={}
    arch_idx=selected_archive(arch)
    for r in base:
        a,scope=angle(r["angle_deg"]),r["mode_scope"]
        candidate=float(r["value_db"])
        solver=r["solver"]
        prior=r["precision_state"]
        rel=r["source_status"]
        observed=float(r["observed_sensitivity_db"]) if r["observed_sensitivity_db"] else None
        source_ids=r["source"].split(" | ")
        historic=arch_idx.get((source_ids[0].split("RSoft_OPTICAL_VALIDATION_PHASE3/",1)[-1],scope),{})
        result=dict(angle_deg=a,mode_scope=scope,geometry="coplanar_line_line_same_z_true_normal_7um",
                    solver=solver,solver_version="RSoft 2020.03",evidence_grade=prior,release_admission="inherited_A" if prior=="A" else "withheld",
                    state=rel,record_type=r["record_type"],historical_value_db=candidate,historical_source=r["source"],
                    historical_grade=prior,historical_record_type=r["record_type"],historical_observed_sensitivity_db=observed if observed and observed>0 else None,
                    historical_archive_hash=digest(V1),historical_angular_table_sha256=digest(PH4),
                    power_definition="scalar projected mode 0" if scope=="fund" else "scalar sum of three transverse modes",
                    historical_port_z_um=historic.get("port_distance_um"),
                    raw_il_db=historic.get("raw_il_db") if len(source_ids)==1 else None,
                    control_raw_il_db=db(float(historic["control_norm_power"])) if len(source_ids)==1 and historic.get("control_norm_power") else None,
                    excess_il_db=candidate,observed_low_db=None,observed_high_db=None,
                    uncertainty_kind="missing_or_single_configuration",
                    uncertainty_db=None,domain="isolated coplanar line crossing, forward scalar; tested 5 to 30 deg",
                    pair_source=source_ids[0] if len(source_ids)==1 else None,
                    straight_reference=historic.get("control") if len(source_ids)==1 else None,
                    sample_candidate_db=None,sample_candidate_grade=None,sample_candidate_source=None,sample_straight_reference=None,
                    sample_raw_il_db=None,sample_reference_raw_il_db=None,
                    absolute_six_mode_grade="E")
        if solver=="BeamPROP":
            g,best=bp_gate(a,scope,arch,observations,observed)
            checks.append(g)
            if g["observed_envelope_db"] is not None:
                reference=best["value"] if best else candidate
                spread=g["observed_envelope_db"]
                result.update(observed_low_db=reference-spread,observed_high_db=reference+spread,

                              uncertainty_kind="observed_configuration_envelope")
            if prior=="A":
                result.update(uncertainty_db=observed,uncertainty_kind="inherited_observed_sensitivity")
            if a>30:
                result["domain"]="forward scalar diagnostics above 30 deg; independent FullWAVE screen"
                if a not in fw_checks:
                    fw_checks[a]=fw_gate(a,observations)
                    checks.append(fw_checks[a][0])
                _,alternate=fw_checks[a]
                if scope=="fund" and alternate:
                    result.update(alternate_solver="FullWAVE",alternate_candidate_grade="D",
                                  alternate_excess_il_db=alternate["excess_il_db"],
                                  alternate_pair=alternate["pair"],alternate_reference=alternate["control"])
            if best and best["origin"]=="H_native":
                result.update(sample_candidate_db=best["value"],sample_candidate_grade="A" if g["full_h_numeric_gate"] else "B",
                              sample_candidate_source=best["pair"],sample_straight_reference=best["control"],
                              sample_raw_il_db=best["cross_raw_il_db"],sample_reference_raw_il_db=best["straight_raw_il_db"])
                if prior!="A" and g["full_h_numeric_gate"]:
                    u=g["summed_factor_excursions_db"]
                    result.update(evidence_grade="A",release_admission="eligible_new_A",state="H_numerically_validated",
                                  record_type="native_paired_derived",excess_il_db=best["value"],raw_il_db=best["cross_raw_il_db"],
                                  control_raw_il_db=best["straight_raw_il_db"],pair_source=best["pair"],straight_reference=best["control"],
                                  uncertainty_db=u,uncertainty_kind="summed_observed_factor_excursions",
                                  observed_low_db=best["value"]-u,observed_high_db=best["value"]+u)
        else:
            if a not in fw_checks:
                fw_checks[a]=fw_gate(a,observations)
                checks.append(fw_checks[a][0])
            g,best=fw_checks[a]
            result["domain"]="isolated coplanar cross; only matched native relative overlap under stated settings"
            result["power_definition"]="historical relative fundamental overlap" if scope=="fund" else "historical relative overlap proxy; six-mode absolute power missing (E)"
            if scope=="guided":
                result.update(record_type="engineering_relative_overlap_proxy",uncertainty_kind="scope_not_calibrated")
            if observed and observed>0:
                result.update(observed_low_db=candidate-observed,observed_high_db=candidate+observed)
            if scope=="fund" and best:
                result.update(sample_candidate_db=best["excess_il_db"],sample_candidate_grade="A" if g["full_h_numeric_gate"] else "D",
                              sample_candidate_source=best["pair"],sample_straight_reference=best["control"],
                              sample_raw_il_db=best["cross_raw_il_db"],sample_reference_raw_il_db=best["straight_raw_il_db"])
                if g["full_h_numeric_gate"]:
                    u=g["summed_factor_excursions_db"]
                    result.update(evidence_grade="A",release_admission="eligible_new_A",state="H_relative_fundamental_validated",
                                  record_type="native_relative_overlap",excess_il_db=best["excess_il_db"],raw_il_db=best["cross_raw_il_db"],
                                  control_raw_il_db=best["straight_raw_il_db"],pair_source=best["pair"],straight_reference=best["control"],
                                  uncertainty_db=u,uncertainty_kind="summed_observed_factor_excursions",
                                  observed_low_db=best["excess_il_db"]-u,observed_high_db=best["excess_il_db"]+u)
        out.append(result)
    for a in sorted({angle(r["angle_deg"]) for r in observations}-{angle(r["angle_deg"]) for r in base}):
        if a<30:
            for scope in ("fund","guided"):
                checks.append(bp_gate(a,scope,arch,observations,None)[0])
        else:
            checks.append(fw_gate(a,observations)[0])
    checks.extend(historical_fw_grids(arch))
    recalc=recompute(arch,observations,base)
    recalc_stats={}
    for group in sorted({r["group"] for r in recalc}):
        rows=[r for r in recalc if r["group"]==group]
        recalc_stats[group]=dict(n=len(rows),max_abs_delta_db=max(abs(r["delta_db"]) for r in rows))
    assert recalc_stats["FINAL_v1"]["n"]==42 and recalc_stats["FINAL_v1"]["max_abs_delta_db"]<1e-10
    assert all(abs(r["delta_db"])<1e-9 for r in recalc if r["group"].startswith(("H_","G_")))
    cases=read_cases()
    for name,rows in zip(OUTPUTS,(out,observations,arch,checks,priority,rawindex(cases),recalc)):
        write(name,rows)
    statuses=load(H/"native_queue_summary.json")
    raw_resources=read(H/"native_resource_usage.csv")
    resources=[r for r in raw_resources if None not in r and all(v is not None for v in r.values())
               and re.fullmatch(r"\d{4}-\d{2}-\d{2}T.*",r["utc"])]
    host={r["utc"]:r for r in resources}
    variants_by_tick=defaultdict(set)
    for r in resources:
        variants_by_tick[r["utc"]].add(r["pid"])
    valid=[r for r in cases if r[0]==r[2]["family"]+("_pair" if r[2]["pair"] else "_control")]
    verification=dict(phase="H",queue_state=statuses["status"],scheduler_pid=statuses["scheduler_pid"],
                      solver_processes=statuses["solver_processes"],I_started=False,
                      total_target_angles=21,target_rows=42,grade_counts=dict(Counter(r["evidence_grade"] for r in out)),
                      release_counts=dict(Counter(r["release_admission"] for r in out)),
                      new_native_observations=len(observations),checked_successful_manifest_paths=len({x[1] for x in cases}),
                      native_status_counts=Counter(v["status"] for v in statuses["native_cases"].values()),
                      successful_native_counts=Counter(x[2]["solver"] for x in valid),
                      matched_BeamPROP_coarse_archive_inputs=certification,
                      recalc=recalc_stats,resources=dict(n_distinct_seconds=len(host),n_process_samples=len(resources),
                      malformed_pre_lock_resource_samples=len(raw_resources)-len(resources),
                      peak_pid_count_in_same_second=max(map(len,variants_by_tick.values()),default=0),
                      peak_dispatched=statuses["peak_dispatched"],
                      mean_cpu_percent=sum(float(r["cpu_percent"]) for r in host.values())/len(host),
                      max_cpu_percent=max(float(r["cpu_percent"]) for r in host.values()),
                      min_available_gib=min(int(r["available_bytes"]) for r in resources)/2**30,
                      min_disk_free_gib=min(int(r["disk_free_bytes"]) for r in resources)/2**30,
                      peak_sampled_process_rss_mib=max(int(r["rss_bytes"]) for r in resources)/2**20),
                      artifact_sha256={name:digest(H/name) for name in OUTPUTS},
                      fullwave_absolute_guided="E_uncalibrated_G",G_verification_sha256=digest(gv),database_rows_written=0, frozen_parameters=dict(wavelength_um=1.31, normalized_core_um=[7,7],
                      n_core=1.5065,n_cladding=1.5, nominal_propagation_loss_db_cm=.05,
                      local_simulated_propagation_loss_db_cm=0))
    save("H_verification.json",verification)
    print(json.dumps(verification,indent=2,ensure_ascii=False))


if __name__=="__main__":
    main()


