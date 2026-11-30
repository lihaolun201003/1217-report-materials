"""Read RSoft directional overlap and flux channels and retain matched reference powers."""
import csv
import re
import math
import numpy as np

from convergence_runs import ROOT,BASE
from summarize import csv_table,native_files,monitors

PORTS=("through","cross_plus","cross_minus","reflection","incident")


def table(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def db(x):
    return 10*math.log10(x) if x and x>0 else None


def bpm_rows():
    cases=dict(native_files("02_crossing_loss"))
    rows=[]
    for label,run in cases.items():
        m=re.fullmatch(r"a([0-9.]+)_g([0-9.]+)_z([0-9.]+)_p([0-9.]+)_(wide|paraxial)_pair",label)
        if not m or label[:-4]+"control" not in cases:
            continue
        control=cases[label[:-4]+"control"]
        _,out=monitors(run)
        _,ref=monitors(control)
        p=out[-1]
        q=ref[-1]
        incident=out[0,1]
        incident_ref=ref[0,1]
        angle,g,z,pad=map(float,m.groups()[:4])
        if abs(angle-5.153763)<1e-5:
            angle=5.153763
        for scope,main_ports,side_ports in (("fund",(1,),(5,)),("guided",(1,3,4),(5,6,7))):
            through,through_ref=p[list(main_ports)].sum(),q[list(main_ports)].sum()
            cross,floor=p[list(side_ports)].sum()/incident,q[list(side_ports)].sum()/incident_ref
            rows.append(dict(angle_deg=angle,grid_um=g,step_um=z,pad_um=pad,method=m[5],scope=scope,
                             launch_modal_power=incident,through_power=through/incident,
                             through_control_power=through_ref/incident_ref,
                             il_db=-db(through/incident),excess_il_db=-db((through/incident)/(through_ref/incident_ref)),
                             xt_plus_power=cross,xt_plus_control_power=floor,
                             xt_plus_db=db(cross) if cross>10*floor else None,
                             xt_floor_limited=bool(cross<=10*floor),output_z_um=p[0],
                             control_z_um=q[0],pair=run.relative_to(ROOT).as_posix(),
                             control=control.relative_to(ROOT).as_posix()))
    csv_table(ROOT/"02_crossing_loss"/"bpm_convergence.csv",rows)
    return rows


def native_tmn(folder):
    with (folder/"out.tmn").open() as f:
        index=list(map(int,f.readline().split(":",1)[1].split()))
        kind=list(map(int,f.readline().split(":",1)[1].split()))
        f.readline()
        trace=np.loadtxt(f,ndmin=2)
    if trace.shape[1]!=len(index)+1:
        raise ValueError(f"Unexpected monitor layout: {folder}")
    data={}
    for k,port in enumerate(zip(index,kind),1):
        # 128 is the signed square root of signed flux, 1024 is overlap amplitude.
        values=trace[:,k]**2
        if port[1]==128:
            values*=np.sign(trace[:,k])
        stop=trace[-1,0]
        # Evaluate two nonoverlapping windows at the end of the same calculation.
        p=[float(np.mean(values[(trace[:,0]>=i*stop)&(trace[:,0]<j*stop)]))
           for i,j in ((.65,.82),(.82,1.001))]
        data[port]=(p[1],abs(p[0]-p[1]),p[0])
    return data


def fdtd_rows():
    cases=dict(native_files("03_crossing_crosstalk"))
    rows=[]
    for label,run in cases.items():
        m=re.fullmatch(r"a([0-9.]+)_g([0-9.]+)_p([0-9.]+)_y([0-9.]+)_pml([0-9.]+)_t([0-9.]+)_ports([0-9.-]+)(_split)?(_modes)?(?:_mpi[24])?_pair",label)
        if not m:
            continue
        tag=label[:-5]
        control=cases.get(tag+"_control")
        if control is None and re.search(r"_mpi[24]$",tag):
            control=cases.get(re.sub(r"_mpi[24]$","",tag)+"_control")
        if control is None:
            continue
        p,q=native_tmn(run),native_tmn(control)
        a,g,pad,ypad,pml,stop=map(float,m.groups()[:6])
        distances=list(map(float,m[7].split("-")))
        separate=bool(m[8])
        scale=2 if separate else 1
        for j,d in enumerate(distances):
            incident_index=(5*j+4)*scale+1
            pin,pin_delta,pin_early=p[(incident_index,1024)]
            cin,cin_delta,cin_early=q[(incident_index,1024)]
            if min(pin,cin)<=0:
                continue
            for k,port in enumerate(PORTS,1):
                index=(5*j+k-1)*scale+1
                n,nd,n_early=p[(index,1024)]
                r,rd,r_early=q[(index,1024)]
                npow,npow_d,_=p[(index+int(separate),128)]
                rpow,rpow_d,_=q[(index+int(separate),128)]
                nrel,rrel=n/pin,r/cin
                guided,guide_ref,fund_two,fund_two_ref=None,None,None,None
                if m[9] and k in (1,2,3) and j==len(distances)//2:
                    idx=scale*5*len(distances)+6*(k-1)+1
                    guided=sum(p[(idx+i,1024)][0] for i in range(6))/pin
                    guide_ref=sum(q[(idx+i,1024)][0] for i in range(6))/cin
                    fund_two=sum(p[(idx+i,1024)][0] for i in range(2))/pin
                    fund_two_ref=sum(q[(idx+i,1024)][0] for i in range(2))/cin
                excess=-db(nrel/rrel) if port=="through" and min(nrel,rrel)>0 else None
                early=-db((n_early/pin_early)/(r_early/cin_early)) if excess is not None and min(
                    n_early,pin_early,r_early,cin_early)>0 else None
                rows.append(dict(angle_deg=a,grid_um=g,pad_um=pad,vertical_pad_um=ypad,pml_um=pml,stop_time_um=stop,
                                 port_distance_um=d,port=port,overlap_and_flux_separate=separate,overlap_incident=pin,overlap_control_incident=cin,
                                 fund_overlap_power=nrel,fund_overlap_control_power=rrel,
                                 tail_power_difference=nd/pin+nrel*pin_delta/pin,
                                 tail_control_difference=rd/cin+rrel*cin_delta/cin,
                                 flux_raw=npow,flux_control_raw=rpow,flux_tail_difference=npow_d,
                                 fundamental_polarization_pair_candidate=fund_two,
                                 fundamental_polarization_pair_control_candidate=fund_two_ref,
                                 guided_six_projection_candidate=guided,guided_six_control_candidate=guide_ref,
                                 excess_through_db=excess,excess_through_tail_delta_db=abs(excess-early)
                                 if early is not None else None,
                                 pair=run.relative_to(ROOT).as_posix(),control=control.relative_to(ROOT).as_posix()))
    csv_table(ROOT/"03_crossing_crosstalk"/"fullwave_convergence.csv",rows)
    return rows


def reference_table(name):
    exported=ROOT/"00_baseline_audit"/"reference_geometry"/("phase1_"+name)
    return table(exported if exported.is_file() else BASE/"06_crossing"/name)


def reduce():
    b,f=bpm_rows(),fdtd_rows()
    baseline=reference_table("bpm_crossing.csv")
    angles=(1,2,3,4,5,5.153763,7.5,10,12.5,15,20,25,30,35,40,45,50,55,60,65,70,75,80,85,90)
    previous_fdtd=reference_table("fullwave_pilot.csv")
    rows=[]
    for a in angles:
        x={"angle_deg":a,"beamprop_excess_il_fund_candidate_db":None,"beamprop_excess_il_guided_candidate_db":None,
           "beamprop_il_fund_candidate_db":None,"beamprop_il_guided_candidate_db":None,
           "beamprop_xt_forward_fund_candidate_db":None,"beamprop_xt_forward_guided_candidate_db":None,
           "beamprop_il_fund_observed_bound_db":None,"beamprop_il_guided_observed_bound_db":None,
           "beamprop_xt_fund_observed_bound_db":None,"beamprop_xt_guided_observed_bound_db":None,
           "fullwave_excess_il_fund_candidate_db":None,"fullwave_il_fund_candidate_db":None,
           "fullwave_xt_forward_fund_candidate_db":None,"fullwave_xt_backward_fund_candidate_db":None,
           "fullwave_excess_il_guided_candidate_db":None,"fullwave_il_guided_candidate_db":None,
           "fullwave_xt_forward_guided_candidate_db":None,"fullwave_xt_backward_guided_candidate_db":None,
           "fullwave_sampled_fund_xt_spread_db":None,"fullwave_sampled_il_spread_db":None,
           "fullwave_through_tail_power_change_fraction":None,"fullwave_through_control_tail_change_fraction":None,
           "fullwave_paired_excess_il_tail_delta_db":None,
           "fullwave_observed_xt_floor_plus_power":None,"fullwave_observed_xt_floor_minus_power":None,
           "fullwave_reference":"", "status":"", "beamprop_reference":""}
        cov=[]
        for kind in ("fund","guided"):
            family=[r for r in b if r["angle_deg"]==a and r["scope"]==kind]
            m=sorted([r for r in family if (r["method"],r["step_um"],r["pad_um"])==("wide",.35,24)],
                     key=lambda r:r["grid_um"])
            if m:
                t=m[0]
                x[f"beamprop_il_{kind}_candidate_db"]=t["il_db"]
                x[f"beamprop_excess_il_{kind}_candidate_db"]=t["excess_il_db"]
                x[f"beamprop_xt_forward_{kind}_candidate_db"]=t["xt_plus_db"]
                x["beamprop_reference"]=t["pair"]
                if len(m)>=2:
                    recent=m[:3]+[r for r in family if r['grid_um']==t['grid_um'] and r not in m]
                    err_il=max(abs(r["excess_il_db"]-t["excess_il_db"]) for r in recent)
                    err_xt=(max(abs(r["xt_plus_db"]-t["xt_plus_db"]) for r in recent)
                            if all(r["xt_plus_db"] is not None for r in recent) else None)
                    x[f"beamprop_il_{kind}_observed_bound_db"]=err_il
                    x[f"beamprop_xt_{kind}_observed_bound_db"]=err_xt
                    cov.append(f"bpm_{kind}:"+("tested_spread_within_target" if err_il<=.005 and err_xt is not None and err_xt<=1 else
                                                  "floor_or_above_target"))
            else:
                old=[r for r in baseline if float(r["angle_deg"])==a and float(r["vertical_gap_um"])==0]
                if old:
                    t=old[-1]
                    x[f"beamprop_excess_il_{kind}_candidate_db"]=t["il00_db" if kind=="fund" else "il_guided_db"]
                    x[f"beamprop_xt_forward_{kind}_candidate_db"]=t["xt_forward_00_db" if kind=="fund" else "xt_forward_guided_db"]
                    x["beamprop_reference"]="phase1:"+t["path"]
                    cov.append("phase1_bpm_screen")
        m=sorted([r for r in f if r["angle_deg"]==a],key=lambda r:(not r["overlap_and_flux_separate"],r["grid_um"],-r["stop_time_um"],
                               abs(r["pml_um"]-2),abs(r["port_distance_um"]-(10 if a==90 else 12))))
        if m:
            best=m[0]
            local=[r for r in m if r["pair"]==best["pair"] and r["port_distance_um"]==best["port_distance_um"]]
            through=next(r for r in local if r["port"]=="through")
            x["fullwave_reference"]=best["pair"]
            x["fullwave_excess_il_fund_candidate_db"]=through["excess_through_db"]
            x["fullwave_il_fund_candidate_db"]=-db(through["fund_overlap_power"])
            drift=through["tail_power_difference"]/through["fund_overlap_power"]
            control_drift=through["tail_control_difference"]/through["fund_overlap_control_power"]
            x["fullwave_paired_excess_il_tail_delta_db"]=through["excess_through_tail_delta_db"]
            x["fullwave_through_tail_power_change_fraction"]=drift
            x["fullwave_through_control_tail_change_fraction"]=control_drift
            if max(drift,control_drift)>10**(.005/10)-1:
                cov.append("fullwave_tail_variation_above_il_target")
            guided=through["guided_six_projection_candidate"]
            ref=through["guided_six_control_candidate"]
            if guided and ref:
                x["fullwave_il_guided_candidate_db"]=-db(guided)
                x["fullwave_excess_il_guided_candidate_db"]=-db(guided/ref)
            related=[r for r in m if r["overlap_and_flux_separate"]==best["overlap_and_flux_separate"]
                     and r["pad_um"]==best["pad_um"] and r["vertical_pad_um"]==best["vertical_pad_um"]]
            ils=[r["excess_through_db"] for r in related if r["port"]=="through" and r["excess_through_db"] is not None]
            x["fullwave_sampled_il_spread_db"]=max(ils)-min(ils) if len(ils)>1 else None
            xs=[db(r["fund_overlap_power"]) for r in related if r["port"]=="cross_plus"
                and r["fund_overlap_power"]>10*max(r["tail_power_difference"],
                   r["fund_overlap_control_power"]+r["tail_control_difference"])]
            x["fullwave_sampled_fund_xt_spread_db"]=max(xs)-min(xs) if len(xs)>1 else None
            for side,key,sign in (("cross_plus","forward","plus"),("cross_minus","backward","minus")):
                side=next(r for r in local if r["port"]==side)
                floor=max(side["tail_power_difference"],side["fund_overlap_control_power"]+side["tail_control_difference"])
                x[f"fullwave_observed_xt_floor_{sign}_power"]=floor
                if side["fund_overlap_power"]>10*floor:
                    x[f"fullwave_xt_{key}_fund_candidate_db"]=db(side["fund_overlap_power"])
                gs,gref=side["guided_six_projection_candidate"],side["guided_six_control_candidate"]
                if gs and gref is not None and gs>10*max(gref,floor):
                    x[f"fullwave_xt_{key}_guided_candidate_db"]=db(gs)
            cov.append("fullwave_candidate")
            if x["fullwave_xt_forward_fund_candidate_db"] is None or x["fullwave_xt_backward_fund_candidate_db"] is None:
                cov.append("at_least_one_side_floor_limited")
        elif any(float(r["angle_deg"])==a for r in previous_fdtd):
            cov.append("phase1_fullwave_screen")
            x["fullwave_reference"]="phase1:06_crossing/fullwave_pilot.csv"
        x["status"]=";".join(dict.fromkeys(cov)) or "missing"
        rows.append(x)
    csv_table(ROOT/"crossing_final.csv",rows)


if __name__=="__main__":
    reduce()
