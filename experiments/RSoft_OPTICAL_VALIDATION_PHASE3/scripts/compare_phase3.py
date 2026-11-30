"""Compare monitor- and solver-dependent estimates before assigning any optical coefficient."""
from collections import defaultdict
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from convergence_runs import ROOT
from reduce_crossings import table
from reduce_phase3 import BASELINE, half_native, bpm_native
from summarize import csv_table,monitors


def number(value):
    return float(value) if value not in (None,"") else None


def compare():
    fw = half_native()
    b = bpm_native("03_beamprop_convergence")
    real = bpm_native("06_real_geometry_crossing")
    straight = bpm_native("04_cross_solver_validation")
    source = table(BASELINE/"phase2_fullwave.csv")
    initial_bpm = table(BASELINE/"phase2_crossing_summary.csv")
    rows = []
    for r in fw:
        if r["port"] != "through":
            continue
        matches = [s for s in source if s["port"] == "through" and all(
            abs(float(s[k])-r[k]) < 1e-8 for k in ("angle_deg","grid_um","pad_um",
                "vertical_pad_um","pml_um","stop_time_um","port_distance_um")) and
            s["overlap_and_flux_separate"].casefold() == "true"]
        if not matches:
            continue
        old = matches[-1]
        for port in ("through","cross_plus","cross_minus","reflection","incident"):
            new = next(x for x in fw if x["pair"] == r["pair"] and
                       x["port_distance_um"] == r["port_distance_um"] and x["port"] == port)
            saved = next(x for x in source if x["pair"] == old["pair"] and
                         x["port_distance_um"] == old["port_distance_um"] and x["port"] == port)
            delta = (new["fund_excess_il_db"] - float(saved["excess_through_db"])
                     if port == "through" else None)
            plus = new["fund_power"]
            ref = float(saved["fund_overlap_power"])
            rows.append(dict(angle_deg=r["angle_deg"],mesh_um=r["grid_um"],
                             port_distance_um=r["port_distance_um"],port=port,
                             phase3_half_domain=r["half"],phase2_normalized_power=ref,
                             phase3_normalized_power=plus,paired_il_difference_db=delta,
                             normalized_power_ratio_db=10*math.log10(plus/ref) if min(plus,ref)>0 else None,
                             phase3_source=new["pair"],phase2_source="phase2:"+saved["pair"]))
    csv_table(ROOT/"04_cross_solver_validation"/"same_mesh_symmetry_validation.csv", rows)

    shape_checks = []
    for r in real:
        group = next((x for x in straight if x["event_id"]==r["event_id"] and x["grid_um"]==r["grid_um"]
                      and x["scope"]==r["scope"]),None)
        if group:
            a, bxt = r["xt_plus_candidate_db"], group["xt_plus_candidate_db"]
            shape_checks.append(dict(event_id=r["event_id"],angle_deg=r["angle_deg"],grid_um=r["grid_um"],
                                     scope=r["scope"],curved_il_db=r["excess_il_db"],straight_il_db=group["excess_il_db"],
                                     difference_il_db=r["excess_il_db"]-group["excess_il_db"],
                                     curved_xt_db=a,straight_xt_db=bxt,
                                     difference_xt_db=a-bxt if None not in (a,bxt) else None,
                                     curved_source=r["pair"],straight_source=group["pair"]))
    csv_table(ROOT/"06_real_geometry_crossing"/"paired_curvature_sensitivity.csv",shape_checks)

    overlay = []
    for r in fw:
        if r["port"] != "through":
            continue
        half = "phase3_half" if r["half"] else "phase3_full"
        other = next((x for x in initial_bpm if float(x["angle_deg"])==r["angle_deg"]),None)
        if not other:
            continue
        for scope in ("fund","guided"):
            il = r.get(scope+"_excess_il_db")
            other_il = number(other.get(f"beamprop_excess_il_{scope}_candidate_db"))
            if il is not None and other_il is not None:
                overlay.append(dict(angle_deg=r["angle_deg"],scope=scope,fdtd_grid_um=r["grid_um"],
                                    fdtd_port_um=r["port_distance_um"],fullwave_domain=half,fullwave_il_db=il,
                                    beamprop_phase2_il_db=other_il,difference_db=il-other_il,
                                    fullwave_source=r["pair"],beamprop_source=other["beamprop_reference"]))
    csv_table(ROOT/"04_cross_solver_validation"/"paired_solver_il.csv",overlay)

    balances=[]
    for r in fw:
        if r["port"] != "through":
            continue
        ports={x["port"]:x for x in fw if x["pair"]==r["pair"] and x["port_distance_um"]==r["port_distance_um"]}
        incident, control=ports["incident"]["flux_raw"], ports["incident"]["flux_control_raw"]
        if min(incident,control)<=0:
            continue
        # These detector surfaces overlap and are open. Their residual is a diagnostic.
        out = ("through","cross_plus","cross_minus","reflection")
        flux=sum(ports[k]["flux_raw"] for k in out)/incident
        fxref=sum(ports[k]["flux_control_raw"] for k in out)/control
        guided = (sum(ports[k]["guided_power"] for k in out[:3])
                  if all("guided_power" in ports[k] for k in out[:3]) else None)
        balances.append(dict(angle_deg=r["angle_deg"],grid_um=r["grid_um"],half=r["half"],
                             port_distance_um=r["port_distance_um"],incident_flux=incident,
                             incident_control_flux=control,thru_flux=ports["through"]["flux_raw"]/incident,
                             reflected_flux_detector=ports["reflection"]["flux_raw"]/incident,
                             reflected_fund_overlap=ports["reflection"]["fund_power"],
                             reflected_fund_control=ports["reflection"]["fund_control"],
                             cross_plus_detector_flux=ports["cross_plus"]["flux_raw"]/incident,
                             cross_minus_detector_flux=ports["cross_minus"]["flux_raw"]/incident,
                             open_surface_residual=1-flux,control_open_surface_residual=1-fxref,
                             raw_guided_output_overlap_sum_candidate=guided,source=r["pair"]))
    csv_table(ROOT/"01_fullwave_solver_audit"/"open_surface_diagnostics.csv",balances)
    return fw,b,shape_checks


def finish(fig,name):
    path = ROOT/"figures"/name
    fig.savefig(path.with_suffix(".pdf"))
    fig.savefig(path.with_suffix(".png"),dpi=220)
    plt.close(fig)




def single_factor(fw):
    defaults = {"orthogonal":False}
    response = ("fund_excess_il_db","guided_excess_il_db","fund_xt_candidate_db","guided_xt_candidate_db")
    factors = ("grid_um","pad_um","xpad_um","vertical_pad_um","pml_um","stop_time_um",
               "port_distance_um","shift","dt","half","orthogonal")
    differences=[]
    asymmetry=[]
    for i, row in enumerate(fw):
        if row["port"] in ("incident","reflection"):
            continue
        for other in fw[i+1:]:
            if (other["angle_deg"],other["port"]) != (row["angle_deg"],row["port"]):
                continue
            key=lambda r,k:r.get(k,r["pad_um"] if k=="xpad_um" else defaults.get(k))
            varied=[k for k in factors if key(row,k)!=key(other,k)]
            if len(varied)!=1:
                continue
            factor=varied[0]
            line=dict(angle_deg=row["angle_deg"],port=row["port"],variable=factor,
                      config_a=key(row,factor),config_b=key(other,factor),
                      case_a=row["pair"],case_b=other["pair"])
            line.update({f"delta_{k}":other[k]-row[k] for k in response
                         if row.get(k) is not None and other.get(k) is not None})
            differences.append(line)
        if row["angle_deg"]==90 and row["port"]=="cross_plus":
            other=next(x for x in fw if x["pair"]==row["pair"] and x["port"]=="cross_minus"
                       and x["port_distance_um"]==row["port_distance_um"])
            plus,minus=row["fund_power"],other["fund_power"]
            asymmetry.append(dict(grid_um=row["grid_um"],distance_um=row["port_distance_um"],half=row["half"],
                                  shift=row["shift"],power_plus=plus,power_minus=minus,
                                  asymmetry_db=10*math.log10(plus/minus) if min(plus,minus)>0 else None,
                                  source=row["pair"]))
    csv_table(ROOT/"02_fullwave_convergence"/"single_factor_differences.csv",differences)
    csv_table(ROOT/"02_fullwave_convergence"/"right_angle_symmetry.csv",asymmetry)



def legacy_controls():
    data=table(BASELINE/"phase2_fullwave.csv")
    fields=("grid_um","pad_um","vertical_pad_um","pml_um","stop_time_um","port_distance_um")
    sample=[r for r in data if r["angle_deg"]=="90.0" and r["grid_um"]=="0.24" and
            r["overlap_and_flux_separate"]=="True"]
    controls=[]
    for i,a in enumerate(sample):
        for b in sample[i+1:]:
            if a["port"]!=b["port"]:
                continue
            varied=[k for k in fields if a[k]!=b[k]]
            if len(varied)!=1:
                continue
            factor=varied[0]
            a_signal,b_signal=map(float,(a["fund_overlap_power"],b["fund_overlap_power"]))
            row=dict(angle_deg=90,grid_um=.24,port=a["port"],factor=factor,baseline_value=a[factor],
                     comparison_value=b[factor],baseline="phase2:"+a["pair"],comparison="phase2:"+b["pair"],
                     observed_overlap_change_db=10*math.log10(b_signal/a_signal) if min(a_signal,b_signal)>0 else None)
            if a["excess_through_db"] and b["excess_through_db"]:
                row["paired_excess_il_change_db"]=float(b["excess_through_db"])-float(a["excess_through_db"])
            controls.append(row)
    csv_table(ROOT/"02_fullwave_convergence"/"phase2_one_factor_reanalysis.csv",controls)


def matched_axial_positions(full):
    data = []
    for run in bpm_native("05_crossing_database"):
        if run["scope"] != "fund" or run["pade_order"] != 2 or run["angle_deg"] not in (15.,20.,30.,45.):
            continue
        _, a = monitors(ROOT/run["pair"])
        _, b = monitors(ROOT/run["control"])
        center = 26 / math.tan(math.radians(run["angle_deg"]))
        for f in full:
            if f["port"] != "through" or f["angle_deg"] != run["angle_deg"]:
                continue
            z = center + f["port_distance_um"]
            if z > min(a[-1,0], b[-1,0]):
                continue
            through_a=np.interp(z,a[:,0],a[:,1])/a[0,1]
            through_b=np.interp(z,b[:,0],b[:,1])/b[0,1]
            bp_il=-10*math.log10(through_a/through_b)
            fw_il=f["fund_excess_il_db"]
            data.append(dict(angle_deg=run["angle_deg"],distance_from_crossing_um=f["port_distance_um"],
                             fullwave_mesh_um=f["grid_um"],beamprop_mesh_um=run["grid_um"],
                             fullwave_il_db=fw_il,beamprop_same_port_il_db=bp_il,beamprop_end_port_il_db=run["excess_il_db"],
                             same_port_delta_db=fw_il-bp_il,fullwave_source=f["pair"],beamprop_source=run["pair"]))
    csv_table(ROOT/"04_cross_solver_validation"/"same_axial_port_il.csv",data)


def panels(fw,b,shape):
    ref = table(BASELINE/"phase2_fullwave.csv")
    fig, axs=plt.subplots(1,2,figsize=(10.4,4.1),layout="constrained")
    for axis, angle in zip(axs,(45.,90.)):
        for half, label, c in ((False,"Phase 3 full domain","C0"),(True,"Phase 3 half domain","C1")):
            if angle==45:
                rows=[r for r in fw if r["angle_deg"]==angle and r["half"] is half and r["port"]=="through"]
                y=[r["fund_excess_il_db"] for r in rows]
            else:
                rows=[r for r in fw if r["angle_deg"]==angle and r["half"] is half and r["port"].startswith("cross_")]
                y=[10*np.log10(r["fund_power"]) for r in rows]
            axis.scatter([r["grid_um"] for r in rows], y, label=label,color=c,s=25)
        selected=[r for r in ref if float(r["angle_deg"])==angle and (r["port"]=="through" if angle==45
                  else r["port"].startswith("cross_")) and r["overlap_and_flux_separate"]=="True"]
        axis.scatter([float(r["grid_um"]) for r in selected],
                     [float(r["excess_through_db"]) if angle==45 else 10*np.log10(float(r["fund_overlap_power"]))
                      for r in selected],label="Phase 2 full domain",color="C2",marker="s",s=24)
        if angle==45:
            axis.scatter([r["grid_um"] for r in b if r["angle_deg"]==45 and r["scope"]=="fund"],
                         [r["excess_il_db"] for r in b if r["angle_deg"]==45 and r["scope"]=="fund"],
                         label="BeamPROP: legacy geometry",marker="x",color="C3",s=27)
            corrected=[r for r in bpm_native("05_crossing_database") if r["angle_deg"]==45 and r["scope"]=="fund"]
            axis.scatter([r["grid_um"] for r in corrected],[r["excess_il_db"] for r in corrected],
                         label="BeamPROP: 7 µm normal width",marker="D",facecolors="none",edgecolors="C4",s=42)

        axis.set(xlabel="Grid spacing (µm)",
                 ylabel="Fundamental excess IL (dB)" if angle==45 else "Observed side-port overlap (dB)",
                 title=f"{angle:g}° crossing")
        axis.invert_xaxis()
        axis.grid(alpha=.25)
        axis.legend(fontsize=7.5)
    finish(fig,"p0_crossing_convergence")

    if shape:
        fig, axs=plt.subplots(1,2,figsize=(10.4,4.1),layout="constrained")
        for scope,c in (("fund","C0"),("guided","C1")):
            subset=[r for r in shape if r["scope"]==scope]
            for ax, metric in zip(axs,("il","xt")):
                data=[r for r in subset if r[f"difference_{metric}_db"] is not None]
                ax.scatter([r["angle_deg"] for r in data],[r[f"difference_{metric}_db"] for r in data],label=scope,c=c)
        for ax,caption in zip(axs,("Excess IL difference (dB)","Forward XT difference (dB)")):
            ax.axhline(0,color="grey",lw=.75)
            ax.set(xlabel="Analytic crossing angle (deg)",ylabel=caption)
            ax.grid(alpha=.25)
            ax.legend()
        finish(fig,"actual_curvature_vs_straight")


if __name__=="__main__":
    result=compare()
    matched_axial_positions(result[0])
    single_factor(result[0])
    legacy_controls()
    panels(*result)





