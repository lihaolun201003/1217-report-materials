"""Create documented partial board loss budgets and the requested comparison figures."""
from collections import defaultdict,Counter
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from convergence_runs import ROOT,BASE
from reduce_crossings import table
from run_rsoft import ALPHA_DB_CM,write_json
from summarize import csv_table,native_files


def board():
    saved=ROOT/"00_baseline_audit"/"reference_geometry"
    g=saved if (saved/"routes_geometry.csv").is_file() else BASE/"08_board_prediction"
    ref=saved/"phase1_bend_arc_loss_envelope.csv"
    if not ref.is_file():
        ref=BASE/"03_bending_loss"/"bend_arc_loss_envelope.csv"
    r15_noise=max(float(r["max_abs_computed_db_per_cm"]) for r in table(ref)
                  if float(r["radius_mm"])==15)
    routes=table(g/"routes_geometry.csv")
    bends=defaultdict(list)
    crossings=Counter()
    for t in table(g/"transition_geometry.csv"):
        bends[int(t["route_id"])].append((abs(round(float(t["signed_height_um"])))))
    for c in table(g/"crossings_geometry.csv"):
        crossings.update([int(c["route_a"]),int(c["route_b"])])
    estimates={int(r["height_um"]):r for r in table(ROOT/"s_bend_final.csv")}
    rows=[]
    for r in routes:
        route_id=int(r["route_id"])
        length=float(r["total_length_mm"])
        prop=length*ALPHA_DB_CM/10
        counts=bends[route_id]
        row=dict(route_id=route_id,length_mm=length,nominal_prop_db=prop,
                 planar_arc_length_mm=float(r["planar_arc_length_mm"]),
                 planar_r15_resolution_budget_db=r15_noise*float(r["planar_arc_length_mm"])/10,

                 sbend_count=len(counts),crossing_count=crossings[route_id],
                 sbend_candidate_complete=all(h in estimates for h in counts),
                 sbend_controls_within_target_count=sum(estimates[h]["status"]=="tested_controls_within_target"
                                                         for h in counts if h in estimates))
        for scope in ("fund","guided"):
            val,lo,hi=0.,0.,0.
            if row["sbend_candidate_complete"]:
                for h in counts:
                    center=float(estimates[h][f"l{scope}_db"])
                    uncertainty=float(estimates[h][f"observed_{scope}_uncertainty_db"])
                    val+=center
                    lo+=center-uncertainty
                    hi+=center+uncertainty
                row.update({f"sbend_{scope}_budget_db":val, f"prop_plus_{scope}_budget_db":prop+val,
                            f"prop_plus_{scope}_sampled_sensitivity_lo_db":prop+lo,
                            f"prop_plus_{scope}_sampled_sensitivity_hi_db":prop+hi})
            else:
                row.update({f"sbend_{scope}_budget_db":None,f"prop_plus_{scope}_budget_db":None,
                            f"prop_plus_{scope}_sampled_sensitivity_lo_db":None,
                            f"prop_plus_{scope}_sampled_sensitivity_hi_db":None})
        rows.append(row)
    csv_table(ROOT/"04_board_prediction"/"board_engineering_budget.csv",rows)
    summary={}
    for field in ("nominal_prop_db","sbend_fund_budget_db","sbend_guided_budget_db",
                  "planar_r15_resolution_budget_db","prop_plus_fund_budget_db","prop_plus_guided_budget_db"):
        values=np.asarray([r[field] for r in rows if r[field] is not None])
        if len(values):
            summary[field]={name:float(f(values)) for name,f in
                (("min",min),("max",max),("mean",np.mean),("median",np.median),("p95",lambda x:np.percentile(x,95)))}
    write_json(ROOT/"04_board_prediction"/"board_budget_summary.json",{
        "geometry":"Phase 1 frozen G4", "routes":len(rows),"crossing_events":sum(crossings.values())//2,
        "routes_with_crossing":len(crossings),"transition_events":sum(map(len,bends.values())),
        "scope":"Nominal propagation and independently fundamental-launched S-bend bookkeeping.",
        "excluded":"Crossings and modal recoupling remain unquantified. The prior planar R15 resolution envelope is a separate term.",
        "uncertainty":"Envelope of sampled S-bend numerical settings, not a physical bound or confidence interval.",
        "statistics":summary,"network_ready":False})


def series(ax,rows,x,y,style,label,err=None):
    use=sorted([r for r in rows if r.get(y) not in ("",None)],key=lambda r: float(r[x]))
    if not use:
        return
    xx=[float(r[x]) for r in use]
    yy=[float(r[y]) for r in use]
    e=[float(r[err]) if r.get(err) not in ("",None) else 0 for r in use] if err else None
    ax.errorbar(xx,yy,yerr=e,fmt=style,label=label,capsize=2,markersize=4)


def save(fig,name):
    fig.savefig(ROOT/"figures"/(name+".pdf"))
    fig.savefig(ROOT/"figures"/(name+".png"),dpi=230)
    plt.close(fig)


def plots():
    s=table(ROOT/"s_bend_final.csv")
    c=table(ROOT/"crossing_final.csv")
    a=table(ROOT/"01_s_bend_convergence"/"all_cases.csv")
    fig,axes=plt.subplots(2,2,figsize=(11,8),layout="constrained")
    for panel,kind,title in ((axes[0,0],"fund","Fundamental"),(axes[0,1],"guided","Guided sum")):
        board_rises=[r for r in s if int(r["height_um"])<=450]
        series(panel,board_rises,"height_um",f"l{kind}_db",".-","Board rise range",f"observed_{kind}_uncertainty_db")
        qualified=[r for r in board_rises if r["status"]=="tested_controls_within_target"]
        series(panel,qualified,"height_um",f"l{kind}_db","o","Within tested target")
        series(panel,[r for r in s if int(r["height_um"])==700],"height_um",f"l{kind}_db","x",
               "700 µm check",f"observed_{kind}_uncertainty_db")
        panel.set(title=title,xlabel="Rise (µm)",ylabel="Matched excess loss (dB)")
    for kind in ("fund","guided"):
        for subset,marker in (([r for r in s if int(r["height_um"])<=450],"o-"),
                              ([r for r in s if int(r["height_um"])==700],"x")):
            series(axes[1,0],subset,"height_um",f"l{kind}_db",marker,kind if marker=="o-" else "700 µm "+kind)
    axes[1,0].set(title="End-port mode metric comparison",xlabel="Rise (µm)",ylabel="Matched excess loss (dB)")
    selection=[r for r in a if (float(r["dz_um"]),float(r["pad_um"]),float(r["grid_offset"]),r["boundary"])==(1,24,0,"BC_STBC")]
    for h in (50,150,450,700):
        series(axes[1,1],[r for r in selection if int(r["height_um"])==h],"dx_um","lfund_db","o-",f"{h} µm")
    axes[1,1].invert_xaxis()
    axes[1,1].set(title="Matched one-factor mesh sequence",xlabel="Transverse mesh (µm)",ylabel="Fundamental excess loss (dB)")
    for ax in axes.ravel():
        ax.grid(alpha=.23)
        if ax.has_data(): ax.legend(fontsize=8)
    save(fig,"s_bend_convergence")

    fig,axes=plt.subplots(3,2,figsize=(11,10),layout="constrained")
    bp=table(ROOT/"02_crossing_loss"/"bpm_convergence.csv")
    for i,kind in enumerate(("fund","guided")):
        series(axes[0,i],c,"angle_deg",f"beamprop_excess_il_{kind}_candidate_db","o","BeamPROP candidates")
        series(axes[1,i],c,"angle_deg",f"beamprop_xt_forward_{kind}_candidate_db","o","BeamPROP candidates")
        axes[0,i].set(title=f"{kind.capitalize()} excess IL",ylabel="Excess IL (dB)")
        axes[1,i].set(title=f"{kind.capitalize()} forward XT",ylabel="XT (dB)")
    series(axes[0,0],c,"angle_deg","fullwave_excess_il_fund_candidate_db","x","FullWAVE candidates")
    series(axes[1,0],c,"angle_deg","fullwave_xt_forward_fund_candidate_db","x","FullWAVE candidates")
    series(axes[0,1],c,"angle_deg","fullwave_excess_il_guided_candidate_db","x","FullWAVE candidates")
    series(axes[1,1],c,"angle_deg","fullwave_xt_forward_guided_candidate_db","x","FullWAVE candidates")
    series(axes[2,0],c,"angle_deg","beamprop_excess_il_fund_candidate_db","o","BeamPROP")
    series(axes[2,0],c,"angle_deg","fullwave_excess_il_fund_candidate_db","x","FullWAVE")
    axes[2,0].set(title="Solver overlap comparison",ylabel="Fundamental excess IL (dB)")
    for angle in (5.,10.,20.,30.,45.):
        rows=[r for r in bp if float(r["angle_deg"])==angle and r["scope"]=="fund" and r["method"]=="wide"
              and float(r["step_um"])==.35 and float(r["pad_um"])==24]
        series(axes[2,1],rows,"grid_um","excess_il_db","o-",f"{angle:g}°")
    axes[2,1].invert_xaxis()
    axes[2,1].set(title="Wide-angle BeamPROP mesh comparison",xlabel="Transverse mesh (µm)",ylabel="Fundamental excess IL (dB)")
    for ax in axes.ravel():
        if ax is not axes[2,1]: ax.set_xlabel("Crossing angle (degrees)")
        ax.grid(alpha=.23)
        if ax.has_data(): ax.legend(fontsize=7)
    fig.suptitle("Convergence candidates · missing points are unresolved or unavailable")
    save(fig,"crossing_convergence")

    raw=ROOT/"03_crossing_crosstalk"/"fullwave_convergence.csv"
    if not raw.is_file():
        return
    ref=[r for r in table(raw) if float(r["angle_deg"])==90]
    if not ref:
        return
    fig,axes=plt.subplots(1,2,figsize=(10,4.3),layout="constrained")
    groups=sorted({(float(r["grid_um"]),r["overlap_and_flux_separate"]) for r in ref})
    for grid,split in groups:
        choice=[r for r in ref if float(r["grid_um"])==grid and r["overlap_and_flux_separate"]==split]
        label=f"{grid:g} µm, "+("split" if split=="True" else "combined")
        for port,marker in (("cross_plus","o"),("cross_minus","x")):
            rows=[r for r in choice if r["port"]==port]
            series(axes[0],rows,"port_distance_um","fund_overlap_power",marker,label+" "+port)
        series(axes[1],[r for r in choice if r["port"]=="through"],"port_distance_um","excess_through_db","o",label)
    axes[0].set(yscale="log",ylabel="Normalized side-port overlap power",
                title="90° FullWAVE side-port candidates")
    axes[1].set(ylabel="Matched fundamental excess IL (dB)",title="Through-port sampling")
    for ax in axes:
        ax.set_xlabel("Distance from crossing (µm)")
        ax.grid(alpha=.23)
        if ax.has_data(): ax.legend(fontsize=7)
    save(fig,"fullwave_port_sensitivity")

    times=sorted((name,p) for name,p in native_files("03_crossing_crosstalk")
                 if name.startswith("a90_g0.24_p18_y10_pml2_") and name.endswith("_pair"))
    if not times:
        return
    fig,ax=plt.subplots(figsize=(8,4),layout="constrained")
    for name,p in times:
        trace=np.loadtxt(p/"out.tmn",skiprows=3,ndmin=2)
        incident=np.mean(trace[trace[:,0]>.8*trace[-1,0],9]**2)
        ax.plot(trace[:,0],trace[:,1]**2/incident,label=name.split("_t")[1].split("_")[0]+" µm stop")
    ax.set(xlabel="Simulation time, c·t (µm)",ylabel="Through overlap / late incident overlap",
           title="90° FullWAVE terminal-time audit at 0.24 µm")
    ax.grid(alpha=.23)
    ax.legend(fontsize=8)
    save(fig,"fullwave_terminal_time")


if __name__=="__main__":
    board()
    plots()
