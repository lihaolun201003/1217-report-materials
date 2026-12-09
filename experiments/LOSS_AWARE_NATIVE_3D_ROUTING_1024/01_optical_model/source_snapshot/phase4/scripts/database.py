"""Reduce inherited and new four-port evidence into traceable angular inputs."""
from collections import defaultdict
from bisect import bisect_left
import json
import math
import re

from runtime import ROOT, P3
from reduce_crossings import db, native_tmn, table
from summarize import csv_table, monitors, native_files

ANGLES = (5.,5.153763,7.5,10.,12.5,15.,20.,25.,30.,35.,40.,45.,50.,55.,60.,65.,70.,75.,80.,85.,90.)
SCOPES = ("fund", "guided")


def num(r,key):
    value = r.get(key)
    return None if value in (None,"") else float(value)


def new_bpm(cases):
    rows = []
    for tag, pair in cases.items():
        m = re.fullmatch(r"a([\d.]+)_g([\d.]+)_z([\d.]+)_p([\d.]+)_pa2_pair", tag)
        control = cases.get(tag.removesuffix("_pair")+"_control")
        if not m or not control:
            continue
        angle, grid, step, pad = map(float,m.groups())
        _, a = monitors(pair)
        _, c = monitors(control)
        for scope, ports in (("fund",[5]),("guided",[5,6,7])):
            p = float(a[-1,ports].sum()/a[0,1])
            bg = float(c[-1,ports].sum()/c[0,1])
            rows.append(dict(angle_deg=angle, grid_um=grid, step_um=step, pad_um=pad,pade_order=2, scope=scope,
                             xt_plus_power=p,xt_plus_control=bg,xt_plus_candidate_db=db(p) if p>10*bg else None,
                             pair="phase4:"+pair.relative_to(ROOT).as_posix()))
    return rows


def curve_audit(cases):
    rows = []
    for grid in (.25,.175):
        variants = {}
        for structure in ("arc","linear"):
            prefix=f"e581_g{grid:g}_{structure}_"
            if prefix+"pair" not in cases or prefix+"control" not in cases:
                break
            pair,control=cases[prefix+"pair"],cases[prefix+"control"]
            _,a=monitors(pair)
            _,b=monitors(control)
            metrics={}
            for scope,through,side in (("fund",[1],[5]),("guided",[1,3,4],[5,6,7])):
                p=float(a[-1,side].sum()/a[0,1])
                bg=float(b[-1,side].sum()/b[0,1])
                il=-db((a[-1,through].sum()/a[0,1])/(b[-1,through].sum()/b[0,1]))
                metrics[scope]=(il,db(p) if p>10*bg else None,p,bg)
            variants[structure]=(metrics,pair.relative_to(ROOT).as_posix())
        if len(variants)!=2:
            continue
        for scope in SCOPES:
            a,linear=variants["arc"][0][scope],variants["linear"][0][scope]
            rows.append(dict(event_id=581,angle_deg=5.153763,grid_um=grid,scope=scope,
                             curved_il_db=a[0],straight_il_db=linear[0],difference_il_db=a[0]-linear[0],
                             curved_xt_db=a[1],straight_xt_db=linear[1],
                             curved_xt_power=a[2],curved_background=a[3],
                             straight_xt_power=linear[2],straight_background=linear[3],
                             difference_xt_db=a[1]-linear[1] if a[1] is not None and linear[1] is not None else None,
                             curved_source="phase4:"+variants["arc"][1],
                             straight_source="phase4:"+variants["linear"][1]))
    csv_table(ROOT/"04_geometry_mapping/minimum_angle_curvature_control.csv",rows)


def evidence():
    cases = dict(native_files("02_crossing_crosstalk"))
    rows = []
    raw = table(P3/"05_crossing_database/native_modal_metrics.csv")
    for r in raw:
        r["pair"] = "phase3:"+r["pair"]
    raw += new_bpm(cases)
    for r in raw:
        if int(r["pade_order"]) < 2:
            continue
        p,bg = num(r,"xt_plus_power"), num(r,"xt_plus_control")
        observed = num(r,"xt_plus_candidate_db")
        rows.append(dict(angle_deg=float(r["angle_deg"]),scope=r["scope"],port="P3",
                         solver="BeamPROP",grid_um=float(r["grid_um"]),step_um=float(r["step_um"]),
                         pad_um=float(r["pad_um"]),power=p,background=bg,threshold_db=db(10*bg) if bg else None,
                         value_db=observed,state="B" if observed is not None else "D",source=r["pair"]))
    inherited = table(P3/"02_fullwave_convergence/native_port_metrics.csv")
    for r in inherited:
        if r["port"] not in ("cross_plus","cross_minus"):
            continue
        for scope in SCOPES:
            p = num(r,f"{scope}_power")
            if p is None:
                continue
            incident = min(float(r["incident_power"]), float(r["control_incident_power"]))
            allowed = scope=="fund" and incident>=.01
            candidate = num(r,f"{scope}_xt_candidate_db")
            rows.append(dict(angle_deg=float(r["angle_deg"]),scope=scope,
                             port="P3" if r["port"]=="cross_plus" else "P4",solver="FullWAVE",
                             grid_um=float(r["grid_um"]),power=p,background=num(r,f"{scope}_observed_floor"),
                             threshold_db=num(r,f"{scope}_conditional_threshold_db") if allowed else None,
                             value_db=candidate if allowed else None,state=("B" if candidate is not None else "D")
                             if allowed else "E",source="phase3:"+r["pair"], incident=incident,
                             port_um=float(r["port_distance_um"]),stop=float(r["stop_time_um"]),
                             shift=float(r["shift"]),pml=float(r["pml_um"]), half=r["half"]=="True",
                             diagnostic="" if allowed else "incompatible_absolute_scale_or_low_incident"))
    for tag,pair in cases.items():
        m = re.fullmatch(r"fw_a([\d.]+)_g0.24_d(\d+)_pair",tag)
        if not m or tag.removesuffix("_pair")+"_control" not in cases:
            continue
        angle,distance = float(m[1]),int(m[2])
        control = cases[tag.removesuffix("_pair")+"_control"]
        a,b = native_tmn(pair),native_tmn(control)
        norm, early = a[9,1024][0],a[9,1024][2]
        blank, blank_early = b[9,1024][0],b[9,1024][2]
        for port, j in (("P3",3),("P4",5)):
            allowed = min(norm,early,blank,blank_early)>=.01
            p = a[j,1024][0]/norm if norm>0 else None
            bg = max(b[j,1024][0]/blank,abs(p-a[j,1024][2]/early),
                     abs(b[j,1024][0]/blank-b[j,1024][2]/blank_early)) if allowed else None
            resolved = allowed and bg and p>=10*bg
            rows.append(dict(angle_deg=float(angle),scope="fund",port=port,solver="FullWAVE",
                             grid_um=.24,power=p,background=bg,threshold_db=db(10*bg) if bg else None,
                             value_db=db(p) if resolved else None,state="B" if resolved else "D" if allowed else "E",
                             source="phase4:"+pair.relative_to(ROOT).as_posix(),
                             control=control.relative_to(ROOT).as_posix(),incident=min(norm,blank),
                             port_um=distance,stop=145.,shift=0.,pml=2.,half=True,
                             diagnostic="" if allowed else "low_incident"))
    return rows


def choose(rows):
    grouped = defaultdict(list)
    for r in rows:
        grouped[r["angle_deg"],r["scope"],r["port"]].append(r)
    selected = {}
    for (a,s,port), original in grouped.items():
        bpm = [r for r in original if r["solver"]=="BeamPROP" and a<=40]
        fw = [r for r in original if r["solver"]=="FullWAVE" and r["state"]!="E"]
        if fw and a>=35:
            group = fw
            chosen = min(group,key=lambda r:(r["grid_um"],not r.get("half"),r.get("shift",0),
                                             abs(r.get("port_um",10)-(10 if a==90 else 12)),
                                             abs(r.get("pml",2)-2),-r.get("stop",0)))
            # Keep the finest unresolved track as D. At 35/40 use a finite
            # forward-BPM scenario when available, alongside the FDTD trial.
            if chosen["state"]=="D" and bpm and a<=40 and any(r["state"]=="B" for r in bpm):
                group = bpm
                chosen = min((r for r in bpm if r["state"]=="B"),key=lambda r:r["grid_um"])
        elif bpm:
            group = bpm
            chosen = min(group,key=lambda r:(r["grid_um"],r["pad_um"]!=24,r["step_um"]!=.35))
        else:
            continue
        values = [r["value_db"] for r in group if r["value_db"] is not None]
        spread = max(values)-min(values) if len(values)>1 else None
        grids = {r["grid_um"] for r in group}
        if (chosen["solver"]=="BeamPROP" and a<=30 and len(grids)>=3 and len(values)==len(group)
                and spread is not None and spread<=1 and len({r["step_um"] for r in group})>1
                and len({r["pad_um"] for r in group})>1):
            chosen = dict(chosen,state="A")
        selected[a,s,port] = dict(chosen,spread_db=spread,method="native_configuration")
    return selected


def estimate(selected, angle, scope, port):
    exact = next((v for (a,s,p),v in selected.items() if s==scope and p==port and abs(a-angle)<1e-5),None)
    if exact:
        return exact
    knots = sorted((a,r) for (a,s,p),r in selected.items() if s==scope and p==port)
    at = bisect_left([a for a,_ in knots],angle)
    if 0<at<len(knots):
        lo,left = knots[at-1]
        hi,right = knots[at]
        if (hi-lo<=12.5 and left["solver"]==right["solver"] and left["value_db"] is not None
                and right["value_db"] is not None):
            weight = (angle-lo)/(hi-lo)
            power = (1-weight)*10**(left["value_db"]/10)+weight*10**(right["value_db"]/10)
            spread = max(abs(left["value_db"]-db(power)),abs(right["value_db"]-db(power)),
                         left["spread_db"] or 0,right["spread_db"] or 0)
            check = left["state"]==right["state"]=="A" and hi-lo<=5
            return dict(value_db=db(power),power=power,state="B",spread_db=spread,solver=left["solver"],
                        source=left["source"]+" | "+right["source"],
                        method="controlled_endpoint_interpolation" if check else "engineering_angle_proxy")
    return dict(state="E",method="missing")


def main():
    curve_audit(dict(native_files("02_crossing_crosstalk")))
    rows = evidence()
    selected = choose(rows)
    loss = {float(r["angle_deg"]):r for r in table(P3/"crossing_engineering_database.csv")}
    loss_sources={float(r["angle_deg"]):r["source"] for r in table(P3/"05_crossing_database/engineering_angle_table.csv")
                  if r["scope"]=="fund" and r["metric"]=="excess_il_db"}
    final = []
    for a in ANGLES:
        src = loss[a]
        out = dict(angle_deg=a,fund_il_db=src["fund_excess_il_db"],
                   fund_il_solver=src["fund_excess_il_solver"],fund_il_state=src["fund_excess_il_confidence"],
                   fund_il_source=loss_sources[a],
                   fund_il_uncertainty_db=src["fund_excess_il_sensitivity_db"],
                   guided_il_db=src["guided_relative_scenario_il_db"],
                   guided_il_state=src["guided_relative_scenario_status"],
                   guided_il_uncertainty_db=src["guided_relative_scenario_sensitivity_db"],
                   guided_il_solver=src["guided_relative_scenario_solver"],
                   guided_il_source=src["guided_relative_scenario_source"])
        for s in SCOPES:
            for port in ("P3","P4"):
                r = estimate(selected,a,s,port)
                for output, key in (("xt_db","value_db"),("measured_power","power"),("background_power","background"),
                                    ("resolution_db","threshold_db"),("config_spread_db","spread_db"),
                                    ("solver","solver"),("state","state"),("source","source"),("method","method")):
                    out[f"{s}_{port}_{output}"] = r.get(key)
        final.append(out)
    csv_table(ROOT/"02_crossing_crosstalk/native_and_inherited_evidence.csv",rows)
    csv_table(ROOT/"crossing_database_final.csv",final)
    (ROOT/"03_final_crossing_database/selection.json").write_text(json.dumps(
        [{**record,"key":[a,s,p]} for (a,s,p),record in sorted(selected.items())],indent=2),encoding="utf-8")


if __name__ == "__main__":
    main()
