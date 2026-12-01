"""Direct, single-event optical budgets with explicit partial-data masks."""
from bisect import bisect_left
from collections import Counter, defaultdict
import json
import math

import numpy as np

from runtime import P3, ROOT
from database import SCOPES, estimate, num
from reduce_crossings import db, table
from run_rsoft import write_json
from summarize import csv_table

GEO = ROOT/"04_geometry_mapping"
BOARD = ROOT/"05_board_prediction"


def stats(values):
    vec = np.array([x for x in values if x is not None], dtype=float)
    if not len(vec):
        return {"n":0}
    return dict(n=len(vec),min=float(vec.min()),mean=float(vec.mean()),median=float(np.median(vec)),
                p95=float(np.percentile(vec,95)),p99=float(np.percentile(vec,99)),max=float(vec.max()))


def angular_loss(rows, angle, scope):
    key = f"{scope}_il_db"
    knots = [(float(r["angle_deg"]),r) for r in rows if num(r,key) is not None]
    pos = bisect_left([a for a,r in knots],angle)
    nearest = [(a,r) for a,r in knots[max(0,pos-1):pos+1] if abs(a-angle)<1e-5]
    if nearest:
        _,r = nearest[0]
        return (num(r,key),num(r,f"{scope}_il_uncertainty_db"),r[f"{scope}_il_solver"],r[f"{scope}_il_state"],
                r[f"{scope}_il_source"])
    if 0<pos<len(knots):
        x,a = knots[pos-1]
        y,b = knots[pos]
        if y-x<=15:
            weight=(angle-x)/(y-x)
            va,vb=num(a,key),num(b,key)
            v=(1-weight)*va+weight*vb
            controls=[num(r,f"{scope}_il_uncertainty_db") for r in (a,b)]
            u = max(abs(v-va),abs(v-vb),*controls) if None not in controls else None
            return (v,u,f"{x:g}° {a[f'{scope}_il_solver']} to {y:g}° {b[f'{scope}_il_solver']}",
                    "engineering_angle_proxy",f"{a[f'{scope}_il_source']} | {b[f'{scope}_il_source']}")
    return None,None,None,"missing",None


def radius_database():
    data = defaultdict(float)
    for r in table(P3/"00_baseline_audit/reference_geometry/phase1_bend_arc_loss_envelope.csv"):
        radius=float(r["radius_mm"])
        data[radius]=max(data[radius],float(r["max_abs_computed_db_per_cm"]))
    return data


def route_base(r,radii,elevations):
    plan=0.
    for key,ell in r["planar"].items():
        radius=float(key)
        if radius in radii:
            rate=radii[radius]
        else:
            ordered=sorted(radii)
            i=bisect_left(ordered,radius)
            if i==0 or i==len(ordered):
                return None,None,0
            rate=max(radii[ordered[i-1]],radii[ordered[i]])
        plan+=rate*ell/10
    missing=sum(radius!=15 or str(h) not in elevations for h,radius in r["elevation"])
    return plan, r["length_mm"]*.005, missing


def nearest_interactions(events):
    by_route=defaultdict(list)
    for r in events:
        for side in "ab":
            by_route[int(r[f"route_{side}"])].append((float(r[f"s_{side}_mm"]),int(r["event_id"]),side))
    result={}
    for group in by_route.values():
        group.sort()
        for i,(position,event,side) in enumerate(group):
            distance=[position-group[i-1][0]] if i else []
            if i+1<len(group):
                distance.append(group[i+1][0]-position)
            result[event,side]=min(distance) if distance else None
    return result


def near_power(routes, index):
    data=table(P3/"00_baseline_audit/reference_geometry/phase1_parallel_green_overlap.csv")
    distances=[float(r["spacing_um"]) for r in data]
    kappas=[math.log(float(r["scalar_kappa_um_inv"])) for r in data]
    target=GEO/"G4_parallel_neighbours.csv"
    scenario=np.full((len(index),len(index)),np.nan)
    details=[]
    for r in table(target) if target.exists() else []:
        coupling=math.exp(float(np.interp(float(r["separation_um"]),distances,kappas)))
        local=math.sin(coupling*1000*float(r["overlap_mm"]))**2
        for a,b in (("a","b"),("b","a")):
            src,dst=int(r[f"route_{a}"]),int(r[f"route_{b}"])
            path=float(r[f"s_{a}_mm"])+routes[dst]["length_mm"]-float(r[f"s_{b}_mm"])
            power=local*10**(-.005*path/10)
            i,j=index[src],index[dst]
            scenario[i,j]=(scenario[i,j] if np.isfinite(scenario[i,j]) else 0.)+power
            details.append(dict(r,source=src,destination=dst,kappa_um_inv=coupling,local_power=local,
                                output_power=power))
    csv_table(BOARD/"adjacent_layer_parallel_scenario.csv",details)
    return scenario,len(details)


def matrix(pairs, index):
    shape=(len(index),len(index))
    power,partial,lo,hi,coherent = [np.full(shape,np.nan) for _ in range(5)]
    total=np.zeros(shape,dtype=np.uint16)
    missing=total.copy()
    for (src,dst),rows in pairs.items():
        i,j=index[src],index[dst]
        total[i,j]=len(rows)
        values=[(v,u) for v,u in rows if v is not None]
        missing[i,j]=len(rows)-len(values)
        if not values:
            continue
        partial[i,j]=sum(v for v,u in values)
        coherent[i,j]=sum(math.sqrt(v) for v,u in values)**2
        if len(values)==len(rows):
            power[i,j]=partial[i,j]
            if all(u is not None for v,u in values):
                lo[i,j]=sum(v*10**(-u/10) for v,u in values)
                hi[i,j]=sum(v*10**(u/10) for v,u in values)
    return dict(power=power,partial_power=partial,sensitivity_lo=lo,sensitivity_hi=hi,
                same_phase_covered_scenario=coherent,total_count=total,missing_count=missing,
                valid=np.isfinite(power),has_crossing=total>0,missing=missing>0)


def main():
    radii=radius_database()
    elevations={str(int(r["height_um"])):r for r in table(P3/"s_bend_final.csv")}
    angular=table(ROOT/"crossing_database_final.csv")
    selected={tuple(r["key"]):r for r in json.loads((ROOT/"03_final_crossing_database/selection.json").read_text())}
    inherited_curve=table(P3/"06_real_geometry_crossing/paired_curvature_sensitivity.csv")
    curve_file=list(inherited_curve)
    newest=GEO/"minimum_angle_curvature_control.csv"
    if newest.is_file():
        extra=table(newest)
        if len({r["grid_um"] for r in extra})>=2:
            curve_file+=extra
    families=defaultdict(list)
    for r in curve_file:
        if float(r["angle_deg"])<=50:
            families[int(r["event_id"]),r["scope"]].append(r)
    curve={}
    for key,group in families.items():
        ils=[float(r["difference_il_db"]) for r in group]
        if len({r["grid_um"] for r in group}) < 2 or max(ils)-min(ils)>.005:
            continue
        candidate=dict(min(group,key=lambda r:float(r["grid_um"])))
        xts=[float(r["difference_xt_db"]) for r in group if r["difference_xt_db"]]
        if len(xts)!=len(group) or max(xts)-min(xts)>1:
            candidate["difference_xt_db"]=""
        curve[key]=candidate
    curve_max={scope:max(abs(float(r["difference_il_db"])) for r in inherited_curve if r["scope"]==scope)
               for scope in SCOPES}
    curve_xt_max={scope:max(abs(float(r["difference_xt_db"])) for r in inherited_curve
                            if r["scope"]==scope and r["difference_xt_db"]) for scope in SCOPES}
    summaries=[]
    for geom in ("G4","variable_radius","G5","G6","G7"):
        source=json.loads((GEO/f"{geom}_geometry.json").read_text())
        route={int(k):v for k,v in source["routes"].items()}
        ids=sorted(route)
        index={k:i for i,k in enumerate(ids)}
        events=table(GEO/f"{geom}_events.csv")
        adjacency=nearest_interactions(events)
        pairs={s:defaultdict(list) for s in SCOPES}
        losses=defaultdict(list)
        counts=Counter()
        mapping=[]
        for ev in events:
            angle=float(ev["angle_deg"])
            event=int(ev["event_id"])
            for a,b in (("a","b"),("b","a")):
                src,dst=int(ev[f"route_{a}"]),int(ev[f"route_{b}"])
                s0,s1=float(ev[f"s_{a}_mm"]),float(ev[f"s_{b}_mm"])
                branch=ev["branch"]
                row=dict(ev,source_route=src,destination_route=dst,source_s_mm=s0,destination_s_mm=s1,
                         nearest_source_event_mm=adjacency[event,a],nearest_destination_event_mm=adjacency[event,b])
                for scope in SCOPES:
                    il,err,solver,state,loss_source=angular_loss(angular,angle,scope)
                    xt=estimate(selected,angle,scope,branch)
                    delta=curve.get((event,scope)) if geom=="G4" and a=="a" else None
                    shallow=angle<=8 and ev["structure"]=="arc_arc" and (
                        float(ev["kappa_a_mm_inv"])*float(ev["kappa_b_mm_inv"])>0)
                    acute=curve.get((581,scope)) if shallow else None
                    k_error=max(curve_max[scope],abs(float(acute["difference_il_db"]))) if acute else curve_max[scope]
                    if il is not None and delta:
                        il+=float(delta["difference_il_db"])
                    if err is not None and ev["structure"]!="line_line":
                        err+=k_error
                    center=xt.get("value_db")
                    if center is not None and branch=="P3" and delta and delta["difference_xt_db"]:
                        center+=float(delta["difference_xt_db"])
                    local_actual=bool(delta and event==581)
                    if local_actual:
                        il=float(delta["curved_il_db"])
                        solver,state,loss_source="BeamPROP","local_matched_curve_candidate",delta["curved_source"]
                        envelope=families[event,scope]
                        values=[float(r["curved_il_db"]) for r in envelope]
                        err=max(values)-min(values)
                        if branch=="P3" and delta["difference_xt_db"]:
                            center=float(delta["curved_xt_db"])
                            measured=[float(r["curved_xt_db"]) for r in envelope]
                            xt=dict(state="B",method="actual_event_candidate",source=delta["curved_source"],
                                    spread_db=max(measured)-min(measured),
                                    threshold_db=db(10*float(delta["curved_background"])))
                    path=s0+route[dst]["length_mm"]-s1
                    power=10**((center-path*.005)/10) if center is not None else None
                    sensitivity=xt.get("spread_db")
                    if sensitivity is not None and ev["structure"]!="line_line" and not local_actual:
                        sensitivity+=curve_xt_max[scope]
                    pairs[scope][src,dst].append((power,sensitivity))
                    losses[src,scope].append((il,err,k_error if ev["structure"]!="line_line" else 0.))
                    il_class=("missing" if il is None else "actual_event" if local_actual else "angle_proxy" if state=="engineering_angle_proxy"
                              or "interpolated" in state
                              or ev["structure"]!="line_line" else "direct_angle")
                    xt_class=("resolution_only" if xt["state"]=="D" else "physical_upper_bound" if xt["state"]=="C"
                              else "missing" if center is None else "actual_event" if xt.get("method")=="actual_event_candidate"
                              else "engineering_proxy"
                              if ev["structure"]!="line_line" or xt.get("method")=="engineering_angle_proxy"
                              else "controlled_interpolation" if xt.get("method")=="controlled_endpoint_interpolation"
                              else "direct_angle")
                    counts[f"{scope}_il_{il_class}"]+=1
                    counts[f"{scope}_xt_{xt_class}"]+=1
                    row.update({f"{scope}_il_db":il,f"{scope}_il_solver":solver,f"{scope}_il_state":state,
                                f"{scope}_il_source":loss_source,
                                f"{scope}_il_coverage":il_class,f"{scope}_il_spread_db":err,
                                f"{scope}_xt_local_db":center,f"{scope}_xt_power_out":power,
                                f"{scope}_xt_spread_db":sensitivity,f"{scope}_xt_state":xt["state"],
                                f"{scope}_xt_resolution_db":xt.get("threshold_db"),f"{scope}_xt_coverage":xt_class,
                                f"{scope}_xt_source":xt.get("source"),f"{scope}_curvature_source":delta["curved_source"] if delta else None})
                mapping.append(row)
        planes={s:matrix(pairs[s],index) for s in SCOPES}
        routes=[]
        for rid in ids:
            i=index[rid]
            planar,prop,missing=route_base(route[rid],radii,elevations)
            row=dict(route_id=rid,length_mm=route[rid]["length_mm"],propagation_db=prop,
                     planar_envelope_db=planar,unqualified_transition_count=missing)
            for s in SCOPES:
                elevation = sum(float(elevations[str(h)][f"l{s}_db"]) for h,r in route[rid]["elevation"]
                                if r==15 and str(h) in elevations)
                elevation_spread=sum(float(elevations[str(h)][f"observed_{s}_uncertainty_db"])
                                     for h,r in route[rid]["elevation"] if r==15 and str(h) in elevations)
                local=losses[rid,s]
                absent=sum(v is None for v,u,curved in local)
                crossing=sum(v for v,u,curved in local if v is not None)
                total=None if missing or absent or planar is None or prop is None else prop+planar+elevation+crossing
                spread=sum(u for v,u,curved in local) if all(u is not None for v,u,curved in local) else None
                scenario=elevation_spread+sum(u if u is not None else .005+geometry_error
                                              for v,u,geometry_error in local)
                m=planes[s]
                inbound=m["partial_power"][:,i]
                outbound=m["partial_power"][i,:]
                row.update({f"{s}_s_bend_db":elevation,f"{s}_crossing_covered_db":crossing if not absent or len(local)>absent else None,
                            f"{s}_missing_il_events":absent,f"{s}_total_engineering_db":total,
                            f"{s}_crossing_spread_db":spread,
                            f"{s}_stress_missing_uncertainty_events":sum(u is None for v,u,curved in local),
                            f"{s}_loss_stress_lo_db":total-planar-scenario if total is not None else None,
                            f"{s}_loss_stress_hi_db":total+scenario if total is not None else None,
                            f"{s}_xt_outbound_covered_db":db(float(np.nansum(outbound))),
                            f"{s}_xt_inbound_equal_inputs_covered_db":db(float(np.nansum(inbound))),
                            f"{s}_xt_inbound_missing_events":int(m["missing_count"][:,i].sum()),
                            f"{s}_xt_outbound_missing_events":int(m["missing_count"][i,:].sum()),
                            f"{s}_xt_worst_inbound_pair_covered_db":db(float(np.nanmax(inbound))) if np.any(np.isfinite(inbound)) else None})
            routes.append(row)
        scheme_summary=dict(geometry=geom,events=len(events),geometry_matches=source["audit"]["count_matches"],
                            min_angle_deg=source["audit"]["minimum_angle_deg"],coverage=counts,
                            transition_gap_routes=sum(bool(r["unqualified_transition_count"]) for r in routes))
        for s in SCOPES:
            scheme_summary[f"{s}_loss"]=stats(r[f"{s}_total_engineering_db"] for r in routes)
            scheme_summary[f"{s}_xt_covered_events"]=int(planes[s]["total_count"].sum()-planes[s]["missing_count"].sum())
            scheme_summary[f"{s}_xt_complete_pairs"]=int(planes[s]["valid"].sum())
            scheme_summary[f"{s}_xt_partial_only_pairs"]=int((np.isfinite(planes[s]["partial_power"]) & ~planes[s]["valid"]).sum())
            for side in ("lo","hi"):
                band=stats(r[f"{s}_loss_stress_{side}_db"] for r in routes)
                scheme_summary[f"{s}_mean_stress_{side}_db"]=band.get("mean")
            scheme_summary[f"{s}_xt_inbound_covered"]=stats(r[f"{s}_xt_inbound_equal_inputs_covered_db"] for r in routes)
            m=planes[s]["partial_power"]
            scheme_summary[f"{s}_worst_pair_covered_db"]=db(float(np.nanmax(m))) if np.any(np.isfinite(m)) else None
        summaries.append(scheme_summary)
        csv_table(ROOT/"06_scheme_comparison"/f"{geom}_routes.csv",routes)
        if geom=="G4":
            near, count=near_power(route,index)
            fundamental=planes["fund"]
            measured_near=np.isfinite(near)
            combined=fundamental["power"].copy()
            combined[fundamental["valid"] & measured_near] += near[fundamental["valid"] & measured_near]
            near_only=measured_near & ~fundamental["has_crossing"]
            combined[near_only]=near[near_only]
            for i,row in enumerate(routes):
                row["modelled_parallel_neighbour_inbound_covered_db"]=db(float(np.nansum(near[:,i])))
                row["fund_inbound_crossing_plus_parallel_scenario_db"]=db(float(np.nansum(combined[:,i])))
            csv_table(ROOT/"crossing_event_mapping.csv",mapping)
            csv_table(ROOT/"board_per_route_final.csv",routes)
            categories=("actual_event","direct_angle","controlled_interpolation","angle_proxy","engineering_proxy",
                        "physical_upper_bound","resolution_only","missing")
            coverage=[dict(scope=s,metric=m,evidence=category,directed_events=counts[f"{s}_{m}_{category}"],
                           fraction=counts[f"{s}_{m}_{category}"]/(2*len(events)))
                      for s in SCOPES for m in ("il","xt") for category in categories]
            csv_table(BOARD/"coverage.csv",coverage)
            np.savez_compressed(ROOT/"board_direct_crosstalk_matrix.npz",route_ids=ids,
                                adjacent_parallel_scenario=near,
                                fund_crossing_plus_parallel_scenario=combined,
                                **{f"{s}_{key}":value for s,p in planes.items() for key,value in p.items()
                                   if key in {"power","partial_power","sensitivity_lo","sensitivity_hi","same_phase_covered_scenario"}})
            np.savez_compressed(ROOT/"board_crosstalk_validity_mask.npz",route_ids=ids,
                                measured_parallel_geometry=measured_near,
                                **{f"{s}_{key}":value for s,p in planes.items() for key,value in p.items()
                                   if key in {"valid","has_crossing","missing","total_count","missing_count"}})
            write_json(ROOT/"board_summary.json",dict(scheme_summary,neighbour_ordered_segments=count,
                directed_events=2*len(events),reference="unit launch at source input; row=source, column=destination",
                direct_matrix_scope="single same-plane crossing; NaN for missing or unmodelled; partial power is available subset",
                guided_il_scope="matched-relative overlap scenario",network_transfer_ready=False))
    rows=[]
    for r in summaries:
        row={k:v for k,v in r.items() if k not in ("coverage","fund_loss","guided_loss","fund_xt_inbound_covered","guided_xt_inbound_covered")}
        for scope in SCOPES:
            for key in ("loss","xt_inbound_covered"):
                row.update({f"{scope}_{key}_{n}":v for n,v in r[f"{scope}_{key}"].items()})
        row["ranking_status"]="engineering_scenario_only"
        rows.append(row)
    csv_table(ROOT/"scheme_comparison.csv",rows)
    write_json(ROOT/"06_scheme_comparison/summary.json",summaries)


if __name__=="__main__":
    main()
