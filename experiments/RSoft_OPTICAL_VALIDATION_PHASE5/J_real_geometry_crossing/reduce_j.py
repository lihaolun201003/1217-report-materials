"""Reduce Task J's native scalar traces into discrete evidence and audit checks."""
from collections import Counter, defaultdict
import csv
import json
import math
import msvcrt
from pathlib import Path
import statistics
import sys

import numpy as np

from native_j import ROOT, PHASE, DESIGNS, digest, jobs, read, save, processes, monitors, now, point

SCOPES = {"fund": (1,), "same_pol_guided": (1, 3, 4), "full_vector_guided": ()}
HP = PHASE/"H_crossing_loss_convergence/crossing_loss_final_v2.csv"
IP = PHASE/"I_directional_crossing_crosstalk/J_HANDOFF.json"
A = PHASE/"00_audit"
PAST = PHASE.parent/"RSoft_OPTICAL_VALIDATION_PHASE4/04_geometry_mapping/minimum_angle_curvature_control.csv"
GATE_DB = .005


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def csv_out(path, rows):
    names = list(dict.fromkeys(k for r in rows for k in r))
    temp = path.with_suffix(".tmp")
    with temp.open("w",encoding="utf-8",newline="") as stream:
        out=csv.DictWriter(stream,fieldnames=names)
        out.writeheader()
        out.writerows(rows)
    temp.replace(path)


def db(p):
    return -10*math.log10(p) if p is not None and p>0 else None


def recheck_pilot():
    for path in sorted((ROOT/"native").glob("G4_581_A_forward_coarse_*/*/*/result.json")):
        result=read(path)
        if result["success"] or not (result.get("issue") or "").startswith("Monitor ended early at"):
            continue
        folder=path.parent
        case=read(folder/"case.json")
        if result["exit_code"] or result["missing"] or result["errors"]:
            continue
        if any(digest(folder/f)!=h for f,h in result["checksums"].items()):
            raise ValueError(f"Damaged original pilot output {folder}")
        hdr, arr=monitors(folder)
        tolerance=2+case["step_um"]
        difference=abs(arr[-1,0]-case["window_z_um"][1])
        if arr.shape[1]!=8 or not np.all(np.diff(arr[:,0])>0) or difference>tolerance:
            continue
        save(folder/"validation_recheck.json",
             dict(success=True, previous_result_sha256=digest(path), trace_sha256=digest(folder/"out.mon"),
                  monitor_step_request_um=2, solver_step_um=case["step_um"], last_z_um=arr[-1,0],
                  requested_z_um=case["window_z_um"][1], distance_um=difference, max_tolerance_um=tolerance,
                  reason="Native monitor uses a sampling interval distinct from the propagation step.",
                  monitor_header=hdr))


def collect(finish=False):
    queue=read(PHASE/"checkpoint.json")["task_J"]
    cases=queue["native_cases"]
    groups=defaultdict(dict)
    for plan in sorted(ROOT.glob("native_plan_*.json")):
        for name, meta in read(plan).items():
            if "event_id" not in meta:
                continue
            key=(meta["scheme"],meta["event_id"],meta["traversal"],meta["variant"])
            hit=cases.get(name,{})
            groups[key][meta["kind"]]=(meta,name,hit)
    results={}
    hashes=[]
    for key,members in groups.items():
        traces={}
        for kind, (meta, name, run) in members.items():
            if not run.get("path"):
                continue
            folder=ROOT/run["path"]
            result=read(folder/"result.json")
            verified=result["success"] or (folder/"validation_recheck.json").is_file()
            if not verified:
                continue
            if digest(folder/"out.mon")!=result["checksums"]["out.mon"]:
                raise ValueError(f"Monitor hash mismatch in {folder}")
            if digest(folder/"case.json")!=result["checksums"]["case.json"]:
                raise ValueError(f"Case metadata hash mismatch in {folder}")
            if finish and any(digest(folder/f)!=h for f,h in result["checksums"].items()):
                raise ValueError(f"Artifact hash mismatch in {folder}")
            hdr, arr=monitors(folder)
            expected=[1,0,1,1,2,2,2]
            if list(map(int,hdr[1]))!=expected or hdr[2].count("FILE_POWER")!=6:
                raise ValueError(f"Unexpected native monitor assignment {folder}")
            if np.any(arr[:,1:]<0):
                raise ValueError(f"Native linear power with negative entries {folder}")
            traces[kind]=(meta,name,run["path"],arr)
            hashes.append(dict(case=name, path=run["path"], artifact="out.mon",
                               sha256=result["checksums"]["out.mon"],
                               mode_metadata_sha256=result["checksums"]["case.json"],
                               result_sha256=digest(folder/"result.json")))
        results[key]=(members,traces)
    return queue,results,hashes


def modal(t,cols):
    return float(t[list(cols)].sum())


def compare(groups):
    rows=[]
    for key, (members,traces) in groups.items():
        if len(traces)!=len(DESIGNS):
            continue
        crossings=[traces[k] for k in DESIGNS if k.endswith("_cross")]
        through=[traces[k] for k in DESIGNS]
        endpoint=min(t[3][-1,0] for t in through)
        for port in ("end", "separation_20um", "separation_15um"):
            meta=through[0][0]
            crossing_z=meta["crossing_z_um"]
            theta=math.radians(float(meta["frame"]["theta_b_deg"]))
            if port=="end":
                z_req=endpoint
            else:
                sep=int(port.split("_")[1].removesuffix("um"))
                z_req=crossing_z+sep/math.tan(abs(theta))
                if z_req>endpoint:
                    continue
            for scope, cols in SCOPES.items():
                if not cols:
                    continue
                row=dict(scheme=key[0],event_id=key[1],traversal=key[2],variant=key[3],mode_scope=scope,
                         port_selection=port,z_target_um=z_req,angle_deg=abs(math.degrees(theta)),
                         grid_um=meta["grid_um"],step_um=meta["step_um"],pad_um=meta["padding_um"],
                         pade_order=meta["pade_order"], launch_mode=meta["launch_mode"],
                         launch_frame=meta.get("launch_frame","crossing_tangent"), boundary=meta["boundary"], pml_um=meta["pml_um"],
                         launch_port="A_smin",through_port="A_smax",
                         direction_of_B="B_smax to B_smin" if str(meta["frame"].get("bpm_secondary_reversed",False)).lower()=="true" else "B_smin to B_smax",
                         kappa_a_mm_inv=meta["shape"]["1"]["kappa_um_inv"]*1000,
                         kappa_b_propagation_mm_inv=meta["shape"]["2"]["kappa_um_inv"]*1000)
                if key[2]=="A_reverse":
                    row["launch_port"],row["through_port"]="A_smax","A_smin"
                    row["direction_of_B"]=("B_smin to B_smax" if row["direction_of_B"]=="B_smax to B_smin"
                                           else "B_smax to B_smin")
                values={}
                max_port_mismatch=0.
                for kind,(branch,_,path,arr) in traces.items():
                    output=arr[int(np.argmin(abs(arr[:,0]-z_req)))]
                    inp=arr[0,:]
                    prefix=kind+"_"
                    row[prefix+"source"]=path
                    row[prefix+"z_input_um"]=float(inp[0])
                    row[prefix+"z_output_um"]=float(output[0])
                    primary=branch["shape"]["1"]
                    k=primary["kappa_um_inv"]
                    t=math.radians(primary["center_theta_deg"])
                    z_rel=output[0]-crossing_z
                    row[prefix+"output_arclength_from_crossing_um"]=(
                        (math.asin(math.sin(t)+k*z_rel)-t)/k if k else z_rel/math.cos(t))
                    centers=[point(math.radians(branch["shape"][arm]["center_theta_deg"]),
                                   branch["shape"][arm]["kappa_um_inv"],z_rel,crossing_z)
                             for arm in ("1","2")]
                    row[prefix+"output_same_axial_centers_x_um"]=abs(centers[1][0]-centers[0][0])
                    row[prefix+"output_a_tangent_deg"]=centers[0][2]
                    row[prefix+"output_b_tangent_deg"]=centers[1][2]
                    max_port_mismatch=max(max_port_mismatch,abs(output[0]-z_req))
                    row[prefix+"P_in_total"]=float(inp[2])
                    row[prefix+"P_in_M0"]=float(inp[1])
                    row[prefix+"P_in_M1"]=float(inp[3])
                    row[prefix+"P_in_M2"]=float(inp[4])
                    row[prefix+"P_out_total_window"]=float(output[2])
                    row[prefix+"P_out_A"]=modal(output,cols)
                    row[prefix+"P_out_B"]=modal(output,tuple({1:5,3:6,4:7}[c] for c in cols))
                    if inp[2]<=0.01:
                        raise ValueError(f"Underflow incident window power {path}")
                    values[kind]=row[prefix+"P_out_A"]/row[prefix+"P_in_total"]
                C,C0,S,S0=[values[kind] for kind in DESIGNS]
                valid=min(C,C0,S,S0)>.01
                row["il_eligible"]=valid
                row["il_exclusion"]="" if valid else "Near-zero through modal reference; powers preserved for mode conversion"
                row.update(
                    real_cross_apparent_il_db=db(C),
                    straight_cross_apparent_il_db=db(S),
                    real_excess_il_db=db(C/C0) if valid else None,
                    straight_excess_il_db=db(S/S0) if valid else None,
                    raw_real_minus_straight_db=db(C/S) if valid else None,
                    isolated_arm_real_minus_straight_db=db(C0/S0) if valid else None,
                    delta_crossing_db=db((C/C0)/(S/S0)) if valid else None,
                    max_monitor_port_offset_um=max_port_mismatch,
                    reference_power_scope="scalar incident transverse window power",
                    output_power_scope=("tilted file M0 overlap" if scope=="fund" else
                                        "sum of three same-polarization tilted file overlaps"),
                    B_monitor_is_scalar_diagnostic=True,
                )
                row["delta_closure_error_db"]=abs(row["raw_real_minus_straight_db"]-
                                              row["isolated_arm_real_minus_straight_db"]-row["delta_crossing_db"]) if valid else None
                rows.append(row)
    return rows


def upper_abs_change(base, other, field):
    return abs(other[field]-base[field]) if base and other else None


def margins(rows):
    by={(r["scheme"],r["event_id"],r["traversal"],r["variant"],r["mode_scope"],r["port_selection"]):r
        for r in rows}
    out=[]
    for row in rows:
        if row["port_selection"]!="end":
            continue
        k=(row["scheme"],row["event_id"],row["traversal"])
        scope=row["mode_scope"]
        variant=row["variant"]
        candidates={
            "aligned_fine": ("aligned_coarse","aligned","aligned_step","aligned_window","aligned_pade",
                             "aligned_ports","aligned_normal_width"),
            "fine":("coarse","base","step","window","pade","long_ports","normal_width"),
        }.get(variant,())
        if not candidates:
            continue
        dif={}
        real_changes={}
        base=by.get((*k,"aligned" if variant=="aligned_fine" else "base",scope,"end"))
        reference_name="aligned" if variant=="aligned_fine" else "base"
        for target in candidates:
            # Isolate each factor against the corresponding grid/frame baseline.
            other=by.get((*k,target,scope,"end"))
            if other and base and target!=reference_name:
                dif[target]=upper_abs_change(base,other,"delta_crossing_db")
                real_changes[target]=upper_abs_change(base,other,"real_excess_il_db")
        fine_diff=upper_abs_change(base,row,"delta_crossing_db")
        if fine_diff is not None:
            dif["fine_minus_base"] = fine_diff
            real_changes["fine_minus_base"]=upper_abs_change(base,row,"real_excess_il_db")
        port_ranges={}
        for port in ("separation_15um","separation_20um"):
            alternative=by.get((*k,variant,scope,port))
            if alternative:
                port_ranges[port]=upper_abs_change(row,alternative,"delta_crossing_db")
        # The result is kept conservative until mode/port controls and independent source basis pass.
        out.append(dict(scheme=k[0],event_id=k[1],traversal=k[2],mode_scope=scope,main_variant=variant,
                        coarse_to_base_delta_db=dif.get("aligned_coarse",dif.get("coarse")),
                        fine_to_base_delta_db=fine_diff,
                        observed_ofat_db=dif, ofat_sum_db=sum(dif.values()),
                        observed_real_excess_ofat_db=real_changes,
                        observed_real_excess_ofat_sum_db=sum(real_changes.values()),
                        output_port_sensitivity_db=port_ranges, observed_gate_db=GATE_DB,
                        converged_relative_screen_within_005_db=bool(
                            len(dif)>=7 and sum(dif.values())<=GATE_DB and sum(real_changes.values())<=GATE_DB and
                            len(port_ranges)==2 and max(port_ranges.values())<=GATE_DB),
                        reason="Scalar scope; independent mode-reference and source checks also required"))
    return out


def surrogate(rows):
    selected=[r for r in rows if r["traversal"]=="A_forward" and r["variant"]=="aligned_fine"
              and r["port_selection"]=="end"]
    out=[]
    for scope in ("fund","same_pol_guided"):
        data=[r for r in selected if r["mode_scope"]==scope]
        for held in data:
            train=[r for r in data if r is not held]
            err0=held["delta_crossing_db"]
            # One coefficient: scaled signed curvature magnitude over the tangent interaction interval.
            def feature(r):
                return abs(r["kappa_a_mm_inv"]+r["kappa_b_propagation_mm_inv"])/math.sin(math.radians(r["angle_deg"]))
            xx=[feature(r) for r in train]
            coeff=sum(x*r["delta_crossing_db"] for x,r in zip(xx,train))/sum(x*x for x in xx) if len(xx)>=2 and any(xx) else None
            prediction=coeff*feature(held) if coeff is not None else None
            out.append(dict(scheme=held["scheme"], event_id=held["event_id"],mode_scope=scope,training_groups=len(train),
                            actual_correction_db=err0,zero_correction_prediction_db=0,zero_correction_abs_error_db=abs(err0),
                            curvature_prediction_db=prediction,curvature_abs_error_db=abs(err0-prediction) if prediction is not None else None,
                            gate_db=GATE_DB,experimental_only=True))
    return out


def final_rows(rows, sensitivity):
    endpoints={(r["scheme"],r["event_id"],r["traversal"],r["variant"],r["mode_scope"]):r
               for r in rows if r["port_selection"]=="end"}
    changes={(r["scheme"],r["event_id"],r["traversal"],r["mode_scope"],r["main_variant"]):r for r in sensitivity}
    geometry=ROOT/"solver_frames_j.json"
    roster=read(geometry) if geometry.is_file() else []
    groups=sorted({k[:3] for k in endpoints if k[2]!="B_sign_flip"} | {(r["scheme"],int(r["event_id"]),"A_forward") for r in roster})
    release=[]
    candidates=[]
    for scheme,event,traversal in groups:
        for scope in SCOPES:
            for variant in ("aligned_fine","aligned","fine","base"):
                obs=endpoints.get((scheme,event,traversal,variant,scope))
                if obs:
                    break
            common=dict(scheme=scheme,event_id=event,traversal=traversal,mode_scope=scope,wavelength_nm=1310,
                        core_um="7x7",n_core=1.5065,n_clad=1.5,solver_version="RSoft 2020.03",
                        directional_xt_db=None,directional_xt_grade="E")
            release.append(dict(common,accepted_il_db=None,il_grade="B" if obs else "E",admitted=False,
                                reason=("scalar candidate reported separately" if obs else
                                        ("qualified full-vector power unavailable" if scope=="full_vector_guided" else
                                         "No qualified paired scalar case for this geometry and direction"))))
            if not obs:
                continue
            check=changes.get((scheme,event,traversal,scope,variant),{})
            nearby=[r["delta_crossing_db"] for k,r in endpoints.items()
                    if k[:3]==(scheme,event,traversal) and k[-1]==scope and
                    r["launch_mode"]==obs["launch_mode"]]
            candidates.append(dict(common,grade="B",record_type="native_solve_derived_engineering_candidate",
                                   angle_deg=obs["angle_deg"],configuration=variant,grid_um=obs["grid_um"],
                                   straight_excess_il_db=obs["straight_excess_il_db"], real_excess_il_db=obs["real_excess_il_db"],
                                   difference_il_db=obs["delta_crossing_db"], min_observed_difference_db=min(nearby),
                                   max_observed_difference_db=max(nearby), fine_to_base_difference_change_db=check.get("fine_to_base_delta_db"),
                                   scope="7 um same-layer local scalar crossing; specified launch and local output; no board transfer",
                                   raw_row_key=f"{scheme}/{event}/{traversal}/{variant}/{scope}/end",
                                   raw_sources=" | ".join(obs[k+"_source"] for k in DESIGNS)))
    return release,candidates


def resource_stats():
    values=table(ROOT/"native_resource_usage.csv")
    if not values:
        return {}
    cpu=[float(r["cpu_percent"]) for r in values]
    per_second=defaultdict(set)
    for row in values:
        per_second[row["utc"]].add(row["pid"])
    capped_processes=set()
    for path in (ROOT/"native").glob("*/*/*/process.json"):
        stamp=read(path)
        if stamp.get("worker_cpu_affinity"):
            capped_processes.add((path.parents[2].name,str(stamp["pid"])))
    capped_cpu=[float(r["cpu_percent"]) for r in values if (r["case"],r["pid"]) in capped_processes]
    return dict(samples=len(values), individual_native_pids=len({r["pid"] for r in values}),
                cpu_min_percent=min(cpu),cpu_median_percent=statistics.median(cpu),cpu_max_percent=max(cpu),
                cpu_over_80_samples=sum(x>80 for x in cpu),min_available_gib=min(int(r["available_bytes"]) for r in values)/2**30,
                max_per_process_gib=max(int(r["rss_bytes"]) for r in values)/2**30,
                min_free_disk_gib=min(int(r["disk_free_bytes"]) for r in values)/2**30,
                peak_simultaneously_sampled=max(map(len,per_second.values())),
                capped_samples=len(capped_cpu),
                capped_cpu_median_percent=statistics.median(capped_cpu) if capped_cpu else None,
                capped_cpu_max_percent=max(capped_cpu) if capped_cpu else None,
                capped_cpu_over_80_samples=sum(x>80 for x in capped_cpu))


def main():
    finish="--finish" in sys.argv
    if finish and processes():
        raise RuntimeError("Native solver still running")
    recheck_pilot()
    queue,groups,index=collect(finish)
    rows=compare(groups)
    valid=[r for r in rows if r["il_eligible"]]
    launch_checks=[abs(r[geom+"_cross_P_in_"+mode]-r[geom+"_isolated_P_in_"+mode])
                   for r in rows if r["port_selection"]=="end" and r["mode_scope"]=="fund"
                   for geom in ("real","straight") for mode in ("total","M0","M1","M2")]
    sensitivity=margins(valid)
    continuous=surrogate(valid)
    release,candidates=final_rows(valid,sensitivity)
    candidate_index={(r["scheme"],r["event_id"],r["traversal"],r["mode_scope"],r["configuration"]):r for r in candidates}
    for r in rows:
        key=(r["scheme"],r["event_id"],r["traversal"],r["mode_scope"],r["variant"])
        c=candidate_index.get(key) if r["port_selection"]=="end" else None
        r.update(evidence_grade="B" if r["il_eligible"] else "D", evidence_state="engineering_candidate" if c else "diagnostic",
                 formal_v2_admission=False,
                 fine_to_base_difference_change_db=c.get("fine_to_base_difference_change_db") if c else None,
                 min_observed_difference_db=c.get("min_observed_difference_db") if c else None,
                 max_observed_difference_db=c.get("max_observed_difference_db") if c else None,
                 candidate_scope=c.get("scope") if c else None)
    csv_out(ROOT/"curvature_effect_validation.csv",rows)
    csv_out(ROOT/"modal_sensitivity_summary.csv",sensitivity)
    geometry={(r["scheme"],int(r["event_id"])):r for r in table(ROOT/"geometry_inventory.csv")}
    for r in release:
        physical=geometry[(r["scheme"],r["event_id"])]
        r.update(angle_deg=float(physical["angle_deg"]), structure_ordered=physical["structure_ordered"],
                 route_a=int(physical["a_route_id"]),route_b=int(physical["b_route_id"]),
                 original_geometry_branch=physical["frozen_branch"],
                 native_kappa_a_mm_inv=float(physical["a_kappa_native_mm_inv"]),
                 native_kappa_b_mm_inv=float(physical["b_kappa_native_mm_inv"]))
    csv_out(ROOT/"real_crossing_database_v2.csv",release)
    csv_out(ROOT/"native_trace_sha256.csv",index)
    csv_out(ROOT/"independent_model_validation.csv",continuous)
    inherited=[r for r in table(PAST) if r["grid_um"]=="0.175"]
    evidence_h=[r for r in table(HP) if r["release_admission"]=="eligible_new_A"]
    save(ROOT/"crossing_geometry_model.json",
         dict(version="RSoft_7um_1310nm_OpticalDB_v2.0",stage="J",model_type="discrete_lookup",
              accepted_new_optical_rows=0,nullable_values=True,
              keys=["scheme","event_id","traversal","mode_scope"],threshold_db=GATE_DB,
              formal_table="real_crossing_database_v2.csv",engineering_observables="curvature_effect_validation.csv",
              independent_validation="independent_model_validation.csv",
              engineering_model="same-angle straight baseline plus a one-coefficient scalar curvature diagnostic",
              continuous_interpolation_admitted=False,
              query_unknown_event_or_mode="return null",
              independent_holdout_counts=dict(Counter(r["mode_scope"] for r in continuous)),
              heldout_exceedances=dict(Counter(r["mode_scope"] for r in continuous
                                               if r["curvature_abs_error_db"] is not None and
                                               r["curvature_abs_error_db"]>GATE_DB)),
              disallowed=["continuous extrapolation","high-angle BeamPROP","joint/lift optical estimation",
                          "full-vector guided power","directional XT","multi-event coherent composition"],
              historical_581_status="reproduced for original excitation and ports; engineering scope",
              source_edges=dict(h_relative_straight=[dict(angle=float(r["angle_deg"]),scope=r["mode_scope"],
                                                         value_db=float(r["excess_il_db"]),grade="A") for r in evidence_h],
                                i_absolute_directional_eligible=read(IP)["eligible_new_directional_rows"])))
    verification=dict(stage="J",K_started=False, H_new_A_straight_rows=len(evidence_h),
                      I_absolute_directional_rows=read(IP)["eligible_new_directional_rows"],
                      geometry_and_evidence_source_hashes={p.name:digest(p) for p in (PAST,HP,IP,A/"EXPERIMENT_PRIORITY.json",
                                                                         A/"geometry_evidence.json",
                                                                         ROOT/"geometry_cases.json",ROOT/"solver_frames_j.json")},
                      group_count=len(groups),complete_groups=len({(r["scheme"],r["event_id"],r["traversal"],r["variant"]) for r in rows}),
                      paired_meter_rows=len(rows),formal_admitted_rows=sum(r["admitted"] for r in release),
                      engineering_rows=len(candidates),
                      historical_delta_db={r["scope"]:float(r["difference_il_db"]) for r in inherited},
                      runner_status=queue["status"],status_counts=dict(Counter(i["status"] for i in queue["native_cases"].values())),
                      peak_dispatched=queue["peak_dispatched"], resource_summary=resource_stats(),
                      distinct_verified_trace_runs=len({r["path"] for r in index}),
                      max_matched_launch_monitor_delta=max(launch_checks,default=None),
                      max_double_ratio_closure_db=max((r["delta_closure_error_db"] for r in rows if r["il_eligible"]),default=None),
                      simultaneous_solvers=processes(), raw_artifact_hashes_verified=finish,
                      final=finish)
    if finish:
        required={name for batch in ("pilot","event581","independent","launch_control")
                  for name,_,_ in jobs(batch)}
        attempted=queue["native_cases"]
        verification["required_case_records"]=len(required)
        verification["unattempted_native_cases"]=sorted(required-set(attempted))
        verification["unverified_or_failed_native_cases"]=[
            name for name in sorted(required & set(attempted))
            if not attempted[name]["path"] or not (
                read(ROOT/attempted[name]["path"]/"result.json")["success"] or
                (ROOT/attempted[name]["path"]/"validation_recheck.json").is_file())
        ]
        verification["pilot_readout_rechecks"]=len(list((ROOT/"native").glob("*/*/*/validation_recheck.json")))
        fields=read(ROOT/"field_checks_j.json")
        verification["field_recalculation"]={
            "complex_scalar_quartets":len(fields["quartets"]),
            "cases":len(fields["cases"]),
            "unavailable_cases":fields["unavailable_cases"],
            "signed_filebacked_output_sha256":digest(ROOT/"field_checks_j.json")
        }
        history=next(r for r in rows if r["scheme"]=="G4" and r["event_id"]==581 and r["variant"]=="base"
                     and r["port_selection"]=="end" and r["mode_scope"]=="fund")
        reproduction=abs(history["delta_crossing_db"]-verification["historical_delta_db"]["fund"])
        verification["event581_historical_fund_reproduction_abs_error_db"]=reproduction
        if reproduction>1e-5 or verification["max_double_ratio_closure_db"]>1e-12 or max(launch_checks)>1e-6:
            raise ValueError("Historical reconstruction or pair algebra failed")
        # Preserve missing samples and per-case failure provenance as a final evidence gap.
        with (PHASE/".phase5_queue.lock").open("r+b") as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            try:
                latest=read(PHASE/"checkpoint.json")
                latest["task_J"].update(status="verification_complete",scientific_status="discrete_scalar_engineering_candidates",
                                        updated_utc=now(),solver_processes=processes(),
                                        scheduler_pid=None,v2_admitted_rows=0,
                                        verification="J_real_geometry_crossing/J_verification.json",
                                        handoff="J_real_geometry_crossing/K_HANDOFF.json",K_started=False)
                save(PHASE/"checkpoint.json",latest)
                save(ROOT/"native_queue_summary.json",latest["task_J"])
            finally:
                lock.seek(0)
                msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)
        verification["shared_queue_lock_acquired_and_released"]=True
        verification["beamprop_alive_after_final_lock_release"]=processes()
        path=ROOT/"K_HANDOFF.json"
        handoff=read(path)
        handoff["optical_evidence"]={
            "formal_table":"real_crossing_database_v2.csv",
            "validation_and_engineering_candidates":"curvature_effect_validation.csv",
            "discrete_model":"crossing_geometry_model.json",
            "verification":"J_verification.json",
            "formal_v2_admitted_rows":verification["formal_admitted_rows"],
            "engineering_endpoint_rows":verification["engineering_rows"],
            "directional_xt_grade":"E",
            "scope":"Isolated-event scalar through loss, keyed by actual event, launch direction and mode scope.",
            "composition":"Multi-event interference and power transfer need independent K validation.",
            "legacy_581_caveat":"The v1 local correction is tied to the original launch and readout and should not be pooled across ports or event classes."
        }
        save(path,handoff)
    save(ROOT/"J_verification.json",verification)
    summary={k:verification[k] for k in ("complete_groups","paired_meter_rows","engineering_rows","status_counts","resource_summary")}
    print(json.dumps(summary,ensure_ascii=False))


if __name__=="__main__":
    main()
