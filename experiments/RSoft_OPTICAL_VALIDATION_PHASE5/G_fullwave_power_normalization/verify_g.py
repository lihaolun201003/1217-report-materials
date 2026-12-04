"""Verify the G artifacts and record scientific release gates."""
import csv
import json
import math
import msvcrt
from pathlib import Path
import statistics

import psutil

import queue_g as q
import reduce_g as r

ROOT=q.ROOT
PHASE=q.PHASE
REPO=ROOT.parents[2]
FILES=["FULLWAVE_POWER_NORMALIZATION_REPORT.md","absolute_power_calibration.csv",
       "modal_gram_audit.csv","closed_surface_power_balance.csv","yee_sampling_diagnostics.json"]
HISTORY=[
    "RSoft_OPTICAL_VALIDATION_PHASE5/00_audit/OPTICAL_AUDIT_REPORT.md",
    "RSoft_OPTICAL_VALIDATION_PHASE5/00_audit/EXPERIMENT_PRIORITY.json",
    "RSoft_OPTICAL_VALIDATION_PHASE5/F_s_bend_extension/G_HANDOFF.json",
    "RSoft_OPTICAL_VALIDATION_PHASE3/01_fullwave_solver_audit/closed_box_flux_g032.csv",
    "RSoft_OPTICAL_VALIDATION_PHASE3/01_fullwave_solver_audit/closed_box_flux_pilot.csv",
    "RSoft_OPTICAL_VALIDATION_PHASE3/01_fullwave_solver_audit/phasor_port_power_audit.csv",
    "RSoft_OPTICAL_VALIDATION_PHASE3/01_fullwave_solver_audit/phasor_straight_reference_audit.csv",
    "RSoft_OPTICAL_VALIDATION_PHASE4/01_power_normalization/assessment.json",
    "RSoft_FINAL/FINAL_RESULTS_TABLE.md",
]


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def f(x):
    return float(x)


def format_number(value,style=".6g"):
    return format(float(value),style) if value not in (None,"") else "—"


def checked_build():
    r.analyze()
    diag_path=ROOT/"yee_sampling_diagnostics.json"
    diag=json.loads(diag_path.read_text(encoding="utf-8"))
    probe=ROOT/"state_probe.json"
    diag.update(release_manuals={n:q.sha(q.INSTALL/"docs"/n) for n in ("fullwave.pdf","rsoftcad.pdf")},
                fwmodekit_probe=json.loads(probe.read_text()) if probe.exists() else None,
                github_head="922eb87d3aa174afe2ff72b4132c88d77dbf3cf3")
    q.save(diag_path,diag)
    cal=rows(ROOT/"absolute_power_calibration.csv")
    gram=rows(ROOT/"modal_gram_audit.csv")
    balances=rows(ROOT/"closed_surface_power_balance.csv")
    n={x["case"]:x for x in cal if x["kind"]=="native_tmn_power_and_overlap"}
    p={x["case"]:x for x in cal if x["kind"]=="paired_native_window_flux_scenario"}
    field={(x["case"],x["h_half_step_trial"]):x for x in cal
           if x["kind"]=="derived_export_grid_flux_trial" and x["aperture_um"]=="8.0"}
    overlap={(x["case"],x["port"]):x for x in gram
             if x["aperture_um"]=="8.0" and x["h_half_step_trial"]=="0"}
    assert all(x["calibrated_absolute"]=="False" for x in cal+gram+balances)
    assert all(x["reflection"]=="" and x["radiation"]=="" for x in balances)
    assert all(f(x["gram_orthogonalized_identity_error"])<1e-11 for x in gram)
    assert all(math.isclose(f(x["forward_only_gram_power"]),f(x["orthogonalized_forward_only_power"]),
                            rel_tol=1e-10,abs_tol=1e-15) for x in gram)
    for x in balances:
        residual=sum(f(x[t]) for t in ("through_plane_net","zminus_out","xp_out","xm_out","yp_out","ym_out"))
        assert math.isclose(residual,f(x["six_face_residual"]),abs_tol=2e-15)
        assert math.isclose(residual/f(x["input_plane_net"]),f(x["six_face_residual_over_input_net"]),
                            abs_tol=2e-15)
    for name,x in p.items():
        a,b=n[name],n[x["reference"]]
        assert math.isclose(f(x["output_input_ratio"]),f(a["output_input_ratio"])/f(b["output_input_ratio"]),
                            abs_tol=2e-15)
    for name,x in n.items():
        if f(x["flux_in"]) > 0:
            assert math.isclose(f(x["output_input_ratio"]),f(x["flux_out"])/f(x["flux_in"]),abs_tol=2e-15)
        else:
            assert x["output_input_ratio"] == ""
    sample=[x for x in rows(PHASE/"resource_usage.csv") if x["stage"]=="G"]
    events=[x for x in rows(PHASE/"execution_index.csv") if x["stage"]=="G"]
    running=set()
    peak=0
    for event in events:
        identity=(event["job"],event["attempt"])
        if event["status"]=="started":
            running.add(identity)
        elif event["status"] in ("completed","failed"):
            running.discard(identity)
        peak=max(peak,len(running))
    assert not running and peak==1
    solver_processes=q.processes()
    assert not solver_processes
    valid={n:(path,meta,res) for n,path,meta,res in r.get_runs()}
    history={name:q.sha(REPO/"experiments"/name) for name in HISTORY}
    failed=[dict(job=e["job"],attempt=e["attempt"],detail=e["detail"])
            for e in events if e["status"]=="failed"]
    resources=dict(logical_cpus=psutil.cpu_count(),physical_cpus=psutil.cpu_count(logical=False),
                   sample_count=len(sample),peak_concurrent_cases=peak,
                   mean_cpu_percent=statistics.mean(f(x["host_cpu_percent"]) for x in sample),
                   max_cpu_percent=max(f(x["host_cpu_percent"]) for x in sample),
                   min_available_gib=min(f(x["host_available_bytes"]) for x in sample)/2**30,
                   peak_sampled_rss_mib=max(f(x["process_rss_bytes"]) for x in sample)/2**20)
    base=n["straight_g024"]
    fine=n["straight_g018"]
    long=n["straight_g024_t155"]
    trials=[f(field[("straight_g024",str(k))]["output_input_db"]) for k in range(-1,2)]
    budget=dict(native_grid_delta_db=abs(f(base["output_input_db"])-f(fine["output_input_db"])),
                native_stop_delta_db=abs(f(base["output_input_db"])-f(long["output_input_db"])),
                native_adjacent_window_delta_db=abs(f(base["output_input_db"])-r.db(f(base["prior_window_ratio"]))),
                native_port_distance_delta_db=abs(r.db(f(base["flux_out_near"])/f(base["flux_out"]))),
                native_aperture_span_db=abs(r.db(f(base["flux_out_18um"])/f(base["flux_out_13um"]))),
                dft_h_phase_trial_span_db=max(trials)-min(trials),
                dft_quadrature_delta_db=abs(f(field[("straight_g024","0")]["output_input_db"])-
                                          f(field[("straight_g024","0")]["simpson_db"])),
                closed_residual_max_abs_ratio=max(abs(f(x["six_face_residual_over_input_net"]))
                                                 for x in balances if not x["case"].startswith("source_plane")),
                baseline_reverse_launch_template_at_input=f(base["native_reverse_overlap_in"]),
                pml_sensitivity=None)
    if "straight_g024_mode1" in n:
        same=["out.tmn","out_m16_f1_ey.dat","out_m17_f1_hx.dat"]
        left=valid["straight_g024"][0]
        right=valid["straight_g024_mode1"][0]
        budget["WGMODE_0_vs_1_same_file_hashes"]={k:q.sha(left/k)==q.sha(right/k) for k in same}
    for name in ("straight_g024_vector02","straight_g024_vector02_global"):
        if name in n:
            z=overlap[(name,"in6")]
            budget.setdefault("file_mode_index_2_fund_fractions",{})[name]=(
                f(z["projected_fund_pair"])/f(z["projected_fwd_6"]))
    loc_box=next((x for x in balances if x["case"]=="straight_box_g024_located"),None)
    if loc_box:
        budget["explicit_global_z_control"]=dict(
            probe_outward_net=f(loc_box["behind_source_plane_net"]),
            signed_closure_residual_ratio=f(loc_box["six_face_residual_over_input_net"]),
            native_straight_ratio_db=f(n["straight_box_g024_located"]["output_input_db"]))
    source_plane={name:case["source_plane_localization"] for name,case in diag["cases"].items()
                  if "source_plane_localization" in case}
    verify=dict(task="G",status="finished",scientific_status="absolute_guided_uncalibrated",
                calibrated_absolute=False,v2_admitted_rows=0,H_started=False,I_started=False,
                checks=dict(conserved_sign_reduction=True,reference_gram_identity=True,
                            paired_ratio_recomputed=True,native_required_output_hashes=True),
                solver_processes=solver_processes,scheduler_pid=None,queue_lock_release_after_checkpoint=True,
                native_successful=len(valid),native_failed_attempts=failed,resources=resources,
                coverage=dict(calibration_rows=len(cal),gram_rows=len(gram),balance_rows=len(balances)),
                source_archive_sha256=history,solver_sha256=q.sha(q.EXE),
                cases={n:dict(source=pa.relative_to(ROOT).as_posix(),
                              result_sha256=q.sha(pa/"result.json"),
                              returncode=res["native_returncode"],seconds=res["seconds"])
                       for n,(pa,meta,res) in valid.items()},
                absolute_through_gate_db=.005,
                weak_signal_example=dict(target_db=-80,power_ratio=1e-8,
                    max_combined_absolute_error=2e-9,max_blank_or_closure_ratio=1e-9,
                    interpretation="prospective test gates; no strict upper bound inferred"),
                phase4_historical_pair_guided_il_db=.029621991179424864,
                observed_error_budget=budget,source_plane_localization=source_plane)
    case_rows=[]
    for name,x in n.items():
        a=field.get((name,"0"),{})
        y=overlap.get((name,"out6"),{})
        left=overlap.get((name,"in6"),{})
        fwd=f(y["projected_fwd_6"])/f(left["projected_fwd_6"]) if y else None
        reflection=f(y["projected_back_6"])/f(left["projected_fwd_6"]) if y else None
        case_rows.append(f"| {name} | {format_number(x['flux_in'])} | {format_number(x['flux_out'])} | "
                         f"{format_number(x['output_input_db'])} | {format_number(a.get('output_input_db'))} | "
                         f"{format_number(fwd)} | {format_number(reflection)} |")
    box_rows=[]
    for x in balances:
        box_rows.append(f"| {x['case']} | {format_number(x['six_face_residual_over_input_net'])} | "
                        f"{format_number(x['early_residual_over_input_net'])} | "
                        f"{format_number(x['native_volume_minus_faces_over_input'])} | "
                        f"{format_number(x['behind_source_plane_net'])} |")
    cases_pairs=[]
    for name,x in p.items():
        earlier=r.db(f(x["prior_window_ratio"]))
        cases_pairs.append(f"| {name} | {x['reference']} | {format_number(-f(x['output_input_db']))} | "
                           f"{format_number(-earlier)} |")
    source=next((x for x in cal if x["kind"]=="native_source_scaling_control"),None)
    half=diag["cases"].get("straight_g024_half",{}).get("full_domain_comparison",{})
    rotation=diag["cases"].get("straight_g024",{}).get("rotation_180_component_relative_errors",{})
    mp=""
    if "straight_g024_mpi" in valid:
        s0=valid["straight_g024"][2]["seconds"]
        s8=valid["straight_g024_mpi"][2]["seconds"]
        pa=valid["straight_g024_mpi"][0]
        log=(pa/"log.txt").read_text()
        ranks=sum(1 for line in log.splitlines() if line.startswith("Rank "))
        mp=(f"0.24 μm 同一设计的单进程与 MPI 申请 8 rank 端到端时间分别为 {s0:.2f} s 和 {s8:.2f} s。"
            f"MPI 启动器附加了 fdtd_usefloat=1。单进程精度设置未经等同性核查，故未计算加速倍数。原生日志记录 {ranks} 条 rank 分配。")
        if "straight_g024_mpi" in n:
            mp+=f"两者直通比绝对差为 {abs(f(n['straight_g024_mpi']['output_input_ratio'])-f(n['straight_g024']['output_input_ratio'])):.6g}。"
    elif any(e["job"]=="straight_g024_mpi" for e in events):
        mp="MPI 申请 8 rank 未取得通过输入／输出校验的可比结果，失败详情见验证汇总。"
    loc="两组全局与局部源位置控制均以原生 z=−11.6 μm 外向探针报告。"
    if source_plane:
        loc+=" ".join(f"{name} 请求 z={row['requested_z_um']} μm，探针净通量 {row['probe_outward_net']:.6g}。"
                      for name,row in source_plane.items())
    if "WGMODE_0_vs_1_same_file_hashes" in budget:
        agrees=sum(budget["WGMODE_0_vs_1_same_file_hashes"].values())
        mode=f"WGMODE 0 和 1 的三个配对输出中 {agrees} 个字节级一致。该内置参数变化不构成独立的模式激励证据。"
    else:
        mode=""
    for name,val in budget.get("file_mode_index_2_fund_fractions",{}).items():
        mode+=f" {name} 的输入面基模双态／六模候选比为 {val:.9g}。"
    if "explicit_global_z_control" in budget:
        control=budget["explicit_global_z_control"]
        loc+=(f" 0.24 μm、cT=155 μm 的全局显式源位置对照，源后面净通量 "
              f"{control['probe_outward_net']:.6g}，盒残差比 {control['signed_closure_residual_ratio']:.6g}。")
    template=(ROOT/"report_template.md").read_text(encoding="utf-8-sig")
    art={
        "RUN_COUNT":str(len(valid)),"FAILED_COUNT":str(len(failed)),
        "SOURCE_RATIO":format_number(source["output_input_ratio"] if source else None),
        "OVERLAP_RATIO":format_number(source["overlap_power_scale"] if source else None),
        "FULL_HALF_NATIVE":format_number(half.get("native_flux_ratio_full_over_half")),
        "FULL_HALF_DERIVED":format_number(half.get("poynting_export_full_over_reconstructed_half")),
        "FULL_HALF_L2":format_number(half.get("relative_complex_l2")),
        "ROT_GLOBAL":format_number(rotation.get("global_basis_assuming_x_coordinate_flip")),
        "ROT_LOCAL":format_number(rotation.get("local_vector_basis_assuming_x_coordinate_flip")),
        "PORT_ROWS":"\n".join(case_rows),"BOX_ROWS":"\n".join(box_rows),"PAIR_ROWS":"\n".join(cases_pairs),
        "SOURCE_LOCATION":loc,"MODE_RESULT":mode,
        "NATIVE_GRID_DELTA":format_number(budget["native_grid_delta_db"]),
        "NATIVE_STOP_DELTA":format_number(budget["native_stop_delta_db"]),
        "NATIVE_WINDOW_DELTA":format_number(budget["native_adjacent_window_delta_db"]),
        "NATIVE_DISTANCE_DELTA":format_number(budget["native_port_distance_delta_db"]),
        "NATIVE_APERTURE_DELTA":format_number(budget["native_aperture_span_db"]),
        "DFT_PHASE_SPAN":format_number(budget["dft_h_phase_trial_span_db"]),
        "DFT_QUADRATURE_DELTA":format_number(budget["dft_quadrature_delta_db"]),
        "CLOSURE_MAX":format_number(budget["closed_residual_max_abs_ratio"]),
        "MAX_COND":format_number(max(f(x["gram_cond"]) for x in gram)),
        "MAX_OFFDIAG":format_number(max(f(x["gram_offdiag_max"]) for x in gram)),
        "MAX_ORTHO_ERR":format_number(max(f(x["gram_orthogonalized_identity_error"]) for x in gram)),
        "SAMPLES":str(resources["sample_count"]),"CPU_MEAN":format_number(resources["mean_cpu_percent"],".2f"),
        "CPU_MAX":format_number(resources["max_cpu_percent"],".2f"),
        "MIN_MEM":format_number(resources["min_available_gib"],".2f"),
        "PEAK_RSS":format_number(resources["peak_sampled_rss_mib"],".2f"),"MPI_RESULT":mp,
    }
    for key,value in art.items():
        template=template.replace(f"@@{key}@@",value)
    assert "@@" not in template
    (ROOT/FILES[0]).write_text(template,encoding="utf-8")
    verify["artifacts"]={k:dict(bytes=(ROOT/k).stat().st_size,sha256=q.sha(ROOT/k)) for k in FILES}
    q.save(ROOT/"G_verification.json",verify)
    state=json.loads((PHASE/"checkpoint.json").read_text(encoding="utf-8"))
    state["task_G"]=dict(status="finished",step="G_verified",updated_utc=q.now(),
                         scheduler_pid=None,solver_processes=[],H_started=False,I_started=False,
                         scientific_status=verify["scientific_status"],v2_admitted_rows=0,
                         native_successful=len(valid),native_failed_attempts=failed,resources=resources,
                         verification=f"{ROOT.name}/G_verification.json",
                         verification_sha256=q.sha(ROOT/"G_verification.json"))
    q.save(PHASE/"checkpoint.json",state)
    q.save(ROOT/"native_queue_summary.json",state["task_G"])
    return verify


def main():
    with (PHASE/".phase5_queue.lock").open("r+b") as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        try:
            if q.processes():
                raise RuntimeError("Solver still active")
            result=checked_build()
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)
    print(json.dumps({k:result[k] for k in ("status","native_successful","coverage","resources")},indent=2))


if __name__=="__main__":
    main()

