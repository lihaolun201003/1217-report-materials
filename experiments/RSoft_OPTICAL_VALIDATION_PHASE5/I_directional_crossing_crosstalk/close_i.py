"""Publish I evidence, status, and reproducible continuation inputs without updating v2."""
import json
import math
import msvcrt
from pathlib import Path

import psutil

import reduce_i as r
from queue_i import CROSS, PHASE, PORTS, ROOT, g

OUTPUT = ROOT/"crossing_crosstalk_final_v2.csv"


def variation_rows(rows):
    lookup={(x["case"], x["output_port"], x["observable"]):x for x in rows}
    for (case,port,scope),a in lookup.items():
        if not case.startswith("orth_P1_crossing_"):
            continue
        base=lookup["orth_P1",port,scope]
        yield dict(source_port="P1",output_port=port,observable=scope,
            perturbation=case.removeprefix("orth_P1_crossing_"),
            reference_cross=base["linear_diagnostic_cross"],variant_cross=a["linear_diagnostic_cross"],
            reference_blank=base["linear_blank"],variant_blank=a["linear_blank"],
            absolute_pair_change=abs(float(a["linear_diagnostic_cross"])-float(base["linear_diagnostic_cross"])),
            absolute_blank_change=abs(float(a["linear_blank"])-float(base["linear_blank"])),
            baseline_pair=base["crossing_source"],
            variant_pair=a["crossing_source"],variant_blank_source=a["blank_source"],
            calibrated_absolute=False)


def native_controls():
    raw=r.read(ROOT/"native_port_observables.csv")
    rows={(x["case"],x["port"]):x for x in raw}
    power4=[]
    for p in PORTS:
        u=rows["cal_P1_raw_baseline",p]
        v=rows["cal_P1_power4",p]
        power4.append(dict(port=p,raw_1=float(u["net_tail"]),raw_4=float(v["net_tail"]),
                           raw_4_to_1=float(v["net_tail"])/float(u["net_tail"]),
                           adapted_ratio_error=abs(float(v["net_tail"])/float(u["net_tail"])-4)))
    runs={n:(p,c,o) for n,p,c,o in r.records()}
    control=runs["cal_P1"][2]["sha256"]
    high=runs["cal_P1_mode2"][2]["sha256"]
    shared=[k for k in control if k=="out.tmn" or (k.startswith("out_m") and k.endswith(".dat"))]
    fallback={}
    if ("fileglobal_m0_blank","P2") in rows and ("fileglobal_m2_blank","P2") in rows:
        for n in (0,2):
            found=rows[f"fileglobal_m{n}_blank","P2"]
            f,guided=(float(found[k]) for k in ("projected_fund_pair","projected_fwd_6"))
            coeff=json.loads(found["coefficients_ri"])[:6]
            amps=[x*x+y*y for x,y in coeff]
            fallback[n]=dict(fund_pair_fraction=f/guided if guided>0 else None,
                requested_mode_ri=coeff[n],mode2_fit_fraction=amps[2]/sum(amps) if sum(amps)>0 else None,
                source=found["case_path"])
    return dict(input_power_absolute=False,raw_control_4_over_1=power4,global_file_launch_diagnostic=fallback,
          attempted_native_higher_mode=2,baseline_higher_mode_matching_outputs=sum(high.get(k)==control[k] for k in shared),
          baseline_higher_mode_compared_outputs=len(shared),
          higher_mode_verified=False)


def scalar_bpm_summary(diag):
    grouped={}
    for row in diag:
        if row["port"]=="P3":
            grouped.setdefault((int(row["requested_mode"]),row["mode_scope"]),[]).append(row)
    out=[]
    for (mode,scope),items in sorted(grouped.items()):
        base=next((x for x in items if x["configuration"]=="fine"),None)
        if base is None:
            base=next((x for x in items if x["configuration"]=="base"),items[0])
        values={x["configuration"]:float(x["ratio"]) for x in items}
        backgrounds={x["configuration"]:float(x["blank_ratio"]) for x in items}
        signal=float(base["ratio"])
        deviations={config:abs(value-signal) for config,value in values.items()}
        spread=max(deviations.values())
        snr=all(x["resolvable_in_pair"]=="True" for x in items)
        # A case's launch and reference remain estimates until a transverse rotated known-mode
        # power-transfer check and the requested physics scope are demonstrated.
        out.append(dict(mode=mode,scope=scope,source_port="P1",output_port="P3",
               evidence_grade="B" if snr else "D",best_case=base["case"],
               diagnostic_linear=signal,diagnostic_db=base["relative_db"],
               background_linear=max(backgrounds.values()),configurations=values,
               configuration_backgrounds=backgrounds,observed_absolute_spread=spread,
               max_minus_min_db=(10*math.log10(max(values.values())/min(values.values()))
                                  if min(values.values())>0 else None),
               resolved_all_configurations=snr,reference_case=base["blank_case_path"],
               source=base["case_path"],admitted=False))
    return out


def table_rows(frozen,relative,scalars,variations,mode2_identified):
    existing={(round(float(x["angle_deg"]),6),x["direction"],x["mode_scope"]):x for x in frozen}
    angles={float(x["angle_deg"]) for x in frozen}
    angles.update((64.32071138054314,48.721308679441734,10.475313843229419,63.25631604959698))
    roles={"P1":"main_forward","P2":"main_reverse","P3":"branch_reverse","P4":"branch_forward"}
    diag_key={(round(float(x["angle_deg"]),6),x["source_port"],x["output_port"],x["observable"]):x
              for x in relative if x["case"] in {"orth_P1","orth_P2","orth_P3","orth_P4"}
              or (x["case"].startswith("oblique_") and x["case"].endswith("_crossing"))}
    higher={(x["output_port"],x["observable"]):x for x in relative if x["case"]=="fileglobal_m2_crossing"}
    for angle in sorted(angles):
        key_angle=round(angle,6)
        for source in PORTS:
            for target in CROSS[source]:
                for imode in ("fundamental_Ey_nominal","higher_order_requested"):
                    for scope,fit_scope,legacy_scope in (
                        ("fundamental_pair","fund_pair","fund"),("all_six_vector","guided_vector_six","guided")):
                        prior=existing.get((key_angle,target,legacy_scope),{}) if source=="P1" and imode.startswith("fundamental") else {}
                        is_fund=imode.startswith("fundamental")
                        is_higher_probe=(not is_fund and angle==90. and source=="P1" and mode2_identified)
                        if is_higher_probe:
                            diag=higher.get((target,fit_scope),{})
                            net=higher.get((target,"signed_net_window"),{}) if diag else {}
                        else:
                            diag=diag_key.get((key_angle,source,target,fit_scope),{}) if is_fund else {}
                            net=diag_key.get((key_angle,source,target,"signed_net_window"),{}) if diag else {}
                        var=[float(x["absolute_pair_change"]) for x in variations if x["observable"]==fit_scope
                             and x["output_port"]==target and source=="P1" and angle==90. and is_fund]
                        why="same-source direction sign verified on orthogonal controls; absolute mode split uncalibrated"
                        if is_higher_probe and diag:
                            why="global FemSIM mode 2 source identified by matched P2 projection; diagnostic scale"
                        if angle!=90. and diag:
                            why="oblique port monitor diagnostic; same-deck blank; absolute mode split uncalibrated"
                        if not diag:
                            why=("mode excitation and absolute normalization gates were not both verified"
                                 if angle==90. and source=="P1" and imode=="higher_order_requested"
                                 else "no direction-calibrated native modal pair for this geometry, excitation and detector")
                        yield dict(angle_deg=angle,geometry="coplanar_line_line",source_port=source,
                            excitation_direction=roles[source],input_mode=imode,output_port=target,
                            femsim_launch_index=2 if is_higher_probe and diag else None,
                            output_direction="outward",mode_scope=scope,
                            absolute_crosstalk_db=None,linear_coupled_power=None,
                            background_linear_calibrated=None,conditional_resolution_db_calibrated=None,
                            uncertainty_abs_linear=None,convergence="not_accepted" if diag else "unavailable",
                            evidence_grade="D" if diag else "E",database_eligible=False,
                            diagnostic_projected_ratio=diag.get("linear_diagnostic_cross"),
                            diagnostic_projected_blank=diag.get("linear_blank"),
                            diagnostic_config_max_abs_difference=max(var) if var else None,
                            diagnostic_net_resolution_db=(10*math.log10(float(net["diagnostic_line_linear"]))
                                if net and float(net["diagnostic_line_linear"])>0 else None),
                            diagnostic_net_line_scope="signed net window only, not modal or upper bound" if net else None,
                            data_source=diag.get("crossing_source"),blank_source=diag.get("blank_source"),
                            frozen_v1_grade=prior.get("precision_state"),frozen_v1_db=prior.get("value_db"),
                            frozen_v1_source=prior.get("source"),reason=why)
    # Keep BeamPROP's scalar convention explicit and do not merge it into the six-vector table.
    for x in scalars:
        yield dict(angle_deg=10.475313843229419,geometry="coplanar_line_line",source_port="P1",
            excitation_direction="main_forward",input_mode="scalar_mode_"+str(x["mode"]),output_port="P3",
            output_direction="outward",mode_scope=x["scope"],absolute_crosstalk_db=None,linear_coupled_power=None,
            background_linear_calibrated=None,conditional_resolution_db_calibrated=None,uncertainty_abs_linear=None,
            convergence="scalar_candidate",evidence_grade=x["evidence_grade"],database_eligible=False,
            relative_scalar_crosstalk_db=x["diagnostic_db"],relative_scalar_coupled_power=x["diagnostic_linear"],
            relative_scalar_background=x["background_linear"],
            relative_scalar_background_line_db=10*math.log10(10*x["background_linear"]) if x["background_linear"]>0 else None,
            relative_scalar_config_max_abs_difference=x["observed_absolute_spread"],
            data_source=x["source"],blank_source=x["reference_case"],
            reason="scalar forward reference only, local tangent geometry; separate detector calibration and true geometry outstanding")



def render_report(summary,scalars,var):
    def md(head, rows):
        lines=[head,["---"]*len(head),*rows]
        return "\n".join("| "+" | ".join(map(str,row))+" |" for row in lines)

    calibration=[]
    for x in r.read(ROOT/"directional_calibration.csv"):
        if x["group"]=="cal":
            calibration.append([x["source_port"]+" → "+x["through_port"],
                "通过" if x["sign_mapping_pass"]=="True" else "失败",
                "%.5f"%float(x["through_to_input_db"]),
                "%.4g"%float(x["strongest_nominal_blank_net_ratio"]),
                "%.4g"%float(x["through_wrong_direction_fit_ratio"])])
    rel=r.read(ROOT/"fullwave_relative_diagnostics.csv")
    best={(x["output_port"],x["observable"]):x for x in rel if x["case"]=="orth_P1"}
    orth=[]
    for port in ("P3","P4"):
        f=best[port,"fund_pair"]
        a=best[port,"guided_vector_six"]
        orth.append([port,*["%.4g"%float(v) for v in (f["linear_diagnostic_cross"],
            f["linear_blank"],a["linear_diagnostic_cross"],a["linear_blank"])]])
    power=summary["raw_calibration"]
    values=[x["raw_4_to_1"] for x in power["raw_control_4_over_1"]]
    spread=max((float(x["absolute_pair_change"]) for x in var if x["observable"]=="fund_pair"),default=None)
    trials=[summary[f"light_worker_trial_{j}"].get("concurrency_peak",0) for j in (1,2)]
    entries={
        "calibration":md(["激励→直通","净通量符号","直通／入射代理 dB","空白支路最大净通量比例","直通反向／正向六模拟合"],calibration),
        "orth":md(["90° P1 输出","基模对拟合比","基模对空白","六模拟合比","六模空白"],orth),
        "scaling":f"{min(values):.7f}–{max(values):.7f}",
        "mode_matches":f"{power['baseline_higher_mode_matching_outputs']}／{power['baseline_higher_mode_compared_outputs']}",
        "fund_spread":f"{spread:.4g}" if spread is not None else "缺测",
        "mode_fallback": ("。显式全局模式文件对照的 P2 基模对占比分别为 "+", ".join(
              f"{item['fund_pair_fraction']:.4g}" for item in power["global_file_launch_diagnostic"].values()))
              if power["global_file_launch_diagnostic"] else "",
        "scalar_input_checks":f"BeamPROP 输入模态组合验证通过 {summary['scalar_mode_checks']['verified']} 个，"
            f"另有 {summary['scalar_mode_checks']['withheld']} 个保留原始结果。"
            f"显式全局高阶模恢复通过 {summary['scalar_mode_checks']['restored_higher_verified']} 个输入检查。",
        "scalars":md(["输入模","接收范围","前向相对 dB","最大背景","配置变化 dB","等级"],
             [[x["mode"],x["scope"],x["diagnostic_db"],f"{x['background_linear']:.4g}",
               f"{x['max_minus_min_db']:.4g}" if x["max_minus_min_db"] is not None else "缺测",
               x["evidence_grade"]] for x in scalars]) if scalars else "未取得可用的标量配对结果。",
        "resources":
          f"核验 {summary['native_verified']} 个原生算例。原生并发峰值 {summary['native_peak_concurrency']}，"
          f"FullWAVE 峰值 {summary['peak_fullwave_same_second']}。整机 CPU 平均 {summary['native_cpu_mean']:.2f}%，"
          f"峰值 {summary['native_cpu_max']:.2f}%。最低可用内存 {summary['min_memory_gib']:.2f} GiB，"
          f"样本中的过程工作集峰值 {summary['max_native_rss_mib']:.1f} MiB。"
          f"FullWAVE 样本平均 {summary['solver_cpu']['FullWAVE']['cpu_mean']:.2f}%，"
          f"BeamPROP 样本平均 {summary['solver_cpu']['BeamPROP']['cpu_mean']:.2f}%。"
          f"后处理的 1／2 工作线程试跑峰值分别为 {trials[0]}／{trials[1]}，输出已交叉核对。"
          "退出复核取得共用队列锁，查验光学求解器与 I 调度进程均已退出。"
    }
    text=(ROOT/"report_template.md").read_text(encoding="utf-8-sig")
    for key,value in entries.items():
        text=text.replace("{{"+key+"}}",value)
    assert "{{" not in text
    dst=ROOT/"DIRECTIONAL_CROSSING_CROSSTALK_REPORT.md"
    tmp=dst.with_suffix(".tmp")
    tmp.write_text(text,encoding="utf-8")
    tmp.replace(dst)


def main():
    summary=r.load(ROOT/"postprocess_verification.json")
    native=r.load(ROOT/"native_queue_summary.json")
    assert native["status"]=="batch_exited" and native["scheduler_pid"] is None
    assert not g.processes()
    assert native["native_cases"]==summary["native_cases"], "Run reducer again after native exit"
    # Validate source and derived schema with explicit blanks and replay Release counts.
    rel=r.read(ROOT/"fullwave_relative_diagnostics.csv")
    var=list(variation_rows(rel))
    r.write("fullwave_convergence_diagnostics.csv",var)
    bp=ROOT/"beamprop_forward_diagnostics.csv"
    scalars=scalar_bpm_summary(r.read(bp)) if bp.exists() else []
    r.save(ROOT/"beamprop_summary.json",scalars)
    frozen=r.read(r.SOURCES["frozen_xt"])
    calibration=native_controls()
    mode_check=calibration["global_file_launch_diagnostic"].get(2,{})
    mode2_identified=(mode_check.get("mode2_fit_fraction") or 0)>=.99
    calibration["mode2_identified_in_relative_through_projection"]=mode2_identified
    table=list(table_rows(frozen,rel,scalars,var,mode2_identified))
    assert len({(x["angle_deg"],x["source_port"],x["output_port"],x["input_mode"],x["mode_scope"]) for x in table})==len(table)
    assert all(x["evidence_grade"] in {"B","D","E"} and not x["database_eligible"] and
           x["absolute_crosstalk_db"] is None and x["linear_coupled_power"] is None for x in table)
    r.write(OUTPUT.name,table)
    replay=r.read(OUTPUT)
    assert len(replay)==len(table) and all(not x["absolute_crosstalk_db"] and not x["linear_coupled_power"]
         and not x["uncertainty_abs_linear"] and x["database_eligible"]=="False" for x in replay)
    assert len(frozen)==84 and all(any((y["frozen_v1_source"]==x["source"] and
          y["frozen_v1_grade"]==x["precision_state"] and float(y["angle_deg"])==float(x["angle_deg"])
          and y["output_port"]==x["direction"] and
          y["mode_scope"]==("fundamental_pair" if x["mode_scope"]=="fund" else "all_six_vector")) for y in replay) for x in frozen)
    resources=r.read(ROOT/"native_resource_usage.csv")
    mode_checks=r.read(ROOT/"beamprop_input_mode_checks.csv")
    inputs=dict(verified=sum(x["input_verified"]=="True" for x in mode_checks),
        withheld=sum(x["input_verified"]!="True" for x in mode_checks),
        local_higher_min_mode_fraction=min((float(x["requested_mode_ratio"]) for x in mode_checks
                                           if x["case"].startswith("bpm_m1_")),default=None),
        restored_higher_verified=sum(x["input_verified"]=="True" for x in mode_checks
                                     if x["case"].startswith("bpm_m1g_")))
    intervals={}
    for row in resources:
        intervals.setdefault(row["utc"],set()).add(row["pid"])
    peak=max((len(pids) for pids in intervals.values()),default=0)
    cpu_by_second={}
    for tick in resources:
        cpu_by_second.setdefault(tick["utc"],[]).append(float(tick["cpu_percent"]))
    cpu_time_mean=sum(sum(v)/len(v) for v in cpu_by_second.values())/len(cpu_by_second)
    solver_cpu={"BeamPROP":{}, "FullWAVE":{}}
    for tick in resources:
        solver="BeamPROP" if tick["case"].startswith("bpm_") else "FullWAVE"
        solver_cpu[solver].setdefault(tick["utc"],[]).append(float(tick["cpu_percent"]))
    solver_stats={name:dict(sampled_seconds=len(ticks),
        cpu_mean=sum(sum(v)/len(v) for v in ticks.values())/len(ticks),
        cpu_peak=max(max(v) for v in ticks.values())) for name,ticks in solver_cpu.items() if ticks}
    fw_ids={row["pid"] for row in resources if not row["case"].startswith("bpm_")}
    max_fw=max((len(pids&fw_ids) for pids in intervals.values()),default=0)
    assert max_fw==1
    live_schedulers=[]
    for proc in psutil.process_iter(["pid","cmdline"]):
        args=proc.info["cmdline"] or []
        if any(Path(arg).name.lower()=="queue_i.py" for arg in args):
            live_schedulers.append(proc.info["pid"])
    assert not live_schedulers
    summary.update(peak_native_same_second=peak,peak_fullwave_same_second=max_fw,
        native_peak_concurrency=peak,native_cpu_mean=cpu_time_mean,native_distinct_sample_seconds=len(cpu_by_second),
        observed_schedule_case_states=native["native_cases"],
        raw_calibration=calibration,scalar_mode_checks=inputs,solver_cpu=solver_stats,table_rows=len(table),
        evidence_counts={code:sum(x["evidence_grade"]==code for x in table) for code in ("B","D","E")},
        v2_admitted_rows=0,coverage=r.load(ROOT/"g4_coverage_vs_frozen.json"),J_started=False,
        exit_verified=dict(scheduler_pids=live_schedulers,solver_processes=g.processes(),
                           lock_acquired_after_exit=True))
    handoff=dict(from_stage="I",target_stage="J",target_stage_started=False,
        scope="use independently qualified P2 loss for its demonstrated geometry; unresolved directional XT stays nullable",
        eligible_new_directional_rows=0,conditional_background_is_strict_upper_bound=False,
        data={"table":OUTPUT.name,"fullwave_relative":"fullwave_relative_diagnostics.csv",
              "sensitivity":"fullwave_convergence_diagnostics.csv","board_port_mapping":"board_port_mapping.csv",
              "coverage":"g4_coverage_vs_frozen.json","scalar_forward":"beamprop_forward_diagnostics.csv"},
        current_calibration=dict(geometric_direction_sign="orthogonal four straight controls passed",
            absolute_fund_and_guided="failed",verified_higher_fullwave_mode=False,
            relative_mode2_probe_identified=mode2_identified,
            reciprocity_admitted_pairs=0),
        board_priority=[
            dict(event_id=138,angle=64.32071138054314,frequency=242,structure="line_arc"),
            dict(event_id=857,angle=48.721308679441734,frequency=164,structure="arc_arc"),
            dict(event_id=610,angle=90,frequency=136,structure="line_line",priority="four-port alignment"),
            dict(event_id=535,angle=10.475313843229419,frequency=35,structure="line_arc",frozen_branch="P4"),
            dict(event_id=662,angle=10.475313843229419,frequency=35,structure="line_arc",frozen_branch="P3"),
            dict(event_id=581,angle=5.153763467155517,frequency=1,structure="arc_arc",priority="inherited actual comparator")],
        rerun=[
            "Use downstream/upstream launch monitors with explicit global source coordinates and export staggered tangential E/H time series on common planes. Demonstrate zero-loss matched-line power within 0.005 dB and outgoing projection leakage within the target floor for each of 4 launch ports.",
            "Use the original FemSIM six unit-power fields and validate independent mode injection on all reference planes. Save two-port modal coefficients, decay/steady windows, and compare complex reciprocal swaps on the same de-embedded planes before pooling.",
            "At each configuration record same-source same-plane air, no-crossing, and weak-background controls. Separate PML, domain, aperture, grid, time step, window and source-to-port distance refinement. For -80 dB require uncertainty <=2e-9 and blank/closure each <=1e-9.",
            "Prioritize true geometry only after source and detector gates. Propagate the signed chainage mapping and keep both branch directions distinct. Do not admit a tangent surrogate as actual-event coverage."
        ],
        upstream_H_handoff_hash=r.digest(r.SOURCES["H_handoff"]),has_commit=False)
    with (PHASE/".phase5_queue.lock").open("r+b") as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        try:
            render_report(summary,scalars,var)
            r.save(ROOT/"J_HANDOFF.json",handoff)
            summary["delivery_sha256"]={p.name:r.digest(p) for p in (list(ROOT.glob("*.csv"))+
                  [ROOT/"J_HANDOFF.json",ROOT/"g4_coverage_vs_frozen.json",ROOT/"queue_i.py",ROOT/"reduce_i.py",
                   ROOT/"close_i.py",ROOT/"DIRECTIONAL_CROSSING_CROSSTALK_REPORT.md"])}
            r.save(ROOT/"I_verification.json",summary)
            state=r.load(PHASE/"checkpoint.json")
            if state["task_I"].get("status")!="finished":
                g.append(PHASE/"execution_index.csv",(g.now(),"I","I_close","verified","", "",
                        "directional physical release withheld; see I_verification.json"))
            state["task_I"].update(status="finished",scientific_status="directional_absolute_uncalibrated",
                 scheduler_pid=None,solver_processes=[],J_started=False,v2_admitted_rows=0,
                 native_peak_concurrency=peak,verification=r.from_repo(ROOT/"I_verification.json"),
                 handoff=r.from_repo(ROOT/"J_HANDOFF.json"))
            r.save(PHASE/"checkpoint.json",state)
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)
    print(json.dumps({"table":len(table),"evidence":summary["evidence_counts"],"native":summary["native_verified"],
         "peak":peak,"no_solver_processes":True,"database_rows":0},indent=2))


if __name__=="__main__":
    main()

