"""Verify H independently and close H after the queue exits."""
import json
import math
import msvcrt
from functools import lru_cache

from reduce_h import H, P, E, digest, load, read, save, source, write
from queue_h import now, processes
from queue_g import save as save_path

HEAD = "922eb87d3aa174afe2ff72b4132c88d77dbf3cf3"


@lru_cache(maxsize=16)
def trace(path, fullwave):
    lines=path.read_text(encoding="ascii").splitlines()
    rows=tuple(tuple(map(float,s.split())) for s in lines[3 if fullwave else 5:] if s.strip())
    if fullwave:
        ids=[int(v) for v in lines[2].split(":",1)[1].split()]
        masks=[int(v) for v in lines[1].split(":",1)[1].split()]
        return rows,dict(zip(ids,enumerate(masks,1)))
    return rows,{}


def integrate(run, monitor, lo, hi):
    rows,ids=trace(run/"out.tmn",True)
    j,mask=ids[monitor]
    def power(v):
        return math.copysign(v*v,v) if mask==128 else v*v
    terms=[]
    for left,right in zip(rows,rows[1:]):
        x,y=left[0],right[0]
        l,r=max(x,lo),min(y,hi)
        if l<r:
            p,q=power(left[j]),power(right[j])
            terms.append((r-l)*(p+(q-p)/(y-x)*((r+l)*.5-x)))
    return math.fsum(terms)/(hi-lo)


def independent_native(observations):
    channels=("cross_output_power","cross_input_power","straight_output_power","straight_input_power")
    out=[]
    for row in observations:
        pair,control=(E.parent/row[k] for k in ("pair","control"))
        if row["solver"]=="BeamPROP":
            p,_=trace(pair/"out.mon",False)
            c,_=trace(control/"out.mon",False)
            cols=(1,) if row["observable"]=="fund" else (1,3,4)
            vals=(math.fsum(p[-1][i] for i in cols),p[0][1],math.fsum(c[-1][i] for i in cols),c[0][1])
        else:
            lo,hi=(float(row[k]) for k in ("window_begin_ct_um","window_end_ct_um"))
            obs=row["observable"]
            vals=[]
            for run in (pair,control):
                ids=load(run/"case.json")["monitors"]
                vals.extend(integrate(run,ids[f"{obs}_{z}"],lo,hi) for z in (row["port_z_um"],-9))
        err=max(abs(a-float(row[k])) for a,k in zip(vals,channels))
        assert err<2e-12,(pair,row["observable"],err)
        out.append(dict(angle_deg=row["angle_deg"],solver=row["solver"],observable=row["observable"],
                        pair=row["pair"],control=row["control"],port_z_um=row["port_z_um"],
                        window_age=row["window_age"],max_abs_linear_power_delta=err,verified=True))
    return out


def off_grid(targets,obs,checks,geometry):
    out=[]
    for a,scheme in ((5.7021484596541,"variable_radius"),(48.50918314,"variable_radius"),
        (48.721308677,"G4"),(63.256316049597004,"G4"),(64.32071138054314,"G4")):
        event=next((v for v in geometry if v["scheme"]==scheme and
                    abs(float(v["representative_angle_deg"])-a)<1e-7),{})
        bp=a<10
        solver="BeamPROP" if bp else "FullWAVE"
        for scope in (("fund","guided") if bp else ("fund",)):
            candidates=[r for r in targets if r["mode_scope"]==scope and r["solver"]==solver
                        and (r["evidence_grade"]=="A" or not bp)]
            left=max((r for r in candidates if float(r["angle_deg"])<a),key=lambda r:float(r["angle_deg"]))
            right=min((r for r in candidates if float(r["angle_deg"])>a),key=lambda r:float(r["angle_deg"]))
            x,y=[float(r["angle_deg"]) for r in (left,right)]
            l,h=[float(r["excess_il_db"]) for r in (left,right)]
            prediction=l+(a-x)/(y-x)*(h-l)
            def standard(v):
                if abs(float(v["angle_deg"])-a)>1e-7 or v["solver"]!=solver:
                    return False
                if bp:
                    return (v["grid_um"],v["step_um"],v["pad_um"],v["pade_order"],v["observable"])==(
                        "0.125","0.35","24","2","fund" if scope=="fund" else "guided_scalar_three")
                return (v["series"],v["grid_um"],v["stop_time_um"],v["pml_um"],v["half"],v["dt_requested"],
                        v["observable"],v["port_z_um"],v["window_age"])==(
                        "fixed_step_global_source","0.27","190","2","True","0.081875","fund_overlap","11","0")
            q=next((r for r in obs if standard(r)),{})
            chk=next((r for r in checks if abs(float(r["angle_deg"])-a)<1e-7 and
                      r["mode_scope"]==scope and r["solver"]==solver),{})
            residual=float(q["excess_il_db"])-prediction if q.get("excess_il_db") else None
            out.append(dict(angle_deg=a,scope=scope,solver=solver,scheme=scheme,event_id=event.get("event_id"),
                actual_event_structure=event.get("structure"),simulated_structure="coplanar_line_line",
                left_angle_deg=x,right_angle_deg=y,interpolation_db=prediction,measured_excess_db=q.get("excess_il_db"),
                interpolation_residual_db=residual,numeric_gate=chk.get("full_h_numeric_gate"),
                uncertainty_db=chk.get("summed_factor_excursions_db") if chk.get("full_h_numeric_gate")=="True" else None,
                pair=q.get("pair"),
                control=q.get("control"),status="confirmed_discrete_sample" if bp and chk.get("full_h_numeric_gate")=="True"
                else "relative_diagnostic" if q else "missing"))
    return out


def report(v,targets,checks,offgrid):
    counts=v["release_counts"]
    host=v["resources"]
    n=v["successful_native_counts"]
    lines=[
        "# Phase 5 H · 交叉插入损耗全角度收敛","",
        f"21 个目标角共 42 条记录。继承 {counts.get('inherited_A',0)} 条 A 级，新增 {counts.get('eligible_new_A',0)} 条 A 级，保留 {counts.get('withheld',0)} 条 B 级历史工程数据。数据库写入 0 条。","",
        "## 口径与适用范围","",
        "模型为单个同层直线交点，7 × 7 μm 阶跃芯区、波长 1310 nm、折射率 1.5065/1.5000。BeamPROP 的斜臂写入宽度为 7/cos(θ)，物理法向宽 7 μm。交叉和等长直波导对照均采用无损材料，名义传播损耗 0.05 dB/cm 在板级单独计入。输入为主波导基模，P2 为直通输出。真实事件的曲率、相邻交点和跨层投影效应各有适用域。","",
        "原始插损为 −10 log10(Pout/Pin)。去嵌插损为 −10 log10[(Pout/Pin)cross/(Pout/Pin)straight]。BeamPROP 读主端口标量投影。基模取第一个投影，全导模取支持的三个横向标量模式功率和。两者使用同源 FemSIM 横向输入基底与 STBC 边界。传播长度 52/tan(θ) μm，横向 x 窗口为 ±(26 μm+边距)，y 窗口为 ±边距。原生 .fld 保留出口幅度和相位。全矢量六模绝对功率仍缺。","",
        "FullWAVE 的 z=−9 μm 参考面和 z=+9/+11 μm 输出面用同向 16 × 16 μm 监视器，配对采样采用相同末八周期窗。显式全局源位置请求 z=−13 μm。计算域 x=±16、全域 y=±10、z=±17 μm；半域保留 y≥0，y=0 为对称面。H 的 FullWAVE 保存 .tmn 和 .ptm，复数相位未在这些试算中输出。原生净通量按 sign(v)×v² 解码，默认发射模板与 Ey 文件模板分别以平方 overlap 记载。净通量、模态 overlap、输入归一化和只取输出功率的配对分别记录。源泄漏、辐射和反射可能改变读数。G 的无损直通 +0.0230 dB 超过 ±0.005 dB，且缺原始 Yee 坐标和时刻。FullWAVE 全导模历史值保留为相对代理，六模绝对值为 E。","",
        "## 新准入与收敛","",
        "BeamPROP 固定传播步长 0.35 μm、窗口边距 24 μm、Padé 2/2，在 0.25→0.175→0.125 μm 取两次网格变化。逐项变更在 0.175 μm 进行，传播步长 0.175 μm、边距 30 μm、Padé 3/3。最大样本差及相邻网格和单因素绝对变化之和均须 ≤0.005 dB，且不超过目标插损的 1/3。表内不确定度为样本内观测预算，统计置信区间和严格上界均缺。沿用历史 A 的既有值、观察灵敏度和适用条件。","",
        "| 角度 | 口径 | 去嵌插损 dB | 观测不确定度 dB |","|---:|---|---:|---:|"]
    for r in targets:
        if r["release_admission"]=="eligible_new_A":
            scope="基模" if r["mode_scope"]=="fund" else "三横向标量导模"
            lines.append(f"| {float(r['angle_deg']):g}° | {scope} | {float(r['excess_il_db']):.8f} | {float(r['uncertainty_db']):.8f} |")
    lines+=["","FullWAVE 先保留自动步长和 pathway 内源位置试算。自动步长随网格改变，共同设置下的三空间网格试验采用显式全局源及固定 cΔt=0.081875 μm。代表角进一步检查 cΔt=0.0655 μm、终止 cT=190/240 μm、PML 2/3 μm、全域/半域、相邻八周期窗、端口和模板变化。固定时间序列据 NT、停止时间及配对时间轴核对。历史两档网格的物理时间步长仍保留未核验状态。","",
        "| 代表角 | 固定空间网格 μm | 粗至中 dB | 中至细 dB | 最大单项变化 dB | 判定 |","|---:|---|---:|---:|---:|---|"]
    fmt=lambda r,key:(f"{float(r[key]):.6g}" if r.get(key) else "缺")
    for r in checks:
        a=float(r["angle_deg"])
        if r["solver"]=="FullWAVE" and round(a,6) in (64.320711,90):
            lines.append(f"| {a:.8g}° | {r['fixed_spatial_levels']} | {fmt(r,'adjacent_coarse_to_mid_db')} | {fmt(r,'adjacent_mid_to_fine_db')} | {fmt(r,'observed_envelope_db')} | {'通过' if r['full_h_numeric_gate']=='True' else '待核验'} |")
    lines+=["","0.32 μm 的输入读数偏弱。输入监视器最低读数须达历史 0.01 门槛。FullWAVE 的相邻网格、端口和模板有明显变化，CSV 单列新相对读数和历史 B 候选。凡仅单个网格，或固定网格和单因素未共同验收，均不准入。35° 与 40° 的三网格 BeamPROP 属历史前向诊断范围。两角的 FullWAVE −9 μm 平面仍与交叉臂相邻，按 7 μm 法向截面估算，两芯在该横切平面仍局部重叠。相同孔径内的读数仅作诊断。仅有插值的历史记录在原始功率、原始插损和配对参考字段保留空值。","",
        "## 来自真实布线的角度","",
        "按 A 的同层 crossing 记录计数，G4 有 1,283 个同层交点，其中 64.320711° 242 个、48.721309° 164 个、90° 136 个、63.256316° 114 个。可变半径方案中 48.509183° 有 153 个。5.153763° 为 G4 浅角代表事件 581，5.702148° 为可变半径方案浅角事件 406。独立补样采用对应角度的同层直线模型；实际事件几何保留在索引。A 的同层枚举未见 <5°，跨层投影存在 <5°。授权原始资料中的 1°–4° BeamPROP 记录是早期试算，缺三网格及法向宽度核验。不得使用本表外推到 5° 以下。",""]
    for r in offgrid:
        if r["interpolation_residual_db"] is not None:
            scope="基模" if r["scope"]=="fund" else "三横向标量导模"
            state="离散点已通过数值验收" if r["status"]=="confirmed_discrete_sample" else "相对诊断"
            uncertainty=f"，不确定度 {float(r['uncertainty_db']):.6g} dB" if r["uncertainty_db"] else ""
            lines.append(f"- {r['angle_deg']:.8g}° {r['solver']} {scope}独立样本为 {float(r['measured_excess_db']):.6g} dB{uncertainty}。与同求解器邻点插值相差 {r['interpolation_residual_db']:+.6g} dB。{state}。")
    lines+=["","## 复核和交接","",
        f"本地及 GitHub 主分支为 {HEAD}。独立脚本逐列重读原生轨迹，并对 FullWAVE 以分段线性积分复核。历史 42 条按原曲线口径和端点复算。继承的六个粗网格原生设计的求解器、参数、模式源和输入哈希一致。","",
        f"最终计划的 {v['latest_plan_logical_cases']} 个逻辑算例中，有 {v['latest_plan_verified_cases']} 个拥有有效原生输出或同设计缓存。缺口和原因逐例保留于验证汇总。","",
        f"有效原生尝试为 BeamPROP {n.get('bpm',0)} 和 FullWAVE {n.get('fw',0)}。并发峰值 {host['peak_dispatched']}，重 FullWAVE 上限 1，另由轻 BeamPROP 补位。按整机采样，CPU 平均 {host['mean_cpu_percent']:.2f}%，峰值 {host['max_cpu_percent']:.2f}%，可用内存最低 {host['min_available_gib']:.2f} GiB，磁盘可用最低 {host['min_disk_free_gib']:.2f} GiB，单进程工作集峰值 {host['peak_sampled_process_rss_mib']:.1f} MiB。未达到约 80% 持续目标。无 MPI 启动器。","",
        f"两项早期目录创建遇到 Windows 长路径，未启动求解。缩短 H 专属目录名后恢复。早期资源日志有 {host['malformed_pre_lock_resource_samples']} 个不完整行，原记录保留，汇总排除。后续写入加互斥。缓存按版本、可执行文件、设计和所有辅助输入哈希校验，每键最多两次原生尝试。全部 H 调度进程已退出。","",
        "H 专属目录中的 RUN_PHASE5.ps1 和 RESUME_PHASE5.ps1 启动或恢复。PAUSE_PHASE5.ps1 等待当前任务落盘。STOP_PHASE5.ps1 请求终止 H 子进程。CHECK_STATUS.ps1 读取进程及状态。复算顺序为 python -B reduce_h.py、python -B close_h.py。","",
        "- [目标角表](crossing_loss_final_v2.csv)",
        "- [原生配对功率](native_paired_power.csv)和[历史配置](historical_configuration_evidence.csv)",
        "- [数值收敛及单因素](convergence_checks.csv)和[真实角度优先级](real_angle_priorities.csv)",
        "- [原始数据索引](raw_data_index.csv)和[独立补角](off_grid_validation.csv)",
        "- [线性功率独立轨迹核对](independent_trace_verification.csv)和[比值复算](independent_recalculation.csv)",
        "- [验证汇总](H_verification.json)和[I 交接](I_HANDOFF.json)",""]
    (H/"CROSSING_LOSS_CONVERGENCE_REPORT.md").write_text("\n".join(lines),encoding="utf-8")


def main():
    with (P/".phase5_queue.lock").open("r+b") as lock:
        msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
        try:
            v=load(H/"H_verification.json")
            q=load(H/"native_queue_summary.json")
            assert q["status"]=="batch_exited" and not processes() and not q["scheduler_pid"]
            assert v["queue_state"]=="batch_exited" and not v["solver_processes"]
            plan_path=max(H.glob("native_plan_*.json"))
            plan=load(plan_path)
            planned={r["family"]+("_pair" if r["pair"] else "_control")
                     for group in plan.values() for r in group}
            statuses=q["native_cases"]
            missing={name:statuses.get(name,{"status":"not_dispatched"}) for name in sorted(planned)
                     if statuses.get(name,{}).get("status") not in ("completed","cache_hit")}
            v.update(latest_plan=plan_path.name,latest_plan_sha256=digest(plan_path),
                     latest_plan_logical_cases=len(planned),latest_plan_verified_cases=len(planned)-len(missing),
                     latest_plan_unverified=missing)
            targets=read(H/"crossing_loss_final_v2.csv")
            checks=read(H/"convergence_checks.csv")
            obs=read(H/"native_paired_power.csv")
            independent=independent_native(obs)
            offgrid=off_grid(targets,obs,checks,read(H/"real_angle_priorities.csv"))
            assert len(targets)==42 and len({(r["angle_deg"],r["mode_scope"]) for r in targets})==42
            assert all(r["evidence_grade"]=="A" for r in targets if r["release_admission"]=="eligible_new_A")
            write("independent_trace_verification.csv",independent)
            write("off_grid_validation.csv",offgrid)
            report(v,targets,checks,offgrid)
            v.update(independent_trace_rows=len(independent),
                independent_trace_max_abs_power_delta=max(r["max_abs_linear_power_delta"] for r in independent),
                checked_off_grid_rows=len(offgrid),solver_processes=[],scheduler_pid=None,
                remote_main_and_local_sha=HEAD,H_finished=True,I_started=False)
            for name in ("independent_trace_verification.csv","off_grid_validation.csv","CROSSING_LOSS_CONVERGENCE_REPORT.md",
                         "queue_h.py","reduce_h.py","close_h.py","native_queue_summary.json","native_resource_usage.csv"):
                v["artifact_sha256"][name]=digest(H/name)
            save("H_verification.json",v)
            eligible=[dict(angle_deg=float(r["angle_deg"]),mode_scope=r["mode_scope"],
                       excess_il_db=float(r["excess_il_db"]),uncertainty_db=float(r["uncertainty_db"]),
                       pair_source=r["pair_source"],straight_reference=r["straight_reference"])
                        for r in targets if r["release_admission"]=="eligible_new_A"]
            handoff=dict(from_stage="H",target_stage="I",target_stage_started=False,
                release_scope="Only inherited_A and eligible_new_A for isolated coplanar P2 IL, within stated modal domain. Minimum 5 deg.",
                new_eligible_rows=eligible,fullwave_absolute_six_mode="E_uncalibrated",
                independent_discrete_anchors=[r for r in offgrid if r["status"]=="confirmed_discrete_sample"],
                interpolation_note="Independent 5.702148-degree fundamental sample tests and exceeds the frozen neighbor interpolation tolerance.",
                directional_xt_and_reflection="No H-derived directional power. G requires directional launch/ports, blank, reciprocity, and convergence.",
                example_minus80_db_gate=dict(target_linear=1e-8,combined_absolute_uncertainty_max=2e-9,blank_and_closure_each_max=1e-9),
                power_note="Through P2 insertion loss does not measure P3, P4, P1, or radiated power.",
                source_hashes={name:digest(H/name) for name in ("crossing_loss_final_v2.csv","native_paired_power.csv",
                    "raw_data_index.csv","H_verification.json","real_angle_priorities.csv")},database_rows_written=0)
            save("I_HANDOFF.json",handoff)
            cp=P/"checkpoint.json"
            state=load(cp)
            h=state["task_H"]
            assert not h["scheduler_pid"] and not h["solver_processes"]
            h.update(status="finished",step="H_verified",updated_utc=now(),
                verification=source(H/"H_verification.json"),verification_sha256=digest(H/"H_verification.json"),
                handoff=source(H/"I_HANDOFF.json"),handoff_sha256=digest(H/"I_HANDOFF.json"),
                native_counts=v["successful_native_counts"],resources=v["resources"],
                release_counts=v["release_counts"],database_rows_written=0,I_started=False)
            save_path(cp,state)
            print(json.dumps({k:v[k] for k in ("target_rows","release_counts","successful_native_counts",
                "native_status_counts","resources","independent_trace_rows","independent_trace_max_abs_power_delta")},
                ensure_ascii=False,indent=2))
        finally:
            lock.seek(0)
            msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)


if __name__=="__main__":
    main()

