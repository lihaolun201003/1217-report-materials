"""Refresh the Phase 3 resource and engineering audit sections."""
from collections import Counter, defaultdict
import json
from pathlib import Path
from statistics import median

import psutil

from reduce_crossings import db, table
from run_rsoft import ROOT, write_json
from summarize import csv_table


def patch_report(name, content):
    marker = "<!-- PHASE3-RESUME -->"
    path = ROOT / name
    previous = path.read_text(encoding="utf-8").split(marker, 1)[0].rstrip()
    path.write_text(f"{previous}\n\n{marker}\n{content.strip()}\n", encoding="utf-8", newline="\n")


def resource_report():
    checkpoint = json.loads((ROOT/"logs"/"pause_checkpoint.json").read_text(encoding="utf-8"))
    rows = []
    for record in sorted(ROOT.glob("*/*/*/attempt-*/execution.json")):
        data = json.loads(record.read_text(encoding="utf-8"))
        if "dispatch_headroom" not in data:
            continue
        state = ("INTERRUPTED" if data.get("status") == "INTERRUPTED" else
                 "SUCCESS" if data.get("success") else "FAILED" if "success" in data else "OPEN")
        trace_file = record.with_name("resource_trace.json")
        trace = json.loads(trace_file.read_text()) if trace_file.is_file() else []
        executable = Path(data["command"][0]).stem
        rows.append(dict(record=record.relative_to(ROOT).as_posix(),
                         solver="FullWAVE" if executable in ("fullwave", "fwmpirun") else executable,
                         case=record.parents[2].name, state=state, duration_s=data.get("time_s"),
                         cpu_peak_sample_percent=max((x["cpu_percent"] for x in trace if x["elapsed_s"] >= 1), default=None),
                         memory_peak_sample_percent=max((x["memory_percent"] for x in trace), default=None),
                         peak_job_commit_bytes=max((x["peak_job_commit_bytes"] for x in trace), default=None),
                         mpi_ranks=data.get("mpi_ranks"), threads_per_rank=data.get("threads_per_rank")))
    csv_table(ROOT/"logs"/"resumed_attempts.csv", rows)
    counts = Counter(r["state"] for r in rows)
    groups = defaultdict(list)
    for row in rows:
        groups[row["solver"]].append(row)
    detail = []
    for solver, records in sorted(groups.items()):
        elapsed = [r["duration_s"] for r in records if r["duration_s"] is not None]
        memory = [r["memory_peak_sample_percent"] for r in records if r["memory_peak_sample_percent"] is not None]
        commit = [r["peak_job_commit_bytes"]/2**20 for r in records if r["peak_job_commit_bytes"] is not None]
        shown = f"{min(elapsed):.1f} / {median(elapsed):.1f} / {max(elapsed):.1f}" if elapsed else "—"
        detail.append(f"| {solver} | {len(records)} | {shown} | "
                      f"{max(memory, default=0):.1f}% | {max(commit, default=0):.0f} |")
    write_json(ROOT/"logs"/"resume_checkpoint.json", dict(
        baseline_counts=checkpoint["counts"], resumed_attempts=counts,
        outstanding_native_records=[r["record"] for r in rows if r["state"] == "OPEN"],
        deferred_records=[p.relative_to(ROOT).as_posix() for p in ROOT.glob("*/*/*/deferred.json")
                          if not p.with_name("success.json").is_file()],
        paused=(ROOT/"PAUSED").is_file()))
    cpu_budget = len(psutil.Process().cpu_affinity())//2
    output = f"""# RSoft Phase 3 CPU 与内存记录

本机为 Intel Core i9-13900HX，{psutil.cpu_count(logical=False)} 个物理核心、{psutil.cpu_count()} 个逻辑处理器，可见物理内存 {psutil.virtual_memory().total/2**30:.2f} GiB。

Windows Job Object 在启动前约束进程树。CPU 亲和性预算为 {cpu_budget} 个逻辑处理器，求解器使用低于正常的优先级。常规 FullWAVE 为 4 个本机 MPI rank，每 rank 1 个计算线程。BeamPROP 使用 2 个计算线程。最多同时运行一组 FullWAVE 和一组 BeamPROP。

提交前检查整机 CPU 与内存。CPU 采样达到 85% 时等待。内存目标为 75%。大任务在启动前实际占用不超过 75% 时可使用部分预留，预计占用上限为 79%。无 FullWAVE 负载时，轻量 BeamPROP 等待两分钟后可以单独运行，启动前实际占用上限 77%、预计占用上限 79%。可用内存持续 20 秒低于 15% 时中断当前尝试。Windows 温度探测未返回可验证的 CPU 封装温度。

在实验目录创建 PAUSED 后，等待中的求解器停止提交，运行中的进程树停止并写入中断记录。恢复后按输入和已有输出的哈希复用已完成结果。

旧快照记录成功 511 次、失败 7 次、中断 8 次。恢复后成功 {counts['SUCCESS']} 次、失败 {counts['FAILED']} 次、中断 {counts['INTERRUPTED']} 次、汇总时尚未结束 {counts['OPEN']} 次。

| 求解器 | 尝试数 | 已结束耗时最小 / 中位 / 最大 s | 采样整机内存峰值 | Job 提交内存峰值 MiB |
|---|---:|---:|---:|---:|
{chr(10).join(detail)}

逐算例耗时见 [resumed_attempts.csv](logs/resumed_attempts.csv)。资源时间轨迹与原生执行记录保存在每次尝试目录。
"""
    (ROOT/"CPU_RESOURCE_REPORT.md").write_text(output, encoding="utf-8", newline="\n")


def performance_sections():
    directory = ROOT/"08_board_prediction"
    summary = json.loads((directory/"crossing_engineering_summary.json").read_text(encoding="utf-8"))
    p0 = table(ROOT/"01_fullwave_solver_audit"/"phasor_port_power_audit.csv")
    through = [r for r in p0 if r["port"] == "through" and float(r["aperture_half_um"]) == 8
               and r["half_time_step_h_phase_trial"] == "True"]
    calibration = [
        "## 独立 E/H 功率复核",
        "",
        "复场采样点以局部坐标表示。对倾斜端口的 E、H 分量作同一旋转，再按 Poynting 功率内积积分。"
        "在共同孔径内解前、后向有符号 Gram 系统。近简并基模由匹配直波导的入射极化确定，"
        "六模功率在正交化后在线性域求和。",
        "",
        "对比导出相位与 Yee 半时间步相位修正，并记录三种积分孔径。表列修正候选。"
        "直波导通量、反向背景、时窗和两支路控制通过前，全导模绝对串扰留空。",
        "",
        "| 角度 ° | 网格 μm | cT μm | DFT 周期 | 直波导原生通量比 | 直波导复场通量比 | 基模 / 全模去嵌 IL dB |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in through:
        calibration.append(f"| {r['angle_deg']} | {r['grid_um']} | {r['ct_um']} | {r['dft_periods']} | "
                           f"{float(r['native_control_flux_ratio']):.5f} | {float(r['phasor_control_flux_ratio']):.5f} | "
                           f"{float(r['fund_excess_il_db']):.5f} / {float(r['guided_excess_il_db']):.5f} |")
    calibration.append("\n[端口数据与诊断](01_fullwave_solver_audit/phasor_port_power_audit.csv)")
    straight_file = ROOT/"01_fullwave_solver_audit"/"phasor_straight_reference_audit.csv"
    if straight_file.is_file():
        straight = table(straight_file)
        compatible = [r for r in straight if r["phasor_flux_db"]]
        if compatible:
            best = min(compatible, key=lambda r: abs(float(r["phasor_flux_db"])))
            calibration.extend((
                "",
                f"直波导复场通量比最接近 1 的配置为 {float(best['grid_um']):g} μm、"
                f"cT={float(best['ct_um']):g} μm，误差为 {float(best['phasor_flux_db']):+.5f} dB。",
                "0.24 μm 的 90° 对照同时延长了终止时刻和 DFT 窗，两项变化的贡献未拆开。",
            ))
        fine = next((r for r in straight if r["half"] == "True" and float(r["grid_um"]) == .18), None)
        if fine:
            calibration.extend((
                "",
                f"0.18 μm 半域直波导对照在重建镜面对称字段后，复场通量比为 "
                f"{float(fine['phasor_flux_ratio']):.5f}，原生通量比为 {float(fine['native_flux_ratio']):.5f}。"
                "该对照未通过 0.005 dB 校准门槛，全导模绝对功率仍待校准。",
            ))
        calibration.append("\n[独立直波导校准](01_fullwave_solver_audit/phasor_straight_reference_audit.csv)")
    fullwave = table(ROOT/"02_fullwave_convergence"/"native_port_metrics.csv")
    cases90 = [r for r in fullwave if float(r["angle_deg"]) == 90 and
               float(r["port_distance_um"]) == 10 and r["half"] == "True" and
               float(r["shift"]) == 0 and float(r["pml_um"]) == 2]
    trial = (
        ("0.15 μm 时间步", .15, lambda r: float(r["dt"]) == .0655),
        ("0.12 μm 终止时间", .12, lambda r: float(r["stop_time_um"]) == 150),
    )
    lines = []
    for label, grid, changed in trial:
        baseline = next((r for r in cases90 if float(r["grid_um"]) == grid and
                         r["port"] == "through" and float(r["stop_time_um"]) == 110 and
                         float(r["dt"]) == 0), None)
        test = next((r for r in cases90 if float(r["grid_um"]) == grid and
                     r["port"] == "through" and changed(r)), None)
        if baseline is None or test is None:
            continue
        difference = float(test["fund_excess_il_db"]) - float(baseline["fund_excess_il_db"])
        deltas = []
        for port in ("cross_plus", "cross_minus"):
            before, after = (next((r for r in cases90 if r["pair"] == record["pair"] and r["port"] == port), {})
                             for record in (baseline, test))
            b, a = before.get("fund_xt_candidate_db"), after.get("fund_xt_candidate_db")
            threshold = after.get("fund_conditional_threshold_db")
            if b and a:
                deltas.append(f"{float(a)-float(b):+.3f} dB")
            elif threshold:
                deltas.append(f"分辨线 {float(threshold):.2f} dB")
            else:
                deltas.append("未分辨")
        lines.append(f"- {label}对照的基模附加插损变化 {difference:+.3g} dB，P3/P4 {deltas[0]} / {deltas[1]}。")
    if lines:
        calibration.extend(("", "## 90° 恢复对照", "", *lines))
    c45 = [r for r in fullwave if float(r["angle_deg"]) == 45 and float(r["grid_um"]) == .1
           and float(r["port_distance_um"]) == 12 and r["half"] == "True"]
    center = next((r for r in c45 if r["port"] == "through"), None)
    if center:
        calibration.extend((
            "", "## 45° 的 0.10 μm 半域对照", "",
            f"匹配直波导的原生监视器六模透射比为 {float(center['guided_control']):.6f}。"
            f"配对去嵌得到基模 {float(center['fund_excess_il_db']):.5f} dB、"
            f"六模 {float(center['guided_excess_il_db']):.5f} dB。六模结果保留为配对候选。",
            "该组 X/Y/Z 半宽为 16/8.5/18 μm。与既有细网格的差含计算域灵敏度。",
        ))
        compact = [r for r in fullwave if float(r["angle_deg"]) == 45 and float(r["grid_um"]) == .12
                   and float(r.get("xpad_um") or r["pad_um"]) == 16 and r["half"] == "True"
                   and float(r["port_distance_um"]) == 12]
        plus_fine = next(r for r in c45 if r["pair"] == center["pair"] and r["port"] == "cross_plus")
        minus = next(r for r in c45 if r["pair"] == center["pair"] and r["port"] == "cross_minus")
        for coarse in (r for r in compact if r["port"] == "through"):
            delta_fund = float(center["fund_excess_il_db"]) - float(coarse["fund_excess_il_db"])
            delta_guided = float(center["guided_excess_il_db"]) - float(coarse["guided_excess_il_db"])
            plus_coarse = next(r for r in compact if r["pair"] == coarse["pair"] and r["port"] == "cross_plus")
            xt_before, xt_after = plus_coarse.get("fund_xt_candidate_db"), plus_fine.get("fund_xt_candidate_db")
            xt = f"{float(xt_after)-float(xt_before):+.3f} dB" if xt_before and xt_after else "未分辨"
            mode = "固定为 0.10 μm 的时间步" if float(coarse["dt"]) else "自动时间步随网格变化"
            calibration.append(f"- 同域 0.12→0.10 μm（{mode}）的基模、六模附加插损变化为 "
                               f"{delta_fund:+.5f}、{delta_guided:+.5f} dB，P3 基模串扰变化 {xt}。")
        if compact and minus["fund_conditional_threshold_db"]:
            calibration.append(f"- 0.10 μm 的 P4 基模条件分辨线是 "
                               f"{float(minus['fund_conditional_threshold_db']):.2f} dB。")
        boundary = [r for r in fullwave if float(r["angle_deg"]) == 45 and float(r["grid_um"]) == .18
                    and float(r["port_distance_um"]) == 12 and float(r["pad_um"]) == 20
                    and float(r["stop_time_um"]) == 120 and r["half"] == "True"]
        base = next((r for r in boundary if r["port"] == "through" and float(r["pml_um"]) == 2), None)
        test = next((r for r in boundary if r["port"] == "through" and float(r["pml_um"]) == 3), None)
        if base and test:
            difference = float(test["fund_excess_il_db"]) - float(base["fund_excess_il_db"])
            margins = []
            for port in ("cross_plus", "cross_minus"):
                before, after = (next(r for r in boundary if r["pair"] == trial["pair"] and r["port"] == port)
                                 for trial in (base, test))
                margins.append(f"{float(before['fund_above_floor_db']):.2f}→"
                               f"{float(after['fund_above_floor_db']):.2f} dB")
            calibration.append(f"- 0.18 μm 的 PML 厚度从 2 μm 加至 3 μm，"
                               f"基模附加插损变化 {difference:+.3g} dB，P3/P4 信号相对实测背景为 "
                               f"{margins[0]} 和 {margins[1]}。")
        independent = [r for r in p0 if float(r["angle_deg"]) == 45 and float(r["grid_um"]) == .1
                       and float(r["aperture_half_um"]) == 8 and r["half_time_step_h_phase_trial"] == "True"]
        projected = next((r for r in independent if r["port"] == "through"), None)
        if projected:
            calibration.append(f"- 同域 0.10 μm 的独立复场配对得到基模 "
                               f"{float(projected['fund_excess_il_db']):.5f} dB、"
                               f"六模 {float(projected['guided_excess_il_db']):.5f} dB。")
            margins = []
            for port in ("cross_plus", "cross_minus"):
                side = next((r for r in independent if r["port"] == port and
                             r["component_frame"] == "global_rotated"), None)
                if side and float(side["guided_control_power"]) > 0:
                    ratio = float(side["guided_relative_power"]) / float(side["guided_control_power"])
                    margin = db(ratio)
                    margins.append(f"{margin:+.2f} dB" if margin is not None else "未分辨")
                else:
                    margins.append("未分辨")
            calibration.append(f"- 独立复场六模 P3/P4 相对匹配空白的功率差分别为 {margins[0]}、{margins[1]}。"
                               "绝对值还受直波导校准和倾斜端口孔径灵敏度约束。")
    patch_report("FULLWAVE_CONVERGENCE_REPORT.md", "\n".join(calibration))
    missing = summary["missing"]
    board = [
        "## 单次直接交叉工程场景", "",
        "方向由冻结路由切向判定。每个可用方向的局部串扰先乘以输入路线至交叉点及交叉点至受扰输出"
        "的名义传播透射，再按有序线路对在线性功率域做非相干求和。表中同时提供同一激励源各交叉路径"
        "同相的敏感性场景。插损是单元损耗的逐路记账估计。", "",
        f"2566 个有向事件中，基模/全导模插损分别缺 {missing['fund_crossing_il_missing_events']}/"
        f"{missing['guided_crossing_il_missing_events']} 个，直接串扰分别缺 "
        f"{missing['fund_direct_xt_missing_events']}/{missing['guided_direct_xt_missing_events']} 个。", "",
        "| 指标 dB | 有值线路 | 最小 | 平均 | 中位 | P95 | P99 | 最大 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for scope, label in (("fund","基模"), ("guided","全导模")):
        for key, name in (("engineering_il_complete_for_crossings_db","含局部交叉的损耗预算"),
                          ("worst_covered_direct_pair_xt_db","已覆盖最坏单对串扰"),
                          ("direct_xt_covered_incoherent_db","已覆盖累计串扰")):
            values = summary["stats"].get(f"{scope}_{key}")
            if values:
                stats = " | ".join(f"{values[k]:.4f}" for k in ("min","mean","median","p95","p99","max"))
                board.append(f"| {label}{name} | {values['count']} | {stats} |")
    relative_guided = summary["stats"].get("guided_relative_scenario_board_il_db")
    if relative_guided:
        stats = " | ".join(f"{relative_guided[k]:.4f}" for k in ("min","mean","median","p95","p99","max"))
        board.append(f"| 全导模配对相对值场景 | {relative_guided['count']} | {stats} |")
    board.extend((
        "",
        "灵敏度由角度样本变化、数值控制和配对曲率变化构造。缺失系数保留为空。"
        "已覆盖串扰统计取有正功率样本的线路。层间及邻近耦合仍需逐路间距和并行长度、"
        "相位及方向性模式传输证据。",
        "对有两级网格曲率配对的事件，实测激励方向可在直交叉估计上叠加配对差值。"
        "反向激励仍沿用直交叉工程代理，并保留曲率敏感性。",
        "全导模配对相对值场景假设直通端口的导入参考归一化误差在结构和匹配直线之间抵消。"
        "这一场景仅用于附加插损，绝对串扰仍按独立校准的证据门槛处理。",
        "",
        "逐路表另列单个 50 μm 等间距假想平行邻居的全路线相位匹配场景。"
        "固定使用 Phase 1 标量耦合系数包络 7.276×10⁻¹² μm⁻¹。该列用于间距灵敏度，"
        "具体邻居、作用长度、升降影响和多邻居联合项仍缺逐路证据。",
        "75 μm 输入按同一方法给出邻近并行场景，与已另计的同层横交事件分开。",
        "",
        "[逐路工程预算](08_board_prediction/board_crossing_engineering_budget.csv) · "
        "[有序线路对](08_board_prediction/board_direct_xt_pairs.csv) · "
        "[逐事件来源](08_board_prediction/crossing_event_engineering_estimates.csv)"))
    patch_report("BOARD_OPTICAL_PERFORMANCE.md", "\n".join(board))
    curve_rows = table(ROOT/"06_real_geometry_crossing"/"paired_curvature_sensitivity.csv")
    curve_details = []
    for event in ("8", "256", "36"):
        candidates = [r for r in curve_rows if r["event_id"] == event and r["scope"] == "fund"]
        if not candidates:
            continue
        finest = min(candidates, key=lambda r: float(r["grid_um"]))
        grid_count = len({r["grid_um"] for r in candidates})
        xt = f"{float(finest['difference_xt_db']):+.3f}" if finest["difference_xt_db"] else "未分辨"
        curve_details.append(f"| {event} | {float(finest['angle_deg']):.5f} | {grid_count} | "
                             f"{float(finest['difference_il_db']):+.6f} | {xt} |")
    patch_report("CROSSING_DATABASE_REPORT.md", """
## 优先角度工程输入

21 个指定角度的基模与全导模插损、两支路串扰、状态、灵敏度和数据源见角度工程表。
在同一求解器的相邻有效观测间作局部插值，保留局部起伏与无支持的角度。
条件分辨阈值按实测网格列出。真实曲率变化以配对数据参与场景灵敏度。
逐事件表还记录以一个芯宽投影为长度的局部转角与弧矢高估算，用于复核
5° 附近长相互作用区和高频中大角度事件的几何差异。

[角度工程表](05_crossing_database/engineering_angle_table.csv)
[21 角度汇总](crossing_engineering_database.csv)

## 新增 R15 曲率对照

表中为最细已完成网格的 BeamPROP 前向样本。较大角度的前向结果用于几何灵敏度诊断。

| G4 事件 | 角度 ° | 已配对网格数 | 基模插损差 dB | 前向基模串扰差 dB |
|---|---:|---:|---:|---:|
""" + "\n".join(curve_details) + """

[曲率配对数据](06_real_geometry_crossing/paired_curvature_sensitivity.csv)
""")
    patch_report("BEAMPROP_FULLWAVE_COMPARISON.md", """
## 恢复阶段的比较口径

新采集的复数矢量场以匹配直波导的实际入射投影为基准。先比较同一配置的原生功率与
独立通量积分，再评定基模插损和全导模候选。残差保留各自的网格、时间与端口来源。

[独立功率核对](01_fullwave_solver_audit/phasor_port_power_audit.csv)
""")
    patch_report("EXPERIMENT_REPORT.md", """
## 暂停后的恢复证据

恢复阶段沿用已冻结的 RSoft 2020.03 和光学参数。新尝试与暂停快照均已保存。
复数端口场、独立 Poynting 规约、升降控制和逐路工程场景见分项报告。

[恢复断点](logs/resume_checkpoint.json) · [CPU 与内存](CPU_RESOURCE_REPORT.md) ·
[整板场景](BOARD_OPTICAL_PERFORMANCE.md)
""")


if __name__ == "__main__":
    resource_report()
    performance_sections()
