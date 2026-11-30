"""Write the Chinese Phase 2 reports from the reduced verified results."""
import json
from pathlib import Path

from convergence_runs import ROOT
from reduce_crossings import table


STATUS={
    "tested_controls_within_target":"所测网格与对照达到目标",
    "mesh_within_target_controls_incomplete":"网格达到目标，单变量对照未齐",
    "above_target":"所测数值差异超过目标",
    "mesh_sequence_incomplete":"网格级次不足",
}


def write(name,s):
    (ROOT/name).write_text(s.strip()+"\n",encoding="utf-8",newline="\n")


def number(s,places=5):
    return format(float(s),f".{places}f") if s not in (None,"") else "—"


def reports():
    s=table(ROOT/"s_bend_final.csv")
    c=table(ROOT/"crossing_final.csv")
    sets={int(r["height_um"]):r for r in s}
    board=json.loads((ROOT/"04_board_prediction"/"board_budget_summary.json").read_text(encoding="utf-8"))
    records=table(ROOT/"01_s_bend_convergence"/"all_cases.csv")
    sequence={float(r["dx_um"]):r for r in records if r["height_um"]=="700"
              and (float(r["dz_um"]),float(r["pad_um"]),float(r["grid_offset"]),r["boundary"])==(1,24,0,"BC_STBC")}
    fine_text="、".join(f'{g:g} μm 为 {number(r["lfund_db"])} / {number(r["lguided_db"])} dB'
                       for g,r in sorted(sequence.items(),reverse=True))
    table_lines=["| 高度 (μm) | 双弧长 (μm) | Δx / Δz (μm) | 基模 (dB) | 全导模 (dB) | 实测敏感度 基模 / 全导模 (dB) | 状态 |",
                 "|---:|---:|---:|---:|---:|---:|---|"]
    for r in s:
        table_lines.append(f'| {r["height_um"]} | {number(r["arc_length_um"],2)} | {float(r["dx_um"]):g} / {float(r["dz_um"]):g} | '
                           f'{number(r["lfund_db"])} | {number(r["lguided_db"])} | '
                           f'{number(r["observed_fund_uncertainty_db"])} / {number(r["observed_guided_uncertainty_db"])} | {STATUS[r["status"]]} |')
    qualified=[r["height_um"] for r in s if r["status"]=="tested_controls_within_target"]
    scope="、".join(qualified)+" μm" if qualified else "暂无覆盖全部所测对照的高度"
    priority=(5,5.153763,10,15,20,30,45,60,75,90)
    xc=["| 角度 (°) | BeamPROP 基模/全导模附加 IL (dB) | BeamPROP 正向基模/全导模 XT (dB) | FullWAVE 基模附加 IL (dB) | FullWAVE 交叉正/反向基模 XT (dB) |",
        "|---:|---:|---:|---:|---:|"]
    for r in c:
        a=float(r["angle_deg"])
        if a not in priority: continue
        n=lambda k:number(r[k],3)
        xc.append(f'| {a:.9g} | {n("beamprop_excess_il_fund_candidate_db")} / {n("beamprop_excess_il_guided_candidate_db")} | '
                  f'{n("beamprop_xt_forward_fund_candidate_db")} / {n("beamprop_xt_forward_guided_candidate_db")} | '
                  f'{n("fullwave_excess_il_fund_candidate_db")} | {n("fullwave_xt_forward_fund_candidate_db")} / {n("fullwave_xt_backward_fund_candidate_db")} |')
    fwpath=ROOT/"03_crossing_crosstalk"/"fullwave_convergence.csv"
    fw=table(fwpath) if fwpath.is_file() else []
    fw_scope=sorted({(float(r["angle_deg"]),float(r["grid_um"])) for r in fw})
    fw_text="、".join(f"{a:g}° / {g:g} μm" for a,g in fw_scope) or "暂无结构与对照均完成的 Phase 2 FullWAVE 配对"
    fw90=next(r for r in c if float(r["angle_deg"])==90)
    bpm_screened=[format(float(r["angle_deg"]),".9g") for r in c
                  if r["status"].count("tested_spread_within_target")==2]
    bpm_scope="°、".join(bpm_screened)+"°" if bpm_screened else "暂未覆盖"
    p24={float(r["stop_time_um"]):r for r in fw if r["angle_deg"]=="90.0"
         and r["grid_um"]=="0.24" and r["pml_um"]=="2.0" and r["port"]=="cross_plus"}
    if 100 in p24 and 145 in p24:
        p24text=(f'固定窗口、网格和 PML 时，0.24 μm 的 90° 正向侧端口功率代理随终止时刻由 100 '
                 f'增至 145 μm 而从 {float(p24[100]["fund_overlap_power"]):.3g} '
                 f'变为 {float(p24[145]["fund_overlap_power"]):.3g}。粗网格的时间收敛需要单独检查。 '
                 '[终止时间诊断](figures/fullwave_terminal_time.pdf)')
    else:
        p24text=""
    coarse_il={}
    for r in fw:
        if (r["grid_um"],r["stop_time_um"],r["port"],r["pml_um"])==("0.24","145.0","through","2.0"):
            coarse_il[float(r["angle_deg"])]=r["excess_through_db"]
    if {60.,75.,90.}.issubset(coarse_il):
        coarse_trend=("在同一 0.24 μm 网格、145 μm 终止时间和 10 μm 端口位置下，"
                      "60°、75°、90° 基模附加插损候选依次约 "
                      +"、".join(number(coarse_il[a],4) for a in (60.,75.,90.))
                      +" dB。这里只比较所测三点。")
    else:
        coarse_trend=""
    at45=next(r for r in c if float(r["angle_deg"])==45)
    bp45,fw45=at45["beamprop_excess_il_fund_candidate_db"],at45["fullwave_excess_il_fund_candidate_db"]
    overlap_note=(f'45° 的宽角 BeamPROP 与 FullWAVE 基模附加插损候选分别为 '
                  f'{number(bp45)} 与 {number(fw45)} dB，差值 {abs(float(bp45)-float(fw45)):.5f} dB。'
                  if bp45 and fw45 else "")
    width="各交叉角的端口数据须在本案网格、边界和观测位置范围内解释。宽角 BeamPROP 使用单向传播模型，中大角全波方向与端口校准是整板前置输入。"
    write("EXPERIMENT_REPORT.md",f"""
# RSoft 光波导损耗与串扰收敛验证

## 模型与材料

采用 RSoft 2020.03，7×7 μm、1310 nm、芯区折射率 1.5065、包层 1.5000、R15 mm 和 50 μm 层间距。材料衰减为名义 0.05 dB/cm。沿用冻结线路与上一阶段的直波导导模基、辐射分辨率包络和层间结果。Phase 2 在独立目录计算。 [基线审计](00_baseline_audit/phase1_inputs.csv)

## 完整双圆弧升降

真实 R15 圆弧使用两个原生 ARC_FREE 段，保留切向连续和首尾各 100 μm 的直段。每组配置使用等实际长度直波导进行去嵌。全导模附加损耗通过三个同偏振弱导空间模的投影积分获得。复数最终场与端口监视器之间的差异单独记录。

{chr(10).join(table_lines)}

表中数值采用各高度最细的固定窗口网格结果。误差栏为所测细网格与可配对单变量对照的差值包络。700 μm 的固定步长、固定窗口的横向网格序列依次为 {fine_text}。 [数据表](s_bend_final.csv) · [全部配对](01_s_bend_convergence/all_cases.csv) · [图](figures/s_bend_convergence.pdf)

## 同层交叉

下表是局部结构候选读数，附加插入损耗相对于匹配直波导，串扰按各端口与入射测试口比值给出。BeamPROP 只覆盖正向端口。FullWAVE 独立记录侧端口两个方向、反射和入射，结构与对照完整配对的配置包括 {fw_text}。空栏表示低于筛查门限或缺少成对读数。光学度量、原始线性功率和模型来源见 CSV。

{chr(10).join(xc)}

小角到中角的候选值存在局部起伏和模型依赖。{coarse_trend}{overlap_note} 尤其是弱串扰，端口底噪、位置和稳定时间会显著限制可解释的角度关系。{width} [最终表](crossing_final.csv) · [交叉图](figures/crossing_convergence.pdf)

## 供数据库采用的范围

S 弯达到所测网格与四类数值对照目标的高度为 {scope}。其余高度保留候选值及数值敏感度。宽角前向标量计算中，基模与全导模两项都达到本组测试跨度目标的角度为 {bpm_scope}，其适用范围限于前向直波导交叉模型。没有达到全波及双向端口验证范围的读数仍属候选。整板只汇总有来源的工程预算。 [收敛报告](CONVERGENCE_REPORT.md) · [整板报告](BOARD_OPTICAL_PERFORMANCE.md)
""")
    proj=max(abs(float(r["projection_guided_delta_db"])) for r in records)
    ix=table(ROOT/"00_baseline_audit"/"circular_index_discretization.csv")
    err=max(abs(float(r["simulated_center_error_um"])) for r in ix)
    area=max(abs(float(r["sampled_core_area_um2"])/float(r["expected_normal_core_projected_area_um2"])-1) for r in ix)
    write("CONVERGENCE_REPORT.md",f"""
# 数值收敛报告

## 双圆弧升降

主要序列固定纵向步长 1 μm、横向余量 24 μm 和 BC_STBC，按高度逐级细化。50、100、200 和 700 μm 增设纵向步长、窗口、吸收边界或半网格平移对照。先检查由 3 个网格等级形成的两个连续细化变化，再比较同等级的单变量对照与最终场独立投影。目标为基模 0.005 dB 和全导模 0.002 dB。最大观测到的导模投影读数差为 {proj:.4g} dB。负附加损耗读数按原值保存。 [原始配对](01_s_bend_convergence/all_cases.csv)

700 μm 的原生折射率数据在两处圆弧位置检查了中心与截面积。所测配置最大中心偏差 {err:.4g} μm，最大投影面积相对偏差 {area:.3g}。面积和重心的一致性仅约束低阶几何量，对光场收敛仍用真实传播配对判断。 [折射率截面表](00_baseline_audit/circular_index_discretization.csv)

## 交叉

宽角 BeamPROP 的主要网格序列固定纵向步长 0.35 μm 和横向余量 24 μm。结果以入射基模归一，并配对无交叉直对照。使用三空间模之和评估标量全导模功率。侧端口信号低于直对照功率十倍时，XT dB 留空。网格差达到目标仅约束已测数值设置。 [BeamPROP 对照](02_crossing_loss/bpm_convergence.csv)

FullWAVE 同时记录两组时间尾窗、三个端口距离以及对应直对照。初始组合监视器根据厂商手册第 5.C.9 节使用有限通量窗口，日志给出 Overlap Monitor Not Extended。后续配置以分开的通量和重叠监视器检查影响。默认重叠通道按入射基模的极化归一，并记录基模偏振对的投影和。复用了六个导引矢量场供全导模候选投影，近简并本征态来自上一阶段，累加值仍受归一化、场的极化及 Gram 残差限制。未通过端口及噪声检查的读数不能用作数据库数值。完成配对 {fw_text}。 [FullWAVE 数据](03_crossing_crosstalk/fullwave_convergence.csv)

90° 的配对附加插损在所选两个时间尾窗的差为 {number(fw90["fullwave_paired_excess_il_tail_delta_db"])} dB。此值与绝对入射归一功率随时间的变化分开保留。基模侧端口最细候选正向 / 反向值为 {number(fw90["fullwave_xt_forward_fund_candidate_db"],3)} / {number(fw90["fullwave_xt_backward_fund_candidate_db"],3)} dB。已测试同类窗口下的穿透附加损耗跨度为 {number(fw90["fullwave_sampled_il_spread_db"])} dB，正向高于底噪的 XT 读数跨度为 {number(fw90["fullwave_sampled_fund_xt_spread_db"],3)} dB。两类指标的目标分别为 0.005 dB 和 1 dB。{p24text} 无可分辨正向或反向读数时以表中线性观测噪声说明分辨范围。 [交叉汇总](crossing_final.csv) · [执行索引](logs/execution_index.csv)
""")
    def stat_row(label,key):
        x=board["statistics"].get(key,{})
        return "| "+label+" | "+" | ".join(number(x.get(k)) for k in ("mean","median","p95","min","max"))+" |"
    bo=[stat_row("名义传播","nominal_prop_db"),stat_row("传播与升降基模工程预算","prop_plus_fund_budget_db"),
        stat_row("传播与升降全导模工程预算","prop_plus_guided_budget_db"),
        stat_row("独立平面 R15 辐射分辨率预算","planar_r15_resolution_budget_db")]
    write("BOARD_OPTICAL_PERFORMANCE.md",f"""
# 基于RSoft局部仿真的整板网络级光学性能预测

沿用 G4 冻结几何，1024 路、20 个物理高度、1283 次同层交叉、1221 个交叉对、1950 个升降段，总传播长度 156597.221522 mm。实际升降高度为 50–450 μm。 [冻结几何审计](00_baseline_audit/reference_geometry/geometry_audit.json)

| 项目 (dB) | 均值 | 中位 | P95 | 最小 | 最大 |
|---|---:|---:|---:|---:|---:|
{chr(10).join(bo)}

逐路工程预算将名义传播与按各自高度取得的 S 弯单元读数相加。这里假定每个局部单元的输入状态为独立基模，分别汇总基模和全导模出口指标。区间仅反映现有配置测试的数值敏感度，整板导模再耦合及各交叉端口能量仍待定。独立平面 R15 辐射列复用 Phase 1 可分辨包络。每个完整 S 弯已包含内部的曲率变化，预算中不再附加其内部曲率接头和重复辐射项。 [逐路预算](04_board_prediction/board_engineering_budget.csv) · [统计](04_board_prediction/board_budget_summary.json)

已经得到局部结构与整板传播预算所需的基础项目。为求解 1024×1024 串扰矩阵，仍需真实交叉条件下双向端口功率和可验证的相干或非相干级联输入。现阶段保留上一轮网络求解程序和冻结的事件顺序，整板联合插损、最坏单对串扰和各通道累计串扰保持待定。
""")
    write("reports/范围与判据.md","""
# Phase 2 结果采用范围

实验中对齐了模式尺寸、材料、圆弧几何和无交叉直对照。全导模损耗取输出端导模投影之和。原始监视器的计算窗口总功率保留用于诊断。只有多模投影、纵横网格、边界和配对参考共同支持的读数才能用于整板网络。工程预算继续保留逐路覆盖度与数值敏感度。

本机的官方 MPI 探针实际启动两个进程并产生端口输出。并行压力较高时暂停了一次辅助 90° 网格计算，执行记录注明原因，耗时与错误以原生记录为准。

[执行索引](../logs/execution_index.csv) · [收敛分析](../CONVERGENCE_REPORT.md)
""")
    write("README.md","""
# RSoft_OPTICAL_VALIDATION_PHASE2

7×7 μm、1310 nm、R15 双圆弧和同层交叉的真实 RSoft 收敛实验。使用配对无损直波导、导模投影和端口噪声对照。数值表明确标记候选、分辨率限制和收敛状态。

[实验报告](EXPERIMENT_REPORT.md) · [收敛报告](CONVERGENCE_REPORT.md) · [整板性能报告](BOARD_OPTICAL_PERFORMANCE.md) · [复现说明](REPRODUCTION.md) · [文件哈希](MANIFEST.json)

[双圆弧数据](s_bend_final.csv) · [交叉数据](crossing_final.csv) · [双圆弧图](figures/s_bend_convergence.pdf) · [交叉图](figures/crossing_convergence.pdf) · [真实执行索引](logs/execution_index.csv)
""")


if __name__=="__main__":
    reports()
