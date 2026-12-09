"""Build the Phase 4 Chinese reports and publication figures."""
from collections import Counter
import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import psutil

from runtime import ROOT
from database import SCOPES, num
from reduce_crossings import table
from summarize import csv_table


def write(name, value):
    (ROOT/name).write_text(value.strip()+"\n",encoding="utf-8",newline="\n")


def fmt(x, places=4):
    return "—" if x is None or x=="" else f"{float(x):.{places}f}"


def markdown(columns, rows):
    return "\n".join(["| "+" | ".join(columns)+" |","|"+"|".join("---" for _ in columns)+"|"]
                     +["| "+" | ".join(map(str,r))+" |" for r in rows])


def figure(fig,name):
    for suffix in ("png","pdf"):
        fig.savefig(ROOT/"figures"/f"{name}.{suffix}",dpi=190,bbox_inches="tight")
    plt.close(fig)


def figures(angles, routes, schemes):
    plt.rcParams.update({"font.size":10,"axes.grid":True,"grid.alpha":.22})
    fig,ax=plt.subplots(figsize=(7.1,4.3),layout="constrained")
    for s,label in (("fund","Fundamental"),("guided","Guided matched-ratio scenario")):
        vals=[r for r in angles if r[f"{s}_il_db"]]
        ax.plot([float(r["angle_deg"]) for r in vals],[float(r[f"{s}_il_db"]) for r in vals],
                linestyle="--",alpha=.6,label=label)
        for row in vals:
            marker="x" if "interpolated" in row[f"{s}_il_state"] else "o"
            ax.scatter(float(row["angle_deg"]),float(row[f"{s}_il_db"]),marker=marker,
                       color="#205785" if s=="fund" else "#bd6a16",s=26)
    ax.set(xlabel="Crossing angle (deg)",ylabel="Excess insertion loss (dB)",
           title="Angular samples (circles) and interpolated values (crosses)")
    ax.legend()
    figure(fig,"angular_loss")
    fig,axes=plt.subplots(1,2,figsize=(10,4.1),layout="constrained",sharey=True)
    for s,ax in zip(SCOPES,axes):
        for port,color in (("P3","#205785"),("P4","#bd6a16")):
            for state,marker in (("A","o"),("B","s"),("D","v")):
                key=f"{s}_{port}_"+("resolution_db" if state=="D" else "xt_db")
                points=[r for r in angles if r[key] and r[f"{s}_{port}_state"]==state]
                if points:
                    ax.scatter([float(r["angle_deg"]) for r in points],[float(r[key]) for r in points],
                               marker=marker,color=color,s=30,label=f"{port} {state}")
        ax.set(xlabel="Crossing angle (deg)",title=s.capitalize())
        if ax.has_data():
            ax.legend(fontsize=8)
    axes[0].set_ylabel("Crosstalk or resolution threshold (dB)")
    fig.suptitle("A controlled, B candidate, D resolution only")
    figure(fig,"angular_crosstalk")
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.2),layout="constrained")
    for s,label,color in (("fund","Fundamental","#205785"),("guided","Guided scenario","#bd6a16")):
        vals=sorted(float(r[f"{s}_total_engineering_db"]) for r in routes if r[f"{s}_total_engineering_db"])
        axes[0].step(vals,np.arange(1,len(vals)+1)/len(vals),where="post",label=f"{label} (N={len(vals)})",color=color)
    axes[0].set(xlabel="Route engineering loss (dB)",ylabel="Cumulative route fraction")
    axes[0].legend(fontsize=8)
    ticks=np.arange(4)
    for scope,offset,color in (("fund",-.18,"#205785"),("guided",.18,"#bd6a16")):
        keys=("propagation_db","planar_envelope_db",f"{scope}_s_bend_db",f"{scope}_crossing_covered_db")
        axes[1].bar(ticks+offset,[np.mean([float(r[k]) for r in routes if r[k]]) for k in keys],
                    width=.36,color=color,label=scope.capitalize())
    axes[1].set(xticks=ticks,xticklabels=("Propagation","Planar","Elevation","Crossing"),
                ylabel="Mean loss contribution (dB)")
    axes[1].legend(fontsize=8)
    figure(fig,"board_loss_and_contributions")
    coverage=table(ROOT/"05_board_prediction/coverage.csv")
    fig,axes=plt.subplots(1,2,figsize=(10.4,4.8),layout="constrained")
    matrix=np.load(ROOT/"board_direct_crosstalk_matrix.npz")["fund_power"]
    source,victim=np.where(np.isfinite(matrix))
    im=axes[0].scatter(victim+1,source+1,c=10*np.log10(matrix[source,victim]),marker="s",s=3,
                       cmap="viridis",vmin=-95,vmax=-15,linewidths=0)
    axes[0].set(facecolor="#e9edf0",title="Complete direct crossing entries only",
                xlabel="Victim route",ylabel="Source route",xlim=(0,1025),ylim=(1025,0),aspect="equal")
    fig.colorbar(im,ax=axes[0],label="Fundamental power (dB)")
    order=["actual_event","direct_angle","controlled_interpolation","angle_proxy","engineering_proxy",
           "physical_upper_bound","resolution_only","missing"]
    bars=[(s,m) for s in SCOPES for m in ("il","xt")]
    left=np.zeros(len(bars))
    for cls in order:
        vals=[sum(float(r["fraction"]) for r in coverage if (r["scope"],r["metric"],r["evidence"])==(s,m,cls))
              for s,m in bars]
        if any(vals):
            axes[1].barh([f"{s} {m.upper()}" for s,m in bars],vals,left=left,label=cls.replace("_"," "))
            left+=vals
    axes[1].legend(fontsize=8,loc="lower left",bbox_to_anchor=(0,1.02),ncols=2)
    axes[1].set(xlabel="Share of 2,566 directed events",xlim=(0,1))
    figure(fig,"matrix_and_coverage")
    fig,(ax,cover)=plt.subplots(1,2,figsize=(11,4.3),layout="constrained")
    labels=[r["geometry"] for r in schemes]
    for field,label,marker in (("fund_loss_mean","Mean fundamental","o"),("fund_loss_p95","P95 fundamental","s"),
                               ("guided_loss_mean","Mean guided scenario","^")):
        y=[num(r,field) if num(r,field) is not None else np.nan for r in schemes]
        ax.scatter(labels,y,marker=marker,s=44,label=label)
    ax.set(ylabel="Engineering loss (dB)",title="Frozen designs under a common local-loss model")
    ax.legend()
    for scope,offset,color in (("fund",-.18,"#205785"),("guided",.18,"#bd6a16")):
        cover.bar(np.arange(len(labels))+offset,[100*float(r[f"{scope}_xt_covered_events"])/(2*int(r["events"]))
                                                for r in schemes],width=.36,color=color,label=scope.capitalize())
    cover.set(xticks=np.arange(len(labels)),xticklabels=labels,ylabel="Directed crossings with a power estimate (%)")
    cover.legend(fontsize=8)
    figure(fig,"scheme_comparison")


def resource_text():
    items=[]
    for path in ROOT.glob("02_crossing_crosstalk/*/*/attempt-*/execution.json"):
        d=json.loads(path.read_text(encoding="utf-8"))
        trace=path.with_name("resource_trace.json")
        samples=json.loads(trace.read_text()) if trace.is_file() else []
        items.append(dict(case=path.parents[2].name,source=path.relative_to(ROOT).as_posix(),
                          solver="BeamPROP" if "bsimw32" in d["command"][0].lower() else "FullWAVE",
                          status="SUCCESS" if d.get("success") else d.get("status","FAILED" if "success" in d else "OPEN"),
                          time_s=d.get("time_s"),mpi_ranks=d.get("mpi_ranks"),threads_per_rank=d.get("threads_per_rank"),
                          estimated_job_bytes=d.get("estimated_job_bytes"),
                          peak_memory_percent=max((x["memory_percent"] for x in samples),default=None),
                          peak_cpu_percent=max((x["cpu_percent"] for x in samples),default=None)))
    csv_table(ROOT/"logs/executions.csv",items)
    counts=Counter(r["status"] for r in items)
    deferred=list(ROOT.glob("02_crossing_crosstalk/*/*/deferred.json"))
    peak=max((r["peak_memory_percent"] for r in items if r["peak_memory_percent"] is not None),default=0)
    memory=psutil.virtual_memory().total/2**30
    by_solver=[]
    for solver in ("BeamPROP","FullWAVE"):
        rows=[r for r in items if r["solver"]==solver]
        elapsed=[r["time_s"] for r in rows if r["time_s"] is not None]
        samples=[r["peak_memory_percent"] for r in rows if r["peak_memory_percent"] is not None]
        by_solver.append((solver,len(rows),fmt(min(elapsed) if elapsed else None,1),
                          fmt(np.median(elapsed) if elapsed else None,1),
                          fmt(max(elapsed) if elapsed else None,1),
                          fmt(max(samples) if samples else None,1)))
    runtime_table=markdown(["求解器","执行次数","最短 s","中位 s","最长 s","整机内存峰值 %"],by_solver)
    return f"""# CPU 与内存资源报告

Intel Core i9-13900HX，{psutil.cpu_count(logical=False)} 核、{psutil.cpu_count()} 线程，可见内存 {memory:.2f} GiB。
所有 Phase 4 求解共享一个提交锁，同时检查已运行的 RSoft 原生进程。
Windows Job Object 将求解器限制在 16 个逻辑处理器并使用低于正常优先级。
FullWAVE 默认 4 个 MPI rank，每 rank 1 线程。BeamPROP 使用 2 线程。

预计整机占用 ≤75% 且 CPU 低于 85% 才能启动。持续超过 80% 达 20 秒时停止当前求解并保存中断记录。启动超时记为资源延期。

已结束成功 {counts['SUCCESS']} 次，失败 {counts['FAILED']} 次，中断 {counts['INTERRUPTED']} 次，资源延期记录 {len(deferred)} 个。整机内存采样峰值 {peak:.1f}%。

{runtime_table}

[逐任务采样和时长](logs/executions.csv)
"""


def reports(angles,routes,schemes):
    board=json.loads((ROOT/"board_summary.json").read_text())
    norm=json.loads((ROOT/"01_power_normalization/assessment.json").read_text())["registered_phase3_control"]
    aperture=sorted((float(r["aperture_um"]),float(r["simpson_db"])) for r in
                    table(ROOT/"01_power_normalization/straight_quadrature_audit.csv")
                    if float(r["grid_um"])==.1 and r["magnetic_half_step_trial"]=="1")
    aperture_list="、".join(f"{size:g} μm 对应 {value:+.5f} dB" for size,value in aperture)
    mapped=table(ROOT/"crossing_event_mapping.csv")
    event_gap=min(float(r["nearest_source_event_mm"]) for r in mapped if r["nearest_source_event_mm"])
    transition_gap=min(float(r[g]) for r in mapped for g in ("nearest_transition_a_mm","nearest_transition_b_mm") if r[g])
    gap_factor=min(float(r["nearest_source_event_mm"])*1000*math.sin(math.radians(float(r["angle_deg"])))/7
                   for r in mapped if r["nearest_source_event_mm"])
    narrow=ROOT/"04_geometry_mapping/minimum_angle_curvature_control.csv"
    narrow_results=table(narrow) if narrow.is_file() else []
    narrow_summary="最小角 R15 圆弧配对尚缺完整的原生记录。"
    if narrow_results:
        count=len({r["grid_um"] for r in narrow_results})
        peak=max(abs(float(r["difference_il_db"])) for r in narrow_results)
        narrow_summary=f"最小角事件 581 的 {count} 组网格配对最大插损差为 {fmt(peak,6)} dB，仅用于对应的浅角同号曲率几何。"
    a_counts={}
    for s in SCOPES:
        a_counts[s]=sum(v for k,v in board["coverage"].items() if k.startswith(f"{s}_xt_") and
                        k.endswith(("actual_event","direct_angle","controlled_interpolation","engineering_proxy")))
    cr=[(r["geometry"],r["events"],fmt(r["min_angle_deg"]),fmt(r["fund_loss_mean"]),fmt(r["fund_loss_p95"]),
         fmt(r["fund_loss_max"]),fmt(r["guided_loss_mean"]),fmt(r["fund_worst_pair_covered_db"]),
         r["fund_xt_inbound_covered_n"]) for r in schemes]
    seq=markdown(["方案","交叉","最小角 °","基模均值 dB","基模 P95 dB","基模最大 dB",
                  "全导模均值场景 dB","已覆盖基模最坏对 dB","有串扰值线路"],cr)
    write("POWER_NORMALIZATION_REPORT.md",f"""# FullWAVE 绝对功率校准

复用了 Phase 3 的时谐 E/H、FemSIM 六矢量参考和同配置匹配直线。以传播方向定义横截面，旋转实验室坐标的电、磁分量，半域按极性和轴性向量的镜像奇偶性重建。按前、后行波分别求解有限孔径的功率 Gram 系统。积分为 Re(E × H*)/2 的法向分量。

0.10 μm 直波导的原生通量比为 {float(norm['native_flux_ratio']):.8f}。8 μm 半孔径、磁场半时间步试验下，复场梯形与 Simpson 积分得到 {fmt(norm['trapezoid_db'],7)} 和 {fmt(norm['simpson_db'],7)} dB，正交六模前向投影为 {fmt(norm['projected_forward_db'],7)} dB。改积分权重只改变约 3×10⁻⁶ dB，剩余误差涉及功率参考、空间采样及孔径。

半孔径控制为 {aperture_list}。现有原生导出将分量标注在同一端口坐标上，缺少分量逐一对应的原始 Yee 采样坐标。空间错位分量无法从这批导出独立分离。

原生六模入射/输出参考仍有约 1.014 的匹配直线透射比。Phase 3 同域结构的独立复场六模插损 0.02962 dB，原生配对候选 0.03288 dB，可作为相对附加损耗情景。独立复场侧口处于空白背景附近。全导模绝对 FullWAVE 串扰保留待校准。
能量比较使用原始比值。各孔径、相位试验与积分方法见 [复场积分审计](01_power_normalization/straight_quadrature_audit.csv)。
""")
    write("CROSSING_CROSSTALK_REPORT.md","""# 交叉串扰对照

7×7 μm 法向芯区。P3 和 P4 是同一入射的两个独立方向。BeamPROP 仅提供前向输出。斜交 FullWAVE 保留配对空白、尾窗差和两个支路的线性功率。对有效入射，候选信号须高于背景 10 dB。

45° 0.10 μm 的 P3 基模候选约 −66.96 dB。同时间步从 0.12 μm 细化后变化约 1.33 dB。P4 数值分辨线约 −77.07 dB。
90° 在 0.10 μm 的 −88.42 dB 是分辨线，记录为 D。既有 0.12 μm 时间对照保持冻结。
新增 15°、25°、30° 的 BeamPROP 对照用于检验网格、传播步长与窗口。BeamPROP 的全导模口径为同偏振标量导模功率之和。35° 与 40° 的宽角结果用于有限精度前向代理。

[原生与继承的逐算例数据](02_crossing_crosstalk/native_and_inherited_evidence.csv)

![角度和串扰](figures/angular_crosstalk.png)
""")
    write("FINAL_CROSSING_DATABASE_REPORT.md",f"""# 交叉数据库

结果包含 21 个目标角度、基模和六模相对插损、两个独立支路、线性功率、背景、分辨线、跨设置变化与数据来源。相邻有效角度的串扰在功率域插值，插损在 dB 域插值。未分辨点会阻断对应端口的串扰插值。

| 状态 | 定义 |
|---|---|
| A | 设定的多网格及独立数值控制满足目标 |
| B | 有限精度候选，具体插值类型由方法字段给出 |
| C | 有独立证据的物理或数值上界，本轮没有合格实例 |
| D | 低于本配置分辨能力，严格物理上界待定 |
| E | 无合格输入 |

[21 角度表](crossing_database_final.csv) · [G4 定向事件映射](crossing_event_mapping.csv)

G4 的最低角约 5.154°。{narrow_summary} 高频角群集中在 60°–65°。同一路线相邻交叉最短间隔 {fmt(event_gap,4)} mm，最小局部间隔与 7 μm 芯宽投影长度之比为 {fmt(gap_factor,2)}。交叉至升降段最小间隔 {fmt(transition_gap,4)} mm。上述距离用于风险筛选，独立单元近似仍保留为工程假设。

![角度和插损](figures/angular_loss.png)
""")
    f,g=board["fund_loss"],board["guided_loss"]
    count_table=markdown(["口径","平均 dB","中位 dB","P95 dB","P99 dB","最小 dB","最大 dB"],
                         [(label,*[fmt(s.get(k)) for k in ("mean","median","p95","p99","min","max")])
                          for label,s in (("基模",f),("全导模相对配对场景",g))])
    write("BOARD_OPTICAL_PERFORMANCE.md",f"""# G4 整板光学性能

1024 条波导、20 个物理高度、1283 个横交事件、1221 个无序线路对和 1950 段完整升降。工程损耗为传播、平面弧数值包络、冻结升降损耗和局部交叉插损之和。升降内部曲率接头与辐射已包含在冻结值中。

{count_table}

相较 Phase 3，主要变化是平面弧包络进入总量、交叉插损按同一 21 角度口径在五方案间映射，并更新可用的局部曲率修正。全导模损耗汇总假设匹配直通比值抵消参考尺度误差。

2566 个有向事件中，基模直接串扰有功率值 {a_counts['fund']} 个，全导模有 {a_counts['guided']} 个。矩阵行是单独激励源，列是受扰输出。每个事件使用两段路径的 0.05 dB/cm 名义衰减，再在线性功率域叠加。逐路 CSV 分别记录单输入的多输出和等功率独立多输入的累计量，同相敏感性作为单独数组。

与 Phase 3 的 306 / 312 个事件相比，基模 / 全导模的功率覆盖变化为 {a_counts['fund']-306:+d} / {a_counts['guided']-312:+d}。新增全波候选提高部分基模覆盖。正向标量代理范围和 D 类断点规则更严格，旧的宽角或跨分辨线插值有一部分退出功率统计。基模 / 全导模矩阵有 {board['fund_xt_complete_pairs']} / {board['guided_xt_complete_pairs']} 个已完整映射的有向交叉线路对。

缺失系数和未建模路径采用 NaN，逐对保存已覆盖小计、完整估计、采样敏感性、交叉与数据有效掩码。没有可确认的严格物理上界时，数值分辨线仅出现在事件表。可用的相邻层并行直段采用实际重叠长度和冻结的标量耦合系数，结果是单独的相位匹配场景。圆弧、升降、同层近邻和多级路径仍缺完整输入。完整相干或非相干多模级联的输入状态待补。

[逐路数据](board_per_route_final.csv) · [直接串扰矩阵](board_direct_crosstalk_matrix.npz) · [有效性掩码](board_crosstalk_validity_mask.npz) · [覆盖率](05_board_prediction/coverage.csv)

![损耗分布](figures/board_loss_and_contributions.png)

![直接串扰与覆盖率](figures/matrix_and_coverage.png)
""")
    g7=next(r for r in schemes if r["geometry"]=="G7")
    g4=next(r for r in schemes if r["geometry"]=="G4")
    band=lambda row: f"{fmt(row['fund_mean_stress_lo_db'])}–{fmt(row['fund_mean_stress_hi_db'])} dB"
    overlap=max(float(r["fund_mean_stress_lo_db"]) for r in (g4,g7))<=min(
        float(r["fund_mean_stress_hi_db"]) for r in (g4,g7))
    overlap_note="两组均值压力区间重叠，工程中心值的差异尚不足以确定稳健排名。" if overlap else "两组区间在此压力设置下分离。"
    write("SCHEME_COMPARISON_REPORT.md",f"""# 五个冻结布线方案比较

各方案经解析直线和圆弧相交重建核对。使用相同材料、角度表及损耗表达式。可变半径的平面弧按实际半径匹配冻结的数值包络，介于两组半径时采用相邻样本较大的包络系数作为场景。升降仅使用已校准的 R15 高度数据。

{seq}

在共同局部损耗场景下，G4 与 G7 平均基模工程损耗分别为 {fmt(f['mean'])} 和 {fmt(g7['fund_loss_mean'])} dB，G4 较低。此差异包含交叉次数、交叉角度与路径构成。两方案的待测串扰方向和角度覆盖不同，最坏单对与累计串扰的可靠排序仍缺证据。表列最坏值仅针对已有功率值的线路对。

采样变化与补充压力情景给出 G4 均值 {band(g4)}、G7 均值 {band(g7)}。{overlap_note} 对缺少误差估计的交叉，压力情景采用 ±0.005 dB，并叠加已观测曲率差。该设定用于判断模型敏感性，实际数值误差仍依赖缺失的角度和方向校验。

45° 硬约束的普遍光学依据仍不足。现有证据支持用连续角度代价，并以局部插损和方向串扰开展联合工程优化。缺口和敏感性应进入目标评价。

[方案数据](scheme_comparison.csv)

![方案的工程损耗](figures/scheme_comparison.png)
""")
    write("CPU_RESOURCE_REPORT.md",resource_text())
    write("FINAL_EXPERIMENT_REPORT.md",f"""# RSoft Phase 4 科研汇总

冻结 1310 nm、7×7 μm 阶跃芯区、折射率 1.5065/1.5000、R15、层距 50 μm、传播 0.05 dB/cm 和 RSoft 2020.03 CPU。
Phase 3 来源为 bf64cb69f541ba3f602c322b0c00fcf11c4bca04。

| 项目 | 证据与状态 |
|---|---|
| 传播、模式、平面弧辐射 | 冻结 Phase 1 至 3 的参数、模式及数值包络 |
| 曲率接头与完整双圆弧升降 | 冻结 10 组高度；整板仅累加完整升降 |
| 平行及层间耦合 | 复用冻结系数，并以实测几何重叠长度构建直段场景 |
| FullWAVE 功率 | 既有复场重处理，绝对六模校准仍有残差 |
| 插损和串扰 | 21 角度及 P3/P4 方向证据，按 A 至 E 标记 |
| 实际几何 | 2566 个有向事件、解析局部曲率、沿程位置及数据来源 |
| 整板 | 1024 路工程预算和带掩码的直接串扰矩阵 |
| 布线方案 | 五方案统一工程损耗情景，串扰按覆盖范围解释 |

[冻结数据审计](00_baseline_audit/source_audit.json) · [归一化](POWER_NORMALIZATION_REPORT.md) ·
[交叉数据库](FINAL_CROSSING_DATABASE_REPORT.md) · [整板](BOARD_OPTICAL_PERFORMANCE.md) · [方案对照](SCHEME_COMPARISON_REPORT.md)
""")
    write("README.md","""# RSoft 光学验证 Phase 4

- [科研汇总](FINAL_EXPERIMENT_REPORT.md)
- [功率归一化](POWER_NORMALIZATION_REPORT.md)
- [交叉串扰](CROSSING_CROSSTALK_REPORT.md)
- [交叉数据库](FINAL_CROSSING_DATABASE_REPORT.md)
- [整板性能与矩阵](BOARD_OPTICAL_PERFORMANCE.md)
- [五方案比较](SCHEME_COMPARISON_REPORT.md)
- [CPU 与内存](CPU_RESOURCE_REPORT.md)
- [复现](REPRODUCTION.md)
- [Manifest](MANIFEST.json)
""")
    write("reports/INDEX.md","[报告入口](../README.md)")


def main():
    angles,routes,schemes=[table(ROOT/name) for name in
                          ("crossing_database_final.csv","board_per_route_final.csv","scheme_comparison.csv")]
    figures(angles,routes,schemes)
    reports(angles,routes,schemes)


if __name__=="__main__":
    main()
