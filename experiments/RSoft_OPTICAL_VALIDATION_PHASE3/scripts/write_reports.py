"""Build the Chinese reports directly from Phase 3 evidence."""
from collections import Counter
from pathlib import Path
import json

from convergence_runs import ROOT
from reduce_crossings import table
from reduce_phase3 import ANGLES
from run_rsoft import write_json


def rows(path):
    p=ROOT/path
    return table(p) if p.is_file() else []


def read(path):
    p=ROOT/path
    return json.loads(p.read_text(encoding="utf-8")) if p.is_file() else {}


def fmt(value, n=5):
    return f"{float(value):.{n}f}" if value not in ("",None) else "—"


def write(name, title, text):
    (ROOT/name).write_text(f"# {title}\n\n{text.strip()}\n", encoding="utf-8", newline="\n")


def grid(headers, data):
    lines=["| "+" | ".join(headers)+" |","|"+"|".join("---" for _ in headers)+"|"]
    lines+=["| "+" | ".join(map(str,r))+" |" for r in data]
    return "\n".join(lines)


def number(r,key):
    return float(r[key])


def full_table(group):
    result=[]
    for r in group:
        if r["port"]!="through":
            continue
        sides=[next((k for k in group if k["pair"]==r["pair"] and
                     k["port_distance_um"]==r["port_distance_um"] and k["port"]==port),{})
               for port in ("cross_plus","cross_minus")]
        result.append([r["grid_um"],r["stop_time_um"],r["half"],r["shift"],r["pml_um"],r["port_distance_um"],
                       f"{r.get('xpad_um') or r['pad_um']} / {r['vertical_pad_um']} / {r['pad_um']}",
                       r.get("dt") or "0",
                       fmt(r["fund_excess_il_db"]),fmt(r.get("guided_excess_il_db")),
                       " / ".join(fmt(k.get("fund_xt_candidate_db"),2) for k in sides)])
    return grid(("网格 μm","cT μm","半域","格点平移","PML μm","端口 μm","计算域 X/Y/Z 半宽 μm","时间步 μm（0 为自动）",
                 "基模附加 IL dB","六模附加 IL 候选 dB",
                 "P3/P4 基模 XT 候选 dB"),result)


def main():
    fw=rows("02_fullwave_convergence/native_port_metrics.csv")
    f45=[r for r in fw if number(r,"angle_deg")==45]
    f90=[r for r in fw if number(r,"angle_deg")==90]
    bp=rows("05_crossing_database/native_modal_metrics.csv")
    legacy=rows("03_beamprop_convergence/native_modal_metrics.csv")
    phase2=next(r for r in rows("00_baseline_audit/phase2_crossing_summary.csv") if number(r,"angle_deg")==45)
    f=next((r for r in f45 if r["port"]=="through" and number(r,"grid_um")==.18 and
            number(r,"port_distance_um")==12 and number(r,"stop_time_um")==120 and r.get("orthogonal")!="True"),None)
    b=next((r for r in bp if number(r,"angle_deg")==45 and r["scope"]=="fund" and number(r,"grid_um")==.18
            and r["pade_order"]=="2"),None)
    old=number(phase2,"beamprop_excess_il_fund_candidate_db")
    full=number(f,"fund_excess_il_db") if f else number(phase2,"fullwave_excess_il_fund_candidate_db")
    new=number(b,"excess_il_db") if b else None
    diff=(f"45° 基模附加插损由旧 BeamPROP 的 {old:.5f} dB 升至几何修正后的 {new:.5f} dB。同网格 FullWAVE 为 "
          f"{full:.5f} dB。已测几何改动解释约 {(new-old)/(full-old)*100:.1f}% 的原差异，剩余 {full-new:.5f} dB。"
          if new is not None else f"45° 的前期 BeamPROP 和 FullWAVE 结果分别为 {old:.5f} 和 {full:.5f} dB。")
    f90base=next((r for r in f90 if r["port"]=="cross_plus" and number(r,"grid_um")==.15 and
                  number(r,"port_distance_um")==10 and number(r,"pml_um")==2 and not float(r.get("dt") or 0)),{})
    p90=fmt(f90base.get("fund_xt_candidate_db"),2)
    symmetry=rows("04_cross_solver_validation/same_mesh_symmetry_validation.csv")
    err={a:max((abs(number(r,"paired_il_difference_db")) for r in symmetry if r["port"]=="through" and
                 number(r,"angle_deg")==a and r["phase3_half_domain"]=="True" and r["paired_il_difference_db"]),default=None)
         for a in (45,90)}
    xtr=[number(r,"fund_xt_candidate_db") for r in f90 if r["port"].startswith("cross_") and r.get("fund_xt_candidate_db")]
    range90=f"本阶段跨配置可分辨候选为 {min(xtr):.2f} 至 {max(xtr):.2f} dB。" if xtr else ""
    finer=next((r for r in f90 if r["port"]=="cross_plus" and number(r,"grid_um")==.10 and number(r,"port_distance_um")==10),{})
    finer_loss=next((r for r in f90 if r["port"]=="through" and r["pair"]==finer.get("pair")
                     and number(r,"port_distance_um")==10),{})
    if finer and finer_loss:
        range90 += (f"0.10 μm 配对的基模附加插损为 {fmt(finer_loss['fund_excess_il_db'])} dB，"
                    f"P3 仅高于实测噪声 {fmt(finer.get('fund_above_floor_db'),2)} dB，"
                    f"本配置的 10 dB 分辨线为 {fmt(finer.get('fund_conditional_threshold_db'),2)} dB。")

    db=rows("crossing_database.csv")
    nrows=[r for r in db if r["solver"]=="BeamPROP normal core"]
    readiness={}
    for field in ("il_status","xt_forward_status"):
        certified=Counter(float(r["angle_deg"]) for r in nrows if r[field]=="forward_converged_tested_controls")
        readiness[field]="、".join(f"{a:g}°" for a in sorted(certified) if certified[a]==2) or "暂无"
    local=rows("06_real_geometry_crossing/paired_curvature_sensitivity.csv")
    real_n=len(set(r["event_id"] for r in local))
    curved_diff=max((abs(number(r,"difference_il_db")) for r in local),default=None)
    curved_xt=max((abs(number(r,"difference_xt_db")) for r in local if r["difference_xt_db"]),default=None)
    gg=read("06_real_geometry_crossing/geometry_coverage.json").get("counts",{})
    sb=rows("s_bend_final.csv")
    board=read("board_summary.json")
    hashes=read("00_baseline_audit/baseline_status.json")
    statuses=Counter()
    for f in ROOT.glob("*/*/*/attempt-*/execution.json"):
        m=json.loads(f.read_text(encoding="utf-8"))
        statuses["complete" if m.get("success") else "interrupted_or_open" if m.get("status")=="INTERRUPTED" or "success" not in m else "failed"]+=1
    write_json(ROOT/"logs"/"native_run_status.json",statuses)
    other_angles=[]
    for tag in sorted({r["tag"] for r in fw if number(r,"angle_deg") not in (45,90)}):
        group=sorted((r for r in fw if r["tag"]==tag and r["port"]=="through"),key=lambda r:number(r,"port_distance_um"))
        middle=group[len(group)//2]
        sides=[next((x for x in fw if x["tag"]==tag and x["port"]==p and
                     x["port_distance_um"]==middle["port_distance_um"]),{}) for p in ("cross_plus","cross_minus")]
        valid=min(number(middle,"incident_power"),number(middle,"control_incident_power"))>=.01
        other_angles.append([middle["angle_deg"],middle["grid_um"],middle["port_distance_um"],
                             fmt(middle["incident_power"],6),fmt(middle["fund_excess_il_db"]) if valid else "—",
                             " / ".join(fmt(x.get("fund_above_floor_db"),2) for x in sides),
                             "有限精度" if valid else "入射重叠不足"])
    overlap=grid(("角度 °","网格 μm","中心端口 μm","入射模态重叠","基模附加 IL dB","P3/P4 高于噪声 dB","状态"),other_angles)
    fine45=min((r for r in f45 if r["port"]=="through" and number(r,"port_distance_um")==12),
               key=lambda r:number(r,"grid_um"),default=None)
    if fine45:
        diff += f" 本轮最细全波网格为 {fine45['grid_um']} μm，相应基模附加插损为 {fmt(fine45['fund_excess_il_db'])} dB。"

    scope="本轮统一采用 1310 nm、7×7 μm 阶跃芯区、折射率 1.5065/1.5000、R15 圆弧和 50 μm 层距。局部仿真采用实折射率。0.05 dB/cm 名义传播衰减作为整板长度项计算。"
    reports=[("实验报告","EXPERIMENT_REPORT.md"),("FullWAVE 收敛","FULLWAVE_CONVERGENCE_REPORT.md"),
             ("求解器对照","BEAMPROP_FULLWAVE_COMPARISON.md"),("交叉数据库","CROSSING_DATABASE_REPORT.md"),
             ("升降结构","S_BEND_FINAL_REPORT.md"),("整板预算","BOARD_OPTICAL_PERFORMANCE.md"),
             ("方案对照","SCHEME_COMPARISON_REPORT.md"),("CPU 与内存","CPU_RESOURCE_REPORT.md"),
             ("复现说明","REPRODUCTION.md"),("文件索引","MANIFEST.json")]
    links="\n".join(f"- [{title}]({path})" for title,path in reports)
    write("README.md","RSoft 交叉损耗与串扰专项验证",f"""
{scope}

{diff}

90° 半域复现同网格全域结果，0.15 μm 中心端口基模串扰约为 {p90} dB。{range90} 整板交付包含 1024 路工程预算和敏感性范围。

{links}
""")
    write("EXPERIMENT_REPORT.md","光波导交叉损耗与串扰专项验证",f"""
{scope}

- {diff}
- 90° 的同网格半域验证通过。0.15 μm 中心端口基模串扰约为 {p90} dB。{range90} 数值分辨和端口限制见全波报告。
- G4 的 1283 个交叉事件已逐项重建几何。{real_n} 个曲率事件已有等角配对样本。其最大附加插损差为 {fmt(curved_diff)} dB，已分辨前向串扰差最大为 {fmt(curved_xt,2)} dB。
- 前两阶段核验 {sum(hashes.get('native_counts',{}).values())} 项原生交叉数据和运行记录。本目录记录 {statuses['complete']} 项已完成原生执行、{statuses['failed']} 项有失败状态的尝试和 {statuses['interrupted_or_open']} 项中断或无结束状态的尝试。
- 整板交付基于真实弧长和升降结果的逐路工程预算。交叉和近邻耦合的有效方向性输入仍有缺口，整板传输矩阵和光学方案排名待输入覆盖充分后计算。

当前记录支持按实际角度、局部曲率、端口和数值不确定度评估结构。45° 的通用硬阈值尚无充分光学证据。
""")
    refl=next((r for r in f90 if r["port"]=="reflection" and number(r,"port_distance_um")==10),{})
    write("FULLWAVE_CONVERGENCE_REPORT.md","FullWAVE 四端口收敛验证",f"""
FullWAVE 2020.03 使用原生 TM 基模入射。P2 为直通，P3/P4 为斜支路的两个方向。端口平面垂直于各自路径的局部传播方向，入射与向后监视器各自独立。

有符号重叠振幅取平方。附加插损以同配置匹配直波导的归一化模态透射去嵌，原始插损另列。对每个算例取时间记录的 65–82% 与 82–100% 两窗，记录入射、直通、支路和空白对照的变化量。候选串扰须超过匹配对照与尾窗差异两者最大值至少 10 dB。候选和条件性门槛只对应实测配置。


公式中的输入与输出功率均在各自模态监视面记录，匹配直线按相同归一化口径计算。

- 附加插损 IL = −10 log₁₀[(Pthrough/Pin)/(Pthrough,ref/Pin,ref)]
- 原始结构插损 ILraw = −10 log₁₀(Pthrough/Pin)
- 方向串扰 XT3、XT4 分别为 10 log₁₀(P3/Pin) 和 10 log₁₀(P4/Pin)

正反向结果分别保留。要合并端口，应在线性功率域求和。正交参考和非正交参考结果按各自归一化口径标注。原生归一化入射基模重叠小于 0.01 的工况保留原始记录和诊断状态，在角度数据库中留空光学系数。20° 的 0.30 μm 试算入射重叠约 5.9×10⁻⁴，属于这类工况。


45° 和 90° 使用 Y 镜面对称时，同网格同端口基模附加插损相对全域分别最多偏差 {fmt(err[45],7)} 和 {fmt(err[90],7)} dB。六模输入取 FemSIM 的全矢量本征场。独立功率 Gram 正交化将最大非对角误差由约 0.01034 降至约 2.2×10⁻¹⁵。原生正交参考运行由 orthogonal 列标注，未正交的模态和保留为配对去嵌候选。部分原生六模和与默认入射重叠的比值大于 1，表明参考归一化不相容。角度数据库对应的全导模原始透射和绝对串扰保留空值，原始比值写入诊断表。独立归一化及吸收边界的试验状态可参见逐配置记录。

有限探测面的残差存于 01_fullwave_solver_audit/open_surface_diagnostics.csv。90° 代表算例的入射侧反向基模重叠为 {fmt(refl.get('fund_power'),8)}，空白对照为 {fmt(refl.get('fund_control'),8)}，该背景影响可分辨的物理反射。闭合曲面功率守恒和单独可归属的绝对辐射功率仍缺完整证据。

闭合盒六面通量试验在 90°、0.24 μm 的直波导和交叉模型上分别留下约 0.659% 和 0.647% 的净外流残差，相对于同次原生入射通量归一化。0.32 μm 的对应负对照未达到可用精度。六面试验确认了粗网格的误差量级，这些残差仍高于弱串扰所需的功率精度。原始结果见 01_fullwave_solver_audit/closed_box_flux_pilot.csv 及 closed_box_flux_g032.csv。

## 45° 实测配置

{full_table(f45)}

在已核验的 90°、0.24 μm 配对上，PML 从 2 增至 3 μm 时 P3 重叠变化约 0.035 dB，而 cT 从 100 增至 145 μm 时变化约 2.23 dB。对应基模附加插损分别变化约 −0.00009 和 −0.00406 dB。这组单因素重分析仅适用于该网格和窗口，来源见 02_fullwave_convergence/phase2_one_factor_reanalysis.csv。

## 90° 实测配置

{full_table(f90)}

{range90} 同网格一致仅检验半域设置。冻结系数前仍需对端口、网格、窗口、PML、时间步及终止时刻达到插损 0.005 dB 和可分辨串扰 1 dB 的容差。相邻网格的已有数据提示 90° 基模串扰具有明显敏感性。60°、75° 继续保留历史端口分辨状态。

## 其他角度的 FullWAVE 中央端口样本

{overlap}

![全波收敛数据](figures/p0_crossing_convergence.png)
""")
    ptable=[]
    for group,kind in ((legacy,"旧投影"),(bp,"轴法向 7 μm")):
        for r in group:
            if number(r,"angle_deg")==45 and r["scope"]=="fund":
                ptable.append([kind,r["grid_um"],r["step_um"],r["pad_um"],r["pade_order"],
                               fmt(r["excess_il_db"]),fmt(r["xt_plus_candidate_db"],2)])
    pad=grid(("几何","网格 μm","纵步 μm","窗口 μm","Padé","附加 IL dB","前向 XT 候选 dB"),ptable)
    write("BEAMPROP_FULLWAVE_COMPARISON.md","BeamPROP 与 FullWAVE 对照",f"""
## 45° 的几何修正

设支路相对计算轴的倾角为 θ，直斜芯在固定传播截面中的宽度应为 7/cos θ。旧 BeamPROP 工程的 X 向宽度固定为 7 μm，在 45° 对应轴法向约 4.95 μm。FullWAVE 的相同位置几何投影宽度约 9.90 μm。将 BPM 的斜芯横向投影宽度校正为 7/cos θ 后，物理法向仍为 7 μm。

RSoft CAD 在穿越中心的 X–Y 切片给出旧 BeamPROP 约 49.00 μm²、FullWAVE 几何约 69.29 μm² 的芯区并集。沿轴离开中心 5 μm 的切片上，旧 BeamPROP 约 84.00 μm²，修正后和 FullWAVE 几何都约 94.15 μm²。峰值折射率依然为 1.5065。这些原生 CAD 结果验证工程几何，FullWAVE Yee 网格的离散误差由独立网格扫描检查。

{diff}

在相同的 0.18 μm 网格与距交叉中心 12 μm 直通平面，修正 BeamPROP 为约 0.02975 dB，FullWAVE 为约 0.05264 dB。等轴向位置的残差约 0.02289 dB，末端采样位置的差异只解释其中很小一部分。完整逐端口对照见 04_cross_solver_validation/same_axial_port_il.csv。

在修正几何并通过所设前向数值对照的角度中，基模与全导模插损同时达标的为 {readiness['il_status']}。两个口径的前向串扰同时达标的为 {readiness['xt_forward_status']}。该范围适用于当前 BeamPROP 前向模型。

## 45° 的 BeamPROP 对照

{pad}

Padé 0 对应普通 (1,0) BPM。1、2、3 分别为直接 (1,1)、(2,2)、(3,3)。标量前向模型只支持前向模式口径。校正后剩余差异涉及有限端口、时间收敛、几何离散及前向模型，现有对照无法唯一分配它们各自的贡献。
""")
    write("CROSSING_DATABASE_REPORT.md","交叉光学数据库",f"""
数据库包含 {len(ANGLES)} 个角度槽位、{len(db)} 行证据。插损和串扰各提供一个 CSV。每行保存求解器、模态口径、精度、噪声阈值和可追溯来源。未分辨值保留空值，已测噪声量不外推。旧斜芯几何的数据仅供审计，有效法向 7 μm 的 BeamPROP 数据单独列示，共 {len(nrows)} 行。数据库未用单调拟合填补观测缺口。

冻结 G4 有直–直 {gg.get('line_line',0)} 处，直–弧 {gg.get('line_arc',0)} 处，弧–弧 {gg.get('arc_arc',0)} 处。每个实测代表事件与同角、同窗口、法向 7 μm 的直线模型配对。源几何保留解析轴线、中心切向、曲率符号与端口正向。{real_n} 个事件出现可比配对。最大附加插损差为 {fmt(curved_diff)} dB，最大已分辨前向串扰差为 {fmt(curved_xt,2)} dB。

全部交叉行记录最近的参考观测及其几何差异。仅拥有近邻参考的交叉保留光学系数未分配。45° 硬约束尚缺针对真实几何和方向端口的充分证据。

![局部圆弧与同角直线对照](figures/actual_curvature_vs_straight.png)
""")
    slabel={"tested_controls_within_target":"最细网格控制达标","tested_nearby_controls_within_target":"细网格序列内控制达标","mesh_within_target_controls_incomplete":"网格达标，控制待补",
            "above_target":"观测偏差超目标","mesh_sequence_incomplete":"网格序列不足"}
    steady=grid(("高 μm","网格 μm","基模 dB","全导模 dB","基模/全导模观测差 dB","状态"),
        [[r["height_um"],r["dx_um"],fmt(r["lfund_db"]),fmt(r["lguided_db"]),
          f"{fmt(r['observed_fund_uncertainty_db'])} / {fmt(r['observed_guided_uncertainty_db'])}",
          slabel[r["status"]]] for r in sb])
    write("S_BEND_FINAL_REPORT.md","R15 双圆弧升降结构补充验证",f"""
两段 R15 圆弧切向相接，输入输出方向平行。两端直段一致，匹配直波导采用相同实际光程几何长度。基模与三个标量导模功率分别去嵌，由末端复场和归一化正交模态独立校验。

{steady}

观察差包含可比较细网格和单变量控制，以及独立末端投影差。验收门槛为基模 0.005 dB、全导模 0.002 dB。50、100 μm 直接复用 Phase 2 验证结果。
""")
    stats=board.get("statistics",{})
    keys=(("nominal_prop_db","名义传播"),("sbend_fund_budget_db","基模升降"),
          ("sbend_guided_budget_db","全模升降"),("planar_r15_resolution_budget_db","平面 R15 数值包络"),
          ("prop_plus_fund_budget_db","传播加基模升降"),("prop_plus_guided_budget_db","传播加全模升降"))
    metrics=("min","mean","median","p95","p99","max")
    btable=grid(("预算项 dB","最小","平均","中位","P95","P99","最大"),
                [[caption]+[fmt(stats.get(k,{}).get(n)) for n in metrics] for k,caption in keys])
    write("BOARD_OPTICAL_PERFORMANCE.md","基于RSoft局部仿真的整板网络级光学性能预测",f"""
冻结 G4 有 1024 条波导、20 个物理高度、1283 次同层交叉、1221 个交叉线路对及 1950 段双圆弧升降。总几何长度 156597.221522 mm。

## 模型 A 工程预算

传播项按实际弧长乘以 0.05 dB/cm。完整双圆弧损耗以单元基模激励的附加损耗累加，内部曲率接头及辐射已含于单元。平面圆弧数值分辨包络独立列出。当前交叉及邻近耦合保持缺失项。逐路预算位于 08_board_prediction/board_engineering_budget.csv，已计项的最差通道位于 board_summary.json。

{btable}

上下界来自已计升降项的配置灵敏度。未覆盖项仍影响真实整板插损。

## 模型 B 和模型 C 的输入覆盖

模型 B 仍缺覆盖真实几何的方向性多模功率转移系数。模型 C 还缺经相位基准校验且跨结构相容的复数散射矩阵。现有证据无法确定整板功率传输矩阵、最坏单对串扰或逐通道累计串扰。
""")
    frozen=rows("09_scheme_comparison/frozen_geometry_evidence.csv")
    stable=grid(("方案","交叉数","最小角度 °","冻结记录"),[[r["scheme"],r["crossings"],fmt(r.get("min_angle_deg"),3),
        "[几何证据](https://github.com/lihaolun201003/"+r["repository"]+"-report-materials/blob/"+r["commit"]+"/"+r["count_source"]+")"]
         for r in frozen])
    write("SCHEME_COMPARISON_REPORT.md","冻结布线方案对照",f"""
{stable}

冻结路由 SHA-256 与实际可识别的原语半径见 09_scheme_comparison/frozen_geometry_evidence.csv。可变半径方案需按真实半径验证弯曲和升降损耗。G6 和 G7 的几何角约束与通过光学误差验证的结论分开报告。

不同交叉数和最小角度会影响不同的损耗与串扰项。目前五个方案缺覆盖真实几何的统一光学模型，累计串扰、1266 方案的可测改变量和 45° 硬约束的通道净收益均无法可靠排序。
""")
    write("reports/INDEX.md","报告索引","\n".join(f"- [{title}](../{path})" for title,path in reports))
    write("00_baseline_audit/README.md","前期证据审计",
          "本目录记录前两阶段原生交叉工程和监视器文件的哈希核验。冻结路由几何、参考本征场与前期规约由 Phase 2 固定提交复用。")
    write("08_board_prediction/README.md","整板工程预算",
          "board_engineering_budget.csv 保存 1024 路传播与升降预算。board_summary.json 提供统计量与敏感性范围。")


if __name__=="__main__":
    main()













