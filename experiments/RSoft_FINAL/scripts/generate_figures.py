"""Render the RSoft final figures from existing evidence without a solver."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as colors
import matplotlib.font_manager as fonts
import matplotlib.lines as lines
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd

FINAL = Path(__file__).resolve().parents[1]
FIGURES = FINAL / "figures"
DATA = FIGURES / "data"
P2 = FINAL.parent / "RSoft_OPTICAL_VALIDATION_PHASE2"
P3 = FINAL.parent / "RSoft_OPTICAL_VALIDATION_PHASE3"
P4 = FINAL.parent / "RSoft_OPTICAL_VALIDATION_PHASE4"
DPI = 320

INK = "#21364B"
BLUE = "#245E9A"
TEAL = "#118278"
ORANGE = "#B35E17"
PURPLE = "#795399"
GRAY = "#647282"
MUTE = "#EDF2F7"
GRID = "#D5DFEA"
RED = "#9E3430"
PALETTE = [BLUE, TEAL, ORANGE, PURPLE, "#617B43", "#87604A", GRAY, RED]
FIGURE_INDEX = []


def setup(font_path=None):
    if font_path:
        fonts.fontManager.addfont(font_path)
        name = fonts.FontProperties(fname=font_path).get_name()
    else:
        known = {font.name for font in fonts.fontManager.ttflist}
        name = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "SimHei")
                     if f in known), None)
        if not name:
            raise RuntimeError("A CJK font is required. Supply --font with a CJK TTF/TTC/OTF file.")
    plt.rcParams.update({
        "font.family": [name, "DejaVu Sans"], "font.size": 10.5,
        "text.color": INK, "axes.labelcolor": INK, "axes.titlecolor": INK,
        "axes.titlesize": 12.5, "axes.titleweight": "bold", "axes.titlepad": 9,
        "axes.edgecolor": GRID, "axes.spines.right": False, "axes.spines.top": False,
        "axes.grid": True, "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": .65,
        "xtick.color": GRAY, "ytick.color": GRAY, "xtick.major.size": 3, "ytick.major.size": 3,
        "legend.frameon": False, "legend.fontsize": 9,
        "figure.facecolor": "white", "axes.facecolor": "white", "axes.unicode_minus": False,
        "svg.fonttype": "path", "svg.hashsalt": "RSoft_FINAL",
    })


def csv(path):
    return pd.read_csv(path, encoding="utf-8-sig")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def report_path(path):
    return path.relative_to(FINAL.parent.parent).as_posix()


def publish(fig, stem, title, sources, note):
    fig.suptitle(title, color=INK, fontsize=16.5, fontweight="bold")
    fig.savefig(FIGURES / f"{stem}.png", dpi=DPI, metadata={"Title": title})
    vector = FIGURES / f"{stem}.svg"
    fig.savefig(vector, metadata={"Title": title, "Date": None})
    vector.write_bytes(b"\n".join(line.rstrip() for line in vector.read_bytes().split(b"\n")))
    plt.close(fig)
    FIGURE_INDEX.append({"figure": stem, "title": title, "note": note, "dpi": DPI,
                         "sources": [{"path": report_path(p), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
                                     for p in sources]})


def grid(rows=1, cols=1, size=(8.4, 4.3), **kwargs):
    return plt.subplots(rows, cols, figsize=size, layout="constrained", **kwargs)


def card(ax, xy, size, title, detail, fill=MUTE, edge=GRID, header=INK):
    x, y = xy
    w, h = size
    shape = patches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.01,rounding_size=0.02",
                                   edgecolor=edge, facecolor=fill, linewidth=1)
    ax.add_patch(shape)
    ax.text(x + .025, y + h * .72, title, fontsize=12, weight="bold", color=header, va="center")
    ax.text(x + .025, y + h * .38, detail, fontsize=9.5, va="center", linespacing=1.5)


def diagram(size=(9, 4.6)):
    fig, ax = grid(size=size)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    return fig, ax


def arrow(ax, start, end, color=GRAY, style="-|>"):
    ax.annotate("", xy=end, xytext=start, arrowprops={"arrowstyle": style, "color": color,
                                                     "lw": 1.5, "shrinkA": 0, "shrinkB": 0})


def research_framework():
    fig, ax = diagram((9.8, 4.65))
    params = DATA / "study_parameters.json"
    board = P4 / "board_summary.json"
    p = read_json(params)
    card(ax, (.055, .63), (.37, .24), "真实三维布线几何",
         f"{p['channels']} 条线路  ·  {p['board_mm'][0]} × {p['board_mm'][1]} mm²\n"
         "弧长、曲率、升降、定向交叉与平行重叠", "#F1F5FA", "#BCD1E5", BLUE)
    card(ax, (.575, .63), (.37, .24), "局部光学仿真",
         f"波长 {p['wavelength_nm']} nm  ·  法向芯区 {p['core_width_um']} × {p['core_height_um']} μm²\n"
         "本征模、插损与端口串扰及收敛对照", "#EBF5F4", "#B4D8D2", TEAL)
    card(ax, (.575, .325), (.37, .21), "冻结光学数据库",
         "已验收数据、候选值、分辨线与缺失标记", "#EBF5F4", "#B4D8D2", TEAL)
    card(ax, (.055, .325), (.37, .21), "真实几何与数据库映射",
         "匹配真实结构、角度表插值与代理情景", "#F1F5FA", "#BCD1E5", BLUE)
    card(ax, (.055, .04), (.89, .18), "逐路工程损耗与定向串扰预算",
         "输出损耗分布、有效性掩码和压力区间，供光学性能驱动的布线比较")
    for start, end in [((.24, .62), (.24, .545)), ((.76, .62), (.76, .545)),
                       ((.562, .43), (.439, .43)), ((.24, .312), (.24, .23))]:
        arrow(ax, start, end)
    publish(fig, "01_research_framework", "局部光学仿真与整板工程评价框架", [params, board],
            "研究流程示意。整板结果来自局部数据与真实布线几何的工程映射。")


def solver_roles():
    fig, ax = diagram((9.2, 4.45))
    items = [
        ("FemSIM  ·  有限元法（FEM）", "横截面本征模与有效折射率\n曲线坐标弯曲本征模及平行波导超模", "#EBF5F4", "#B4D8D2", TEAL),
        ("BeamPROP  ·  光束传播法（BPM）", "直波导衰减对照、完整升降及小角度交叉\n同偏振标量投影，前向传播口径", "#F1F5FA", "#BCD1E5", BLUE),
        ("FullWAVE  ·  时域有限差分法（FDTD）", "中大角度交叉与双方向端口诊断\n匹配空白、时间窗、边界及绝对功率校准", "#FCF1E7", "#E9C5A4", ORANGE),
    ]
    for y, (title, detail, fill, edge, color) in zip((.68, .37, .06), items):
        card(ax, (.055, y), (.89, .245), title, detail, fill, edge, color)
    publish(fig, "02_solver_roles", "三种 RSoft 求解器的研究任务分工",
            [DATA / "study_parameters.json", P3 / "s_bend_final.csv", P4 / "crossing_database_final.csv",
             DATA / "parallel_supermodes.csv", DATA / "fundamental_mode_field.csv"],
            "方法分工示意。局部求解任务来源于所列证据。")


def fundamental_mode():
    source = DATA / "fundamental_mode_field.csv"
    params = DATA / "study_parameters.json"
    field = csv(source).pivot(index="y_um", columns="x_um", values="sz_native")
    fig, ax = grid(size=(6.6, 5.2))
    values = field.values / field.values.max()
    mesh = ax.contourf(field.columns, field.index, values, levels=np.linspace(0, 1, 41), cmap="magma")
    ax.add_patch(patches.Rectangle((-3.5, -3.5), 7, 7, fill=False, lw=1.2, ls="--", ec="white"))
    ax.set(xlim=(-11.5, 11.5), ylim=(-11.5, 11.5), aspect="equal", xlabel="横向 x（μm）",
           ylabel="横向 y（μm）", title=f"FemSIM  ·  $n_{{eff}}$ = {read_json(params)['fundamental_neff']:.9f}")
    ax.grid(False)
    fig.colorbar(mesh, ax=ax, label="归一化纵向功率通量密度", ticks=np.linspace(0, 1, 6))
    publish(fig, "03_fundamental_mode", "7 × 7 μm 单根直波导的基模模场", [source, params],
            "FemSIM 原生基模一支的纵向 Poynting 通量密度，按显示窗峰值归一化。白色虚线为芯区边界。")


def propagation():
    fit_src = DATA / "propagation_fit.json"
    params = DATA / "study_parameters.json"
    fit = read_json(fit_src)
    alpha = read_json(params)["alpha_db_per_cm"]
    fig, ax = grid(1, 2, (9.2, 3.9))
    length = np.linspace(0, 200, 201)
    ax[0].plot(length, alpha * length / 10, color=BLUE, lw=2.1, label=f"名义输入 {alpha:.2f} dB/cm")
    ax[0].set(xlabel="传播长度（mm）", ylabel="名义传播损耗（dB）", title="设计长度范围")
    ax[0].legend(loc="upper left")
    l_short = np.linspace(0, 2, 50)
    ax[1].plot(l_short, alpha * l_short / 10, color=BLUE, lw=1.5, label="按名义输入计算")
    ax[1].scatter(fit["lengths_mm"], fit["paired_material_increments_db"], s=36, edgecolor=ORANGE,
                  facecolor="white", label="BeamPROP 有损／无损配对", zorder=4)
    ax[1].set(xlabel="传播长度（mm）", ylabel="配对材料增量（dB）", title="短直波导设置验证")
    ax[1].text(.05, .72, f"配对拟合斜率 {fit['slope_db_per_cm']:.5f} dB/cm", transform=ax[1].transAxes)
    ax[1].legend(loc="upper left")
    publish(fig, "04_propagation_loss", "直波导长度与传播损耗", [fit_src, params],
            "右图为仿真设置复核，名义材料衰减系数属于模型输入。")


def planar_bend():
    source = DATA / "bend_arc_envelope.csv"
    data = csv(source)
    fig, ax = grid(1, 2, (9.5, 4.2))
    for i, (angle, rows) in enumerate(data.groupby("angle_deg")):
        ax[0].scatter(rows.radius_mm, rows.max_abs_computed_arc_db, s=28, marker="os^DvP*"[i],
                      color=PALETTE[i], label=f"{angle:g}°")
    ax[0].set(xlabel="弯曲半径（mm）", ylabel="圆弧损耗数值包络（dB）", yscale="log",
              title="全部原生半径样本")
    ax[0].legend(ncols=2)
    r15 = data[data.radius_mm.eq(15)]
    ax[1].plot(r15.angle_deg, r15.max_abs_computed_arc_db, marker="o", color=TEAL, lw=1.8)
    ax[1].set(xlabel="R15 圆弧转角（°）", ylabel="圆弧损耗数值包络（dB）", title="R15 的包络随弧长换算")
    ax[1].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    publish(fig, "05_planar_bend_envelope", "平面圆弧弯曲辐射损耗的观测数值包络", [source],
            "图中为 FemSIM 复有效折射率虚部的最大绝对观测值所换算的包络。含边界与数值分辨率影响。")


def mode_mismatch():
    source = DATA / "fundamental_overlap.csv"
    profile_source = DATA / "mode_profiles.csv"
    losses = csv(source)
    profiles = csv(profile_source)
    fig, axes = grid(2, 3, (10.7, 5.1), gridspec_kw={"height_ratios": [.52, 1]})
    segments = {"straight": 0, "positive": 1, "negative": -1}
    names = {"straight": "直波导", "positive": "正曲率", "negative": "负曲率"}
    scheme = [("straight", "positive"), ("positive", "negative"), ("negative", "straight")]
    for i, (a, b) in enumerate(scheme):
        row = losses.iloc[i]
        top, bot = axes[:, i]
        top.set(xlim=(-1, 1), ylim=(-.45, .52), title=f"{names[a]} → {names[b]}")
        top.set_axis_off()
        left = np.linspace(-1, 0, 50)
        right = np.linspace(0, 1, 50)
        top.plot(left, .32 * segments[a] * left ** 2, color=BLUE, lw=2.5)
        top.plot(right, .32 * segments[b] * right ** 2, color=ORANGE, lw=2.5)
        top.scatter(0, 0, color=INK, s=30, zorder=4)
        top.text(0, -.42, f"失配 {row.mismatch_db:.5f} dB", ha="center", va="bottom")
        for key, color, line in ((a, BLUE, "-"), (b, ORANGE, "--")):
            cut = profiles[profiles.geometry.eq(key)]
            bot.plot(cut.x_um, cut.sz_marginal_normalized, ls=line, color=color, label=names[key], lw=1.8)
        bot.set(xlabel="弯曲平面横向 x（μm）", ylim=(0, 1.16), xlim=(-8, 8))
        bot.legend(loc="upper right")
    axes[1, 0].set_ylabel("归一化模场功率投影")
    publish(fig, "06_local_mode_mismatch", "R15 曲率接头及基模重叠", [source, profile_source],
            "上排中心线为曲率符号示意。下排为原生 FemSIM 一支基模纵向通量沿另一横向积分的投影。"
            "标注 dB 来自两个偏振基模子空间的功率重叠，独立于图示投影的峰值归一化。")


def sbend_geometry():
    source = DATA / "s_bend_geometry_reference.csv"
    params = DATA / "study_parameters.json"
    r = csv(source).iloc[0]
    radius_um = 1000 * r.radius_mm
    angle = np.deg2rad(r.angle_per_arc_deg)
    theta = np.linspace(0, angle, 100)
    x_1 = radius_um * np.sin(theta)
    y_1 = radius_um * (1 - np.cos(theta))
    x_2 = 2*x_1[-1] - x_1[::-1]
    y_2 = 2*y_1[-1] - y_1[::-1]
    fig, ax = grid(size=(8.4, 4.1))
    run = x_2[-1]
    h = r.signed_height_um
    lead = 290
    ax.plot([-lead, 0], [0, 0], color=GRAY, lw=2)
    ax.plot([run, run + lead], [h, h], color=GRAY, lw=2)
    ax.plot(x_1, y_1, color=BLUE, lw=3, label="第一段圆弧")
    ax.plot(x_2, y_2, color=ORANGE, lw=3, label="第二段圆弧")
    ax.scatter([0, x_1[-1], run], [0, y_1[-1], h], color=INK, s=23, zorder=4)
    arrow(ax, (-275, 0), (-90, 0), BLUE)
    arrow(ax, (run + 90, h), (run + 275, h), ORANGE)
    ax.plot([run + 150, run + 385], [0, 0], ls=":", color=GRAY)
    ax.plot([run + 150, run + 385], [h, h], ls=":", color=GRAY)
    arrow(ax, (run + 360, 0), (run + 360, h), GRAY, "<->")
    ax.text(run + 390, h / 2, f"{h:g} μm", va="center")
    ax.text(x_1[-1] + 60, y_1[-1] - 7, "切向相接", va="top")
    ax.text(x_1[-1], -15,
            f"R = {r.radius_mm:g} mm    单弧转角 = {r.angle_per_arc_deg:.3f}°    两弧总长 = {r.actual_mm:.4f} mm",
            ha="center")
    ax.set(xlim=(-315, run + 680), ylim=(-25, 124), xlabel="在板面内的投影位置（μm）",
           ylabel="相对输入高度（μm）")
    ax.legend(loc="upper left")
    publish(fig, "07_s_bend_geometry", "完整 R15 双圆弧升降几何", [source, params],
            "以线路 1 中的 +100 μm 升降结构为实例，按来源半径与转角解析重建。显示坐标轴采用不同纵横尺度。")


def sbend_loss():
    source = P3 / "s_bend_final.csv"
    data = csv(source)
    fig, ax = grid(size=(8.8, 4.3))
    for column, unc, label, color, marker in [
        ("lfund_db", "observed_fund_uncertainty_db", "基模", BLUE, "o"),
        ("lguided_db", "observed_guided_uncertainty_db", "全导模（同偏振标量）", ORANGE, "s")
    ]:
        ax.errorbar(data.height_um, data[column], yerr=data[unc], color=color, marker=marker,
                    linewidth=1.6, capsize=2.6, ms=5, label=label)
    ax.set(xlabel="升降高度（μm）", ylabel="相对匹配直波导的附加损耗（dB）")
    ax.set_xticks(data.height_um)
    ax.legend(loc="upper left")
    publish(fig, "08_s_bend_losses", "R15 完整升降结构的基模与全导模附加损耗", [source],
            "连线用于引导阅读。误差棒为观测差。全部十组高度达到项目设定的数值验收目标。")


def sbend_convergence():
    paths = [P2 / "01_s_bend_convergence/all_cases.csv", P3 / "07_s_bend_final/all_cases.csv",
             P3 / "s_bend_final.csv"]
    data = pd.concat([csv(paths[0]), csv(paths[1])], ignore_index=True)
    final = csv(paths[2])
    data = data[data.dz_um.eq(1) & data.pad_um.eq(24) & data.grid_offset.eq(0) & data.boundary.eq("BC_STBC")]
    fig, axes = grid(1, 3, (11.2, 3.9), sharey=True)
    for i, (ax, height) in enumerate(zip(axes, (150, 350, 450))):
        rows = data[data.height_um.eq(height)].sort_values("dx_um")
        choice = final[final.height_um.eq(height)].iloc[0]
        for col, color, label, mark in [("lfund_db", BLUE, "基模", "o"), ("lguided_db", ORANGE, "全导模", "s")]:
            ax.plot(rows.dx_um, rows[col], color=color, marker=mark, lw=1.5, label=label)
            ax.scatter([choice.dx_um], [choice[col]], marker="*", s=130, edgecolors=INK,
                       color=color, linewidth=.55, zorder=5)
        ax.invert_xaxis()
        ax.set(title=f"升降 {height} μm", xlabel="横向网格步长（μm）")
        if not i:
            ax.set_ylabel("附加损耗（dB）")
        if i == 1:
            ax.legend(loc="best")
    publish(fig, "09_s_bend_convergence", "完整升降结构典型高度的横向网格收敛", paths,
            "选择 BC_STBC、传播步长 1 μm、边距 24 μm、零网格平移下的可比较序列。星号标出冻结样本。")


def crossing_loss():
    source = P4 / "crossing_database_final.csv"
    d = csv(source)
    fig, axes = grid(2, 1, (9, 6.5), sharex=True)
    for ax, scope, name, color in zip(axes, ("fund", "guided"), ("基模", "全导模相对配对"), (BLUE, ORANGE)):
        value = d[f"{scope}_il_db"]
        status = d[f"{scope}_il_state"]
        solver = d[f"{scope}_il_solver"]
        groups = (
            (status.eq("forward_converged_tested_controls"), "o", color, "BeamPROP 已通过控制"),
            (solver.eq("BeamPROP") & status.eq("finite_precision_candidate"), "o", "none", "BeamPROP 候选"),
            (status.eq("half_domain_candidate"), "s", "none", "FullWAVE 配对候选"),
            (status.eq("interpolated_estimate"), "D", "none", "插值工程估计"),
        )
        for mask, marker, fill, label in groups:
            ax.scatter(d.angle_deg[mask], value[mask], marker=marker, s=35, facecolors=fill,
                       edgecolors=color, label=label, zorder=3)
        allowed_unc = d[f"{scope}_il_uncertainty_db"].where(d[f"{scope}_il_uncertainty_db"].gt(0))
        ax.errorbar(d.angle_deg, value, yerr=allowed_unc, ecolor=color, fmt="none", capsize=2, alpha=.6)
        ax.set(ylabel="交叉附加插损（dB）", title=name)
        ax.legend(ncols=2, loc="upper right")
    axes[1].set_xlabel("交叉角度（°）")
    publish(fig, "10_crossing_insertion_loss", "21 个目标角度的交叉附加插入损耗", [source],
            "按求解器和证据状态绘制，误差棒仅显示非零观测变化。FullWAVE 全导模配对值不表征绝对功率校准。")


def crosstalk():
    source = P4 / "crossing_database_final.csv"
    d = csv(source)
    fig, axes = grid(2, 2, (10, 6.8), sharex=True, sharey=True)
    for row, scope in enumerate(("fund", "guided")):
        for col, port in enumerate(("P3", "P4")):
            ax = axes[row, col]
            pre = f"{scope}_{port}"
            state = d[f"{pre}_state"]
            value = d[f"{pre}_xt_db"]
            color = [BLUE, ORANGE][col]
            for label, mask, marker, fill, val in (
                ("A · 数值控制达标", state.eq("A"), "o", color, value),
                ("B · 有限精度候选或代理", state.eq("B"), "o", "none", value),
                ("D · 仅配置分辨线", state.eq("D"), "v", "none", d[f"{pre}_resolution_db"]),
            ):
                ax.scatter(d.angle_deg[mask], val[mask], s=30, edgecolors=color, facecolors=fill,
                           marker=marker, label=label)
            ax.set(title=f"{'基模' if row == 0 else '全导模'} · {port}", ylim=(-105, -8), xlim=(1, 94))
            if col == 0:
                ax.set_ylabel("串扰或分辨线（dB）")
            if row == 1:
                ax.set_xlabel("交叉角度（°）")
            if state.eq("E").all():
                ax.text(.5, .5, "E · 无合格数据", transform=ax.transAxes, ha="center", va="center", color=GRAY)
            else:
                ax.text(.98, .95, f"E 缺失：{state.eq('E').sum()}/{len(d)}", transform=ax.transAxes,
                        ha="right", va="top", color=GRAY)
    axes[0, 0].annotate("45° 候选", xy=(45, d.loc[d.angle_deg.eq(45), "fund_P3_xt_db"].iloc[0]),
                        xytext=(49, -49), fontsize=8.5, color=BLUE,
                        arrowprops={"arrowstyle": "-", "color": BLUE})
    axes[0, 1].annotate("90° 分辨线", xy=(90, d.loc[d.angle_deg.eq(90), "fund_P4_resolution_db"].iloc[0]),
                        xytext=(69, -97), fontsize=8.5, color=ORANGE,
                        arrowprops={"arrowstyle": "-", "color": ORANGE})
    handles, labels = axes[0, 0].get_legend_handles_labels()
    axes[1, 1].legend(handles, labels, loc="lower center")
    publish(fig, "11_crossing_crosstalk", "交叉角度、模态口径与方向串扰", [source],
            "只绘制数据库中的候选、受控值和单独标记的 D 类条件分辨线。保留非单调变化，无缺失补零或连线。")


def fullwave_convergence():
    sources = [P3 / "02_fullwave_convergence/native_port_metrics.csv",
               P4 / "02_crossing_crosstalk/native_and_inherited_evidence.csv"]
    il = csv(sources[0])
    xt = csv(sources[1])
    fig, axes = grid(2, 2, (10, 6.8), sharex="col")
    for col, (angle, center, stop) in enumerate(((45, 12, 120), (90, 10, 110))):
        ax_il, ax_xt = axes[:, col]
        m = il[il.angle_deg.eq(angle) & il.port.eq("through") & il.port_distance_um.eq(center)]
        comparable = m[m.half & m["shift"].eq(0) & m.pml_um.eq(2) & m.dt.eq(0)
                       & m.stop_time_um.eq(stop) & m.pad_um.eq(18)]
        for colname, label, color, marker in (
            ("fund_excess_il_db", "基模", BLUE, "o"),
            ("guided_excess_il_db", "全导模配对", ORANGE, "s"),
        ):
            ax_il.scatter(m.grid_um, m[colname], marker=marker, edgecolors=color, facecolors="none", s=48)
            clean = comparable.sort_values("grid_um")
            ax_il.plot(clean.grid_um, clean[colname], marker=marker, color=color, label=label)
        x = xt[xt.angle_deg.eq(angle) & xt.scope.eq("fund") & xt.solver.eq("FullWAVE") & xt.port_um.eq(center)]
        for port, color, marker in (("P3", BLUE, "o"), ("P4", ORANGE, "s")):
            rows = x[x.port.eq(port)]
            ax_xt.scatter(rows.grid_um, rows.value_db, color=color, marker=marker, s=32, label=f"{port} 候选",
                          facecolors="none", linewidth=1.2)
            unresolved = rows[rows.state.eq("D")]
            ax_xt.scatter(unresolved.grid_um, unresolved.threshold_db, color=color, marker="v", s=35,
                          facecolors="none", linewidth=1.2, label=f"{port} 分辨线")
        ax_il.set(title=f"{angle}° 交叉 · 中央端口", ylabel="附加插损（dB）")
        ax_xt.set(xlabel="FDTD 网格步长（μm）", ylabel="基模串扰或分辨线（dB）", xlim=(m.grid_um.max()+.012, .09))
        ax_il.legend(loc="upper right")
        ax_xt.legend(loc="best", ncols=2)
    publish(fig, "12_fullwave_convergence", "45° 与 90° 交叉的 FullWAVE 网格与控制比较", sources,
            "实线连接相同域、边界和中央端口的自动时间步序列。空心标记保留其他中央端口控制配置及条件分辨线。")


def core_correction():
    source = DATA / "normal_core_45deg.csv"
    d = csv(source)
    fig, axes = grid(1, 3, (10.3, 3.8), gridspec_kw={"width_ratios": [1.05, 1.05, 1.18]})
    for i, (ax, title) in enumerate(zip(axes[:2], ("旧 BeamPROP", "修正后 BeamPROP"))):
        row = d.iloc[i]
        z = np.linspace(-6.2, 6.2, 120)
        width = row.projected_width_um / 2
        ax.fill_between(z, z-width, z+width, color=BLUE, alpha=.16)
        ax.plot(z, z, "--", color=BLUE, lw=1.1)
        ax.axvline(0, color=GRAY, ls=":", lw=1.15)
        arrow(ax, (0, -width), (0, width), ORANGE, "<->")
        arrow(ax, (width / 2, -width / 2), (-width / 2, width / 2), TEAL, "<->")
        ax.text(.04, .96, f"计算截面 {row.projected_width_um:.2f} μm", color=ORANGE, va="top",
                transform=ax.transAxes)
        ax.text(.04, .86, f"法向 {row.normal_width_um:.2f} μm", color=TEAL, va="top",
                transform=ax.transAxes)
        ax.set(xlim=(-6.5, 6.5), ylim=(-8.5, 8.5), title=title, xlabel="传播坐标（μm）",
               ylabel="横向坐标（μm）", aspect="equal")
    ax = axes[2]
    ax.bar(range(len(d)), d.fund_il_db, color=[GRAY, BLUE, TEAL], width=.65)
    ax.set_xticks(range(len(d)), ["旧 BPM", "修正 BPM", "FullWAVE"], rotation=18, ha="right")
    ax.set(ylabel="基模附加插损（dB）", title="45° 光学对照", ylim=(0, .062))
    for i, value in enumerate(d.fund_il_db):
        ax.text(i, value + .001, f"{value:.5f}", ha="center", fontsize=8.5)
    publish(fig, "13_normal_core_correction", "倾斜波导的 7 μm 法向芯区宽度修正", [source],
            "图示以 45° 为例。计算截面宽度采用 7/cosθ。右图是 Phase 3 同组几何诊断引用的附加插损比较。")


def curvature():
    paths = [P3 / "06_real_geometry_crossing/paired_curvature_sensitivity.csv",
             P4 / "04_geometry_mapping/minimum_angle_curvature_control.csv",
             P4 / "04_geometry_mapping/G4_events.csv"]
    historical = csv(paths[0])
    new = csv(paths[1])
    event = csv(paths[2]).query("event_id == 581").iloc[0]
    fig, axes = grid(1, 3, (11.8, 4.25))
    ax = axes[0]
    s = np.linspace(-1.45, 1.45, 150)
    for kappa, alpha, color in zip((event.kappa_a_mm_inv, event.kappa_b_mm_inv),
                                    np.deg2rad([-event.angle_deg / 2, event.angle_deg / 2]), [BLUE, ORANGE]):
        ax.plot(s*np.cos(alpha), 1000*s*np.sin(alpha), color=color, ls="--", alpha=.82)
        phase = alpha + kappa*s
        x = (np.sin(phase) - np.sin(alpha)) / kappa
        y = (np.cos(alpha) - np.cos(phase)) / kappa
        ax.plot(x, 1000*y, color=color, lw=2)
    ax.set(xlabel="局部纵向坐标（mm）", ylabel="局部横向坐标（μm）", title="事件 581 局部中心线")
    ax.legend(handles=[lines.Line2D([], [], color=GRAY, ls="-", label="真实曲率"),
                       lines.Line2D([], [], color=GRAY, ls="--", label="切线对照")], loc="upper center")
    ax = axes[1]
    for scope, color, mark in (("fund", BLUE, "o"), ("guided", ORANGE, "s")):
        rows = historical[historical.scope.eq(scope)]
        ax.scatter(rows.angle_deg, rows.difference_il_db, color=color, s=25, marker=mark, alpha=.8,
                   label="基模" if scope == "fund" else "全导模")
    ax.axhline(0, color=GRAY, lw=.8)
    ax.set(xlabel="真实交叉角度（°）", ylabel="圆弧 − 直线插损（dB）", title="其他已配对真实事件")
    ax.legend(loc="best")
    ax = axes[2]
    pane = new.sort_values(["scope", "grid_um"])
    x = np.arange(len(pane))
    ax.bar(x-.17, pane.curved_il_db, width=.34, color=TEAL, label="真实曲率")
    ax.bar(x+.17, pane.straight_il_db, width=.34, color=GRAY, label="直线对照")
    ax.set_xticks(x, [f"{'基模' if row.scope == 'fund' else '全导模'}\n{row.grid_um:g}"
                     for row in pane.itertuples()])
    ax.set(xlabel="模态口径／网格（μm）", ylabel="附加插损（dB）", title="5.153763° 事件 581")
    ax.text(.025, .96, f"最大绝对差 {abs(pane.difference_il_db).max():.6f} dB",
            transform=ax.transAxes, va="top", fontsize=9)
    ax.set_ylim(0, .65)
    ax.legend(loc="upper right", bbox_to_anchor=(1, .88))
    publish(fig, "14_real_curvature_crossing", "真实圆弧交叉与理想直线交叉的配对对照", paths,
            "局部中心线按事件表的角度及有符号曲率重建，图轴比例不同。事件 581 与其他样本按不同纵标绘制。")


def interlayer():
    paths = [DATA / "parallel_green_overlap.csv", DATA / "parallel_supermodes.csv",
             P4 / "05_board_prediction/adjacent_layer_parallel_scenario.csv"]
    model, native, neighbors = [csv(p) for p in paths]
    fig, axes = grid(1, 2, (10.1, 4.2))
    ax = axes[0]
    ax.plot(model.spacing_um, model.scalar_kappa_um_inv, "o-", color=BLUE, ms=3.5,
            label="标量绿函数耦合模模型")
    ax.plot(model.spacing_um, model.scalar_kappa_envelope_um_inv, "--", color=ORANGE, lw=1.5,
            label="模型情景包络")
    ax.scatter(native.center_spacing_um, native.kappa_um_inv, marker="s", s=37, facecolor="white", edgecolor=TEAL,
               label="原生 FemSIM 已分辨超模差", zorder=4)
    ax.axvline(50, color=GRAY, lw=1.1, ls=":")
    fifty = model[model.spacing_um.eq(50)].iloc[0]
    ax.annotate(f"50 μm 模型值\n{fifty.scalar_kappa_um_inv:.2e} μm⁻¹",
                xy=(50, fifty.scalar_kappa_um_inv), xytext=(54, 1.5e-9), color=BLUE,
                arrowprops={"arrowstyle": "-", "color": BLUE})
    ax.set(xlabel="中心间距（μm）", ylabel="耦合系数 κ（μm⁻¹）", yscale="log", title="平行波导的间距依赖")
    ax.legend(loc="lower left")
    ax = axes[1]
    geometry = neighbors.drop_duplicates(subset=["route_a", "route_b", "s_a_mm", "s_b_mm"])
    ax.hist(geometry.overlap_mm, bins=18, color=TEAL, edgecolor="white")
    ax.set(xlabel="相邻层平行直段重叠长度（mm）", ylabel="几何对数量", title="G4 相邻层的已检出重叠")
    ax.text(.97, .9, f"{len(geometry)} 组重叠几何", transform=ax.transAxes, ha="right")
    publish(fig, "15_interlayer_coupling", "平行波导耦合与相邻层重叠长度", paths,
            "中心间距大于等于 25 μm 的原生超模分裂未分辨。50 μm 标记对应名义物理层间距，"
            "实际三维中心间距还取决于横向偏移。")


def board_loss():
    paths = [P4 / "board_per_route_final.csv", P4 / "board_summary.json"]
    data = csv(paths[0])
    summary = read_json(paths[1])
    fig, axes = grid(1, 2, (10.2, 4.15))
    bins = np.linspace(0.2, 2.5, 30)
    for scope, color, label in [("fund", BLUE, "基模"), ("guided", ORANGE, "全导模相对配对情景")]:
        values = np.sort(data[f"{scope}_total_engineering_db"].to_numpy())
        axes[0].hist(values, bins=bins, histtype="step", lw=2, color=color, label=label)
        axes[1].step(values, np.arange(1, len(values) + 1) / len(values), where="post", color=color, label=label)
        p95 = summary[f"{scope}_loss"]["p95"]
        axes[1].axvline(p95, color=color, ls="--", lw=1.15)
    axes[0].set(xlabel="逐路损耗预算（dB）", ylabel="线路数", title="线路分布")
    axes[1].set(xlabel="逐路损耗预算（dB）", ylabel="累计线路比例", title="累计分布与 P95")
    axes[1].yaxis.set_major_formatter(ticker.PercentFormatter(1))
    axes[1].axhline(.95, ls=":", color=GRAY)
    axes[0].legend(loc="upper right")
    publish(fig, "16_board_loss_distribution", "G4 的 1024 条线路工程损耗分布", paths,
            "全导模使用相对配对场景。虚线为各自的 P95，样本为冻结模型的逐路结果。")


def board_contributions():
    source = P4 / "board_per_route_final.csv"
    d = csv(source)
    names = ["传播", "平面弧包络", "完整升降", "交叉"]
    keys = ["propagation_db", "planar_envelope_db", "{scope}_s_bend_db", "{scope}_crossing_covered_db"]
    fig, axes = grid(1, 2, (10.1, 4.1), gridspec_kw={"width_ratios": [1.05, 1]})
    ax = axes[0]
    for pos, scope in [(0, "fund"), (1, "guided")]:
        baseline = 0
        for j, key in enumerate(keys):
            val = d[key.format(scope=scope)].mean()
            ax.bar(pos, val, bottom=baseline, color=PALETTE[j], width=.55, label=names[j] if not pos else None)
            if val >= .04:
                ax.text(pos, baseline + val/2, f"{val:.3f}", ha="center", va="center",
                        color="white", weight="bold")
            baseline += val
        ax.text(pos, baseline+.025, f"{baseline:.4f} dB", ha="center")
    ax.set_xticks([0, 1], ["基模", "全导模配对情景"])
    ax.set(ylim=(0, 1.48), ylabel="1024 条线路的平均损耗（dB）", title="分项平均值")
    ax.legend(loc="upper left", ncols=2)
    ax = axes[1]
    colors_used = [BLUE, TEAL, ORANGE, PURPLE]
    series = [d[key.format(scope="fund")] for key in keys]
    box = ax.boxplot(series, patch_artist=True, showfliers=False, whis=(5, 95), tick_labels=names)
    for patch, color in zip(box["boxes"], colors_used):
        patch.set(facecolor=color, alpha=.52)
    ax.set(ylabel="逐路预算分量（dB）", title="基模分量的逐路分布")
    publish(fig, "17_board_loss_contributions", "G4 各类损耗的工程预算贡献", [source],
            "箱须为 5% 与 95% 分位。平面弧数值包络参与场景预算。完整升降项已含内部效应。")


def board_matrix():
    paths = [P4 / "board_direct_crosstalk_matrix.npz", P4 / "board_crosstalk_validity_mask.npz",
             P4 / "05_board_prediction/coverage.csv"]
    power = np.load(paths[0])
    mask = np.load(paths[1])
    coverage = csv(paths[2])
    fig, axes = grid(1, 3, (12, 4.9), gridspec_kw={"width_ratios": [1, 1, 1.23]})
    norm = colors.Normalize(-95, -14)
    for ax, scope, title in zip(axes[:2], ("fund", "guided"), ("基模直接串扰", "全导模直接串扰")):
        valid = mask[f"{scope}_valid"]
        matrix = power[f"{scope}_power"]
        assert np.array_equal(np.isfinite(matrix), valid)
        omitted = mask[f"{scope}_has_crossing"] & ~valid
        unknown_x, unknown_y = np.nonzero(omitted)
        ax.scatter(unknown_y+1, unknown_x+1, s=2.5, color="#D7E0EA", alpha=.75, linewidth=0,
                   label="有交叉，完整有向值缺失")
        x, y = np.nonzero(valid)
        scatter = ax.scatter(y+1, x+1, c=10*np.log10(matrix[x, y]), s=4, cmap="viridis", norm=norm, linewidth=0)
        ax.set(xlim=(0, 1025), ylim=(0, 1025), xlabel="受扰线路索引", ylabel="入射线路索引", title=title,
               facecolor="#F8FAFC", aspect="equal")
        ax.set_xticks([1, 512, 1024])
        ax.set_yticks([1, 512, 1024])
    fig.colorbar(scatter, ax=list(axes[:2]), orientation="horizontal", shrink=.66, pad=.07, label="完整有向串扰（dB）")
    ax = axes[2]
    soft = "#A8BECF"
    bars = [("fund", "il", "基模插损"), ("guided", "il", "全导模插损"),
            ("fund", "xt", "基模串扰"), ("guided", "xt", "全导模串扰")]
    for i, (scope, metric, _) in enumerate(bars):
        rows = coverage[coverage.scope.eq(scope) & coverage.metric.eq(metric)]
        included = int(rows.loc[~rows.evidence.isin(["resolution_only", "missing"]), "directed_events"].sum())
        limit = int(rows.loc[rows.evidence.eq("resolution_only"), "directed_events"].sum())
        missing = int(rows.loc[rows.evidence.eq("missing"), "directed_events"].sum())
        total = included + limit + missing
        ax.barh(i, included / total, color=BLUE, label="有工程映射值" if i == 0 else None)
        ax.barh(i, limit / total, left=included/total, color=soft, label="仅配置分辨线" if i == 2 else None)
        ax.barh(i, missing / total, left=(included+limit)/total, color=MUTE, label="缺失" if i == 2 else None)
        offset = included/total + .022 if included/total < .13 else .05
        textcolor = INK if included/total < .13 else "white"
        ax.text(offset, i, f"{included}/{total}", va="center", color=textcolor, weight="bold", fontsize=9)
    ax.set_yticks(range(len(bars)), [b[2] for b in bars])
    ax.invert_yaxis()
    ax.set(xlim=(0, 1), title="定向事件覆盖率")
    ax.xaxis.set_major_formatter(ticker.PercentFormatter(1))
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.11), ncols=1)
    publish(fig, "18_direct_crosstalk_coverage", "直接串扰矩阵、有向事件覆盖率与缺失状态", paths,
            "灰点表示有交叉但缺少完整有向值，浅底表示其余无可用矩阵值。右图按 2566 个有向交叉事件统计，"
            "矩阵使用严格有效掩码展示完整有向线路对。事件计数与有向线路对计数不同。")


def schemes():
    source = P4 / "scheme_comparison.csv"
    d = csv(source)
    fig, axes = grid(2, 2, (10.7, 7.4))
    x = np.arange(len(d))
    names = d.geometry.replace({"variable_radius": "可变半径"})
    ax = axes[0, 0]
    ax.bar(x, d.events, color=TEAL, width=.56)
    for i, (n, a) in enumerate(zip(d.events, d.min_angle_deg)):
        ax.text(i, n + 85, f"{n}\n{a:.2f}°", ha="center", fontsize=8.5)
    ax.set(title="交叉事件数与最小角", ylabel="交叉事件数", ylim=(0, 5500))
    ax = axes[0, 1]
    ax.scatter(x, d.fund_loss_p95, marker="s", color=ORANGE, label="基模 P95")
    ax.scatter(x, d.fund_loss_max, marker="^", color=PURPLE, label="基模最大值")
    ax.scatter(x-.10, d.fund_loss_mean, color=BLUE, label="基模均值")
    ax.scatter(x+.10, d.guided_loss_mean, marker="D", color=TEAL, label="全导模配对均值")
    ax.set(title="各方案损耗工程估计", ylabel="损耗（dB）")
    ax.legend(ncols=2)
    ax = axes[1, 0]
    ax.errorbar(x-.08, d.fund_loss_mean,
                [d.fund_loss_mean-d.fund_mean_stress_lo_db, d.fund_mean_stress_hi_db-d.fund_loss_mean],
                fmt="o", color=BLUE, capsize=3, label="基模均值及压力区间")
    ax.errorbar(x+.08, d.guided_loss_mean,
                [d.guided_loss_mean-d.guided_mean_stress_lo_db, d.guided_mean_stress_hi_db-d.guided_loss_mean],
                fmt="D", color=TEAL, capsize=3, label="全导模配对均值及压力区间")
    ax.set(title="压力场景的均值区间", ylabel="平均损耗（dB）")
    ax.legend()
    ax = axes[1, 1]
    for scope, color, offset, label in (
            ("fund", BLUE, -.12, "基模"), ("guided", TEAL, .12, "全导模")):
        val = d[f"{scope}_worst_pair_covered_db"]
        pct = d[f"{scope}_xt_covered_events"] / (2*d.events)
        ax.scatter(x+offset, val, color=color, label=label)
        for i, (v, f) in enumerate(zip(val, pct)):
            if pd.notna(v):
                lift = 4.5 if scope == "fund" else -6
                ax.text(i+offset, v+lift, f"{f:.1%}", ha="center", fontsize=8, color=color)
            else:
                ax.text(i+offset, -38, "缺失", ha="center", fontsize=8, color=color)
    ax.set(title="已覆盖最坏单对串扰及事件覆盖率", ylabel="串扰（dB）", ylim=(-83, -2))
    ax.legend(loc="lower left")
    for ax in axes.ravel():
        ax.set_xticks(x, names)
    publish(fig, "19_scheme_comparison", "五种冻结布线方案的统一光学工程场景比较", [source],
            "均值压力区间是敏感性情景。已覆盖最坏单对串扰随可用事件集合而变，百分比为各方案有向事件覆盖率。")


def evidence():
    paths = [DATA / "study_parameters.json", P3 / "s_bend_final.csv",
             P4 / "board_summary.json", P4 / "crossing_database_final.csv",
             P4 / "01_power_normalization/assessment.json"]
    s = csv(paths[1])
    b = read_json(paths[2])
    cross = csv(paths[3])
    forty_five = cross.loc[cross.angle_deg.eq(45)].iloc[0]
    ninety = cross.loc[cross.angle_deg.eq(90)].iloc[0]
    fig, ax = diagram((10, 5.15))
    card(ax, (.045, .54), (.44, .36), "已冻结的局部结果",
         f"已验收 R15 双圆弧升降 {len(s)} 组\n"
         f"交叉角度 {len(cross)} 个，逐项保留证据状态\n"
         "直波导本征模、局部失配与平面弧数值包络",
         "#EBF5F4", "#BADAD4", TEAL)
    card(ax, (.515, .54), (.44, .36), "已建立的工程场景",
         f"G4 基模平均损耗 {b['fund_loss']['mean']:.4f} dB\n"
         f"全导模相对配对平均 {b['guided_loss']['mean']:.4f} dB\n"
         f"基模／全导模定向串扰有效事件 {b['fund_xt_covered_events']}／{b['guided_xt_covered_events']}",
         "#F1F5FA", "#BCD1E5", BLUE)
    card(ax, (.045, .09), (.44, .36), "保留数值不确定性的结果",
         f"45° P3 基模有限精度候选 {forty_five.fund_P3_xt_db:.2f} dB\n"
         f"90° P3 当前配置分辨线 {ninety.fund_P3_resolution_db:.2f} dB\n"
         "浅角曲率代理仅用于对应几何与工程敏感性",
         "#FCF1E7", "#E9C5A4", ORANGE)
    card(ax, (.515, .09), (.44, .36), "暂缺可靠输入的指标",
         "全波六模绝对端口功率及极弱串扰\n"
         "完整整板多模传输矩阵及相干性能\n"
         "实际器件加工测得的材料参数",
         "#F6EFF8", "#DDC9E4", PURPLE)
    publish(fig, "20_evidence_boundaries", "光学研究结论与证据边界", paths,
            "依跨阶段已验收数据、有限精度候选及 Phase 4 工程场景整理。")


def guided_mode_fields():
    source = DATA / "guided_mode_fields.csv"
    fig, axes = grid(2, 3, (9.1, 6.4), sharex=True, sharey=True)
    for ax, (index, data) in zip(axes.ravel(), csv(source).groupby("vector_index")):
        field = data.pivot(index="y_um", columns="x_um", values="sz_native")
        shape = field.values / field.values.max()
        mesh = ax.contourf(field.columns, field.index, shape, levels=np.linspace(0, 1, 33), cmap="magma")
        ax.add_patch(patches.Rectangle((-3.5, -3.5), 7, 7, fill=False, lw=1, ls="--", ec="white"))
        ax.set(aspect="equal", xticks=[-10, 0, 10], yticks=[-10, 0, 10])
        ax.set_title(f"态 {index}  ·  $n_{{eff}}$ = {data.neff.iloc[0]:.9f}", fontsize=10.8)
        ax.grid(False)
    for ax in axes[:, 0]:
        ax.set_ylabel("横向 y（μm）")
    for ax in axes[1, :]:
        ax.set_xlabel("横向 x（μm）")
    fig.colorbar(mesh, ax=list(axes.ravel()), shrink=.86, label="逐态峰值归一化纵向功率通量密度")
    publish(fig, "S01_guided_mode_fields", "7 × 7 μm 单根直波导的六个全矢量导引态", [source],
            "逐态绘制原生 FemSIM 纵向通量密度。归一化颜色用于比较模场形状，数值不表示各态的实际激励功率。"
            "近简并高阶态随本征基选择可以旋转或混合。网格每隔一个原生采样点提取显示。")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--font", help="CJK font path if a common CJK system font is unavailable")
    args = parser.parse_args()
    setup(args.font)
    FIGURES.mkdir(exist_ok=True)
    for render in (
        research_framework, solver_roles, fundamental_mode, propagation, planar_bend, mode_mismatch,
        sbend_geometry, sbend_loss, sbend_convergence, crossing_loss, crosstalk, fullwave_convergence,
        core_correction, curvature, interlayer, board_loss, board_contributions, board_matrix, schemes, evidence,
        guided_mode_fields,
    ):
        render()
    (FIGURES / "source_index.json").write_text(json.dumps(FIGURE_INDEX, ensure_ascii=False, indent=2) + "\n",
                                               encoding="utf-8")


if __name__ == "__main__":
    main()
