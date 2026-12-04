"""Make the crossing closeout figure set from archived CSV data. No solver runs."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, MultipleLocator, StrMethodFormatter


EXPERIMENT = Path(__file__).resolve().parents[2]
REPO = EXPERIMENT.parents[1]
P0 = "04_mesh_convergence/p0_native_observables.csv"
P0_SCREEN = "04_mesh_convergence/p0_adjacent_mesh_checks.csv"
P1 = "03_fullwave_angle_sweep/finalization/p1_fit_handoff.csv"
P1_HISTORY = "03_fullwave_angle_sweep/finalization/historical_vs_same_grid.csv"
P2_BASE = "02_beamprop_angle_sweep/beamprop_baseline_native.csv"
P2_NEIGHBORS = "02_beamprop_angle_sweep/beamprop_peak_neighbors_native.csv"
P2_CONTROLS = "02_beamprop_angle_sweep/beamprop_convergence_native.csv"
P2_PEAK = "02_beamprop_angle_sweep/beamprop_peak_resolution.csv"
P4_BPM = "07_solver_comparison/p4_bpm_evidence.csv"
P4_MESH = "07_solver_comparison/p4_40_mesh_comparison.csv"
P4_FINAL = "07_solver_comparison/p4_final_angle_audit.csv"
P3_PORTS = "06_boundary_time_port_controls/p3_archived_port_spans.csv"

FIGURES = {
    1: "fundamental_positive_angles",
    2: "guided_positive_angles",
    3: "small_angle_detail",
    4: "engineering_angle_range",
    5: "fullwave_same_grid_responses",
    6: "key_angle_mesh_response",
    7: "historical_vs_matched_grid",
    8: "guided_shallow_peak",
    9: "bpm_fdtd_comparison",
    10: "fundamental_minus_guided",
    11: "directional_crosstalk",
    12: "model_comparison_and_residuals",
    13: "board_database_comparison",
    14: "five_board_comparison",
}
BLUE = "#176795"
GREEN = "#047b61"
OCHRE = "#966027"
PURPLE = "#754d96"
INK = "#1d2938"
GRAY = "#59657a"
LIGHT = "#e8ecf1"
GRIDS = {
    0.25: "#6a6c70",
    0.24: "#966027",
    0.20: "#974978",
    0.18: "#176795",
    0.15: "#047b61",
    0.12: "#754d96",
    0.10: "#152e4d",
}
ANGLES = (45, 60, 75, 90)
MODE_LABELS = {"fund": "Fundamental", "guided": "All guided modes"}
matplotlib.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.titlecolor": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": "#a1abba",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "axes.grid": True,
    "axes.grid.axis": "y",
    "grid.color": LIGHT,
    "grid.linewidth": 0.7,
    "legend.fontsize": 8,
    "legend.frameon": False,
    "xtick.color": INK,
    "ytick.color": INK,
    "savefig.facecolor": "white",
    "svg.fonttype": "path",
    "svg.hashsalt": "rsoft-crossing-closeout",
    "pdf.fonttype": 42,
})


class Evidence:
    def __init__(self, root, repo, stage_dirs):
        self.root = root
        self.repo = repo
        self.stage_dirs = stage_dirs

    def table(self, path, stage=None):
        if stage in self.stage_dirs:
            base = self.stage_dirs[stage]
        else:
            base = self.root if stage else self.repo
        frame = pd.read_csv(base / path)
        frame["source_csv"] = path
        frame["source_row"] = frame.index + 2
        return frame


def clean(frame, **fields):
    """Filter exact evidence classes while retaining original CSV row numbers."""
    for name, values in fields.items():
        frame = frame[frame[name].isin(values)]
    return frame.copy()


def bpm(evidence, path=P2_BASE):
    frame = clean(evidence.table(path, "p2"), state=["paired_native"])
    frame["solver"] = "BeamPROP"
    frame["record_type"] = {
        P2_BASE: "native_baseline", P2_NEIGHBORS: "native_neighbor",
        P2_CONTROLS: "native_numerical_control",
    }[path]
    return frame


def fdtd(evidence, path=P1):
    stage = "p1" if path == P1 else "p0"
    frame = evidence.table(path, stage)
    frame = clean(frame, distance_um=[10.0])
    if path == P1:
        frame = clean(frame, matched_native_verified=[True]).rename(
            columns={"evidence_source": "source", "pair_evidence_path": "evidence_path"}
        )
    frame["solver"] = "FullWAVE"
    frame["record_type"] = np.where(
        frame["status"].eq("invalid_incident"), "failed_quality", "native_relative_candidate"
    )
    return frame


def loss_bpm(frame, scope):
    prefix = "fund" if scope == "fund" else "guided"
    out = frame.rename(columns={f"{prefix}_extra_il_db": "loss_db",
                                f"{prefix}_tail_span_il_db": "tail_span_db"}).copy()
    out["mode_scope"] = scope
    out["modal_basis"] = "scalar_fundamental" if scope == "fund" else "three_scalar_modes"
    out["dataset"] = out["record_type"].map({
        "native_baseline": "BeamPROP baseline",
        "native_neighbor": "BeamPROP supplemental",
        "native_numerical_control": "BeamPROP control",
    })
    out["evidence_path"] = out["pair_evidence"]
    return out


def loss_fdtd(frame, scope):
    original = "fund" if scope == "fund" else "guided_relative_only"
    out = clean(frame, port=["P2"], scope=[original]).rename(
        columns={"excess_il_db": "loss_db"}
    )
    out["mode_scope"] = scope
    out["modal_basis"] = "vector_fundamental" if scope == "fund" else "six_vector_overlaps"
    out["dataset"] = out["grid_um"].map(lambda grid: f"FullWAVE {grid:.2f} µm")
    return out


def create(title, subtitle, nrows=1, ncols=1, figsize=(9.2, 5.0), **options):
    fig, axes = plt.subplots(nrows, ncols, figsize=figsize, squeeze=False, **options)
    fig.subplots_adjust(left=0.10, right=0.97, bottom=0.15, top=0.78, wspace=0.30, hspace=0.46)
    fig.text(0.10, 0.946, title, fontsize=16, fontweight="bold", color=INK, va="top")
    fig.text(0.10, 0.885, subtitle, fontsize=9, color=GRAY, va="top", linespacing=1.4)
    return fig, axes.ravel()


def footer(fig, note):
    fig.text(0.10, 0.032, note, fontsize=8, color=GRAY, va="bottom", linespacing=1.4)


def angle_axis(ax, left=0, right=90, step=None, label=True):
    ax.set_xlim(left, right)
    if step:
        ax.xaxis.set_major_locator(MultipleLocator(step))
    if label:
        ax.set_xlabel("Crossing angle (°)")


def points(ax, matrix, y="loss_db", x="angle_deg", *, color, label, marker="o",
           filled=True, join=False, size=4.5, alpha=1.0, **kwargs):
    ordered = matrix.sort_values(x)
    return ax.plot(
        ordered[x], ordered[y], ls="-" if join else "None", lw=1.1,
        marker=marker, ms=size, mec=color, mfc=color if filled else "white",
        mew=0.9, color=color, label=label, alpha=alpha, **kwargs
    )[0]


def loss_columns(frame):
    columns = [
        "angle_deg", "loss_db", "mode_scope", "modal_basis", "solver", "grid_um", "step_um",
        "dataset", "record_type", "case_status", "source", "status", "distance_um",
        "tail_span_db", "tail_delta_db", "native_input_overlap_min", "case_id", "stage",
        "source_csv", "source_row", "evidence_path",
    ]
    return frame.loc[:, [name for name in columns if name in frame.columns]]


def angle_overview(evidence, scope):
    bp = loss_bpm(bpm(evidence), scope)
    neighbor = loss_bpm(bpm(evidence, P2_NEIGHBORS), scope)
    medium = loss_fdtd(clean(fdtd(evidence), grid_um=[0.18]), scope)
    fine = loss_fdtd(clean(fdtd(evidence, P0), grid_um=[0.10]), scope)
    label = MODE_LABELS[scope]
    fig, (ax, detail) = create(
        f"{label} crossing insertion loss",
        "Positive-angle native pairs at 1310 nm · nominal normal core 7 × 7 µm",
        ncols=2, figsize=(10.5, 5.0), width_ratios=[1.5, 1],
    )
    for target in (ax, detail):
        points(target, bp, color=GREEN, label="BeamPROP baseline", filled=True)
        points(target, neighbor, color=GREEN, label="BeamPROP supplemental", marker="D",
               filled=False, size=4)
        points(target, medium, color=BLUE, label="FullWAVE 0.18 µm", marker="s", filled=False)
        points(target, fine, color=PURPLE, label="FullWAVE 0.10 µm", marker="^", filled=False)
    ax.set_ylabel("Additional insertion loss (dB)")
    ax.set_title("Full positive-angle coverage", loc="left")
    angle_axis(ax, 0, 91, 15)
    detail.set_title("Large-angle detail", loc="left")
    angle_axis(detail, 39, 91, 10)
    y = pd.concat([bp[bp.angle_deg.ge(39)], medium, fine]).loss_db
    detail.set_ylim(max(0, y.min() - 0.006), y.max() + 0.01)
    ax.legend(loc="upper right")
    note = ("BeamPROP scalar three-mode sum and FullWAVE six vector overlaps retain their own normalization."
            if scope == "guided" else
            "Open FullWAVE markers are relative candidates at the 10 µm plane. No value is assigned at 0°.")
    footer(fig, note)
    return fig, loss_columns(pd.concat([bp, neighbor, medium, fine], ignore_index=True))


def small_angles(evidence):
    fig, axes = create(
        "Very-small-angle response",
        "BeamPROP raw paired response and tested numerical configurations",
        ncols=2, figsize=(10.2, 5.1),
    )
    data = []
    for ax, scope in zip(axes, MODE_LABELS):
        base = loss_bpm(bpm(evidence), scope).query("angle_deg <= 5")
        near = loss_bpm(bpm(evidence, P2_NEIGHBORS), scope).query("angle_deg <= 5")
        controls = loss_bpm(bpm(evidence, P2_CONTROLS), scope).query("angle_deg <= 5")
        points(ax, controls, color="#9b80ad", label="Numerical control", marker="x", size=4,
               alpha=0.65)
        points(ax, base, color=GREEN, label="Baseline", size=5)
        points(ax, near, color=GREEN, label="Supplemental angle", marker="D", filled=False)
        ax.set_title(MODE_LABELS[scope], loc="left")
        ax.set_ylabel("Additional insertion loss (dB)")
        angle_axis(ax, 0, 5.12, 1)
        data.extend((base, near, controls))
    axes[-1].legend(loc="upper right")
    footer(fig, "0° has no independent crossing. The sub-5° nonmonotonic response is configuration-dependent evidence.")
    return fig, loss_columns(pd.concat(data, ignore_index=True))


def mesh_angle_responses(evidence):
    fig, axes = create(
        "FullWAVE angle response by grid",
        "Uniform-grid P2 readout at 10 µm · P0 anchors reused once in each P1 series",
        ncols=2, figsize=(11.1, 5.1),
    )
    out = []
    p1 = fdtd(evidence)
    p0 = clean(fdtd(evidence, P0), grid_um=[0.25, 0.20])
    for ax, scope in zip(axes, MODE_LABELS):
        frame = pd.concat([loss_fdtd(p1, scope), loss_fdtd(p0, scope)], ignore_index=True)
        frame["display_trace"] = np.where(frame.grid_um.isin([0.24, 0.18]), "native_node_guide", "markers")
        for grid, values in frame.groupby("grid_um", sort=False):
            points(ax, values, color=GRIDS[grid], label=f"{grid:.2f} µm", filled=False,
                   marker="s" if grid in (0.24, 0.18) else "o", join=grid in (0.24, 0.18))
        ax.set_title(MODE_LABELS[scope], loc="left")
        ax.set_ylabel("Relative additional loss (dB)")
        angle_axis(ax, 39, 91, 10)
        out.append(frame)
    axes[-1].legend(loc="upper right", ncol=2)
    footer(fig, "Thin segments guide the eye between sampled nodes of the two dense series. Open markers show relative candidates.")
    frame = pd.concat(out, ignore_index=True)
    return fig, loss_columns(frame).assign(display_trace=frame.display_trace)


def key_angle_mesh(evidence):
    fig, axes = create(
        "Mesh response at four key angles",
        "FullWAVE matched configurations · P2 at 10 µm · adjacent-grid screen threshold 0.005 dB",
        nrows=2, ncols=2, figsize=(10.3, 7.0), sharex=True, sharey=True,
    )
    fig.subplots_adjust(top=0.81, bottom=0.16, hspace=0.48)
    base = fdtd(evidence, P0)
    port_spans = clean(evidence.table(P3_PORTS, "p3"), source=["P0"], port=["P2"])
    screen = evidence.table(P0_SCREEN, "p0")
    screen = clean(screen, port=["P2"], coarse_grid_um=[0.12], fine_grid_um=[0.10])
    frames = []
    for ax, angle in zip(axes, ANGLES):
        ax.set_title(f"{angle}°", loc="left")
        ax.axvspan(0.285, 0.328, color=LIGHT, zorder=0)
        ax.set_xticks([0.10, 0.15, 0.20, 0.25, 0.30])
        ax.set_xlim(0.09, 0.329)
        for scope, color, marker in (("fund", BLUE, "o"), ("guided", PURPLE, "s")):
            data = loss_fdtd(clean(base, angle_deg=[angle]), scope)
            qualification = screen[
                screen.angle_deg.eq(angle) &
                screen.scope.eq("fund" if scope == "fund" else "guided_relative_only")
            ]
            data["adjacent_0p12_to_0p10_status"] = qualification.screen_status.iloc[0]
            data["adjacent_0p12_to_0p10_change_db"] = qualification.abs_change_db.iloc[0]
            data["adjacent_screen_csv"] = P0_SCREEN
            data["adjacent_screen_row"] = qualification.source_row.iloc[0]
            spans = clean(port_spans, angle_deg=[angle],
                          scope=["fund" if scope == "fund" else "guided_relative_only"])
            spans = spans[["case_id", "available_span_db", "span_status", "source_csv", "source_row"]]
            spans = spans.rename(columns={key: f"port_{key}" for key in spans.columns if key != "case_id"})
            data = data.merge(spans, on="case_id", how="left", validate="one_to_one")
            points(ax, data[data.loss_db.notna()], x="grid_um", color=color,
                   label=MODE_LABELS[scope], marker=marker, join=True, filled=False)
            frames.append(data)
        ax.text(0.99, 0.92, "Incident quality\nfailure", ha="right", va="top",
                transform=ax.transAxes, color=GRAY, fontsize=8)
    for ax in (axes[0], axes[2]):
        ax.set_ylabel("Relative additional loss (dB)")
    for ax in axes[2:]:
        ax.set_xlabel("Spatial grid (µm)")
    axes[1].legend(loc="center right", bbox_to_anchor=(0.84, 0.67))
    edge = clean(port_spans, case_id=["a45_g0.10"], scope=["fund"]).available_span_db.iloc[0]
    footer(fig, "0.30/0.32 µm: incident quality failed. The 0.12→0.10 µm screen passes.\n"
           f"The 45° fundamental readout at 0.10 µm still varies {edge:.5f} dB across the 8–12 µm planes (P3 audit).")
    frame = pd.concat(frames, ignore_index=True)
    return fig, loss_columns(frame).join(frame.filter(regex=r"^(adjacent_|port_)"))


def historical_comparison(evidence):
    fig, axes = create(
        "Historical mixed-grid response versus matched grids",
        "Frozen v1.0 estimates and native nodes compared with unified FullWAVE grids",
        ncols=2, figsize=(11.2, 5.1),
    )
    source = evidence.table(P1_HISTORY, "p1")
    source = clean(source, solver=["FullWAVE"]).rename(columns={
        "value_db": "loss_db", "evidence": "evidence_path",
    })
    source["mode_scope"] = source.scope.replace({"guided_relative_only": "guided"})
    frames = []
    for ax, scope in zip(axes, MODE_LABELS):
        data = clean(source, mode_scope=[scope])
        old = clean(data, series=["frozen_historical_mixed"])
        native = clean(old, record_type=["native_solve_derived"])
        interpolated = clean(old, record_type=["interpolated_estimate"])
        ax.plot(old.sort_values("angle_deg").angle_deg, old.sort_values("angle_deg").loss_db,
                color=OCHRE, lw=1.2, ls="--")
        points(ax, native, color=OCHRE, label="v1.0 mixed native", marker="D", filled=False)
        points(ax, interpolated, color=OCHRE, label="v1.0 engineering interpolation", marker="+")
        frames.append(old)
        matched = clean(data, record_type=["independent_native_matched"])
        for grid, marker in ((0.24, "s"), (0.18, "o"), (0.10, "^")):
            nodes = matched[matched.grid_um.eq(grid) & matched.angle_deg.ge(45)]
            points(ax, nodes, color=GRIDS[grid], label=f"Matched {grid:.2f} µm",
                   marker=marker, join=grid != 0.10, filled=False, size=4)
            frames.append(nodes)
        ax.set_title(MODE_LABELS[scope], loc="left")
        ax.set_ylabel("Relative additional loss (dB)")
        angle_axis(ax, 43, 92, 5)
    axes[-1].legend(loc="upper right")
    footer(fig, "Historical source planes and configurations vary. All five observed same-grid series descend from 57.5° to 60° to 62.5°.")
    return fig, pd.concat(frames, ignore_index=True)


def shallow_peak(evidence):
    fig, (ax, inset) = create(
        "Shallow guided-mode maximum near 7.5°–7.75°",
        "BeamPROP scalar three-mode response · finer transverse grids and propagation steps",
        ncols=2, figsize=(11.1, 5.2), width_ratios=[1.25, 1],
    )
    context = pd.concat([bpm(evidence), bpm(evidence, P2_NEIGHBORS)], ignore_index=True)
    context = loss_bpm(context, "guided").query("6.5 <= angle_deg <= 9")
    context["panel"] = "neighborhood"
    points(ax, context, color=GREEN, label="Baseline / supplemental", marker="o")
    angle_axis(ax, 6.4, 9.1, 0.5)
    ax.set_title("Nominal sweep neighborhood", loc="left")
    ax.set_ylabel("Relative additional loss (dB)")
    ax.axvspan(7.5, 7.75, color=LIGHT, zorder=0)
    cases = clean(evidence.table(P2_PEAK, "p2"), scope=["guided"])
    cases = cases.melt(
        id_vars=["grid_um", "step_um", "source_csv", "source_row", "center_above_higher_flank_db"],
        value_vars=["loss_at_7p25_db", "loss_at_7p5_db", "loss_at_7p75_db"],
        var_name="source_field", value_name="loss_db",
    )
    cases["angle_deg"] = cases["source_field"].map(
        {"loss_at_7p25_db": 7.25, "loss_at_7p5_db": 7.5, "loss_at_7p75_db": 7.75}
    )
    cases["mode_scope"] = "guided"
    cases["modal_basis"] = "three_scalar_modes"
    cases["solver"] = "BeamPROP"
    cases["record_type"] = "native_numerical_control"
    cases["panel"] = "resolution_controls"
    for ((grid, step), rows), color in zip(cases.groupby(["grid_um", "step_um"], sort=False),
                                          (GREEN, BLUE, PURPLE, OCHRE)):
        points(inset, rows, color=color, label=f"{grid:g} / {step:g} µm", marker="s", join=True,
               filled=False)
    inset.axvspan(7.5, 7.75, color=LIGHT, zorder=0)
    angle_axis(inset, 7.19, 7.81)
    inset.set_xticks([7.25, 7.5, 7.75])
    inset.yaxis.set_major_formatter(StrMethodFormatter("{x:.4f}"))
    inset.set_title("Numerical resolution controls", loc="left")
    inset.set_ylabel("Relative additional loss (dB)")
    inset.legend(loc="lower right", title="Grid / step")
    footer(fig, "The order of the 7.50° and 7.75° samples changes with resolution. The physical peak position remains open.")
    columns = ["panel", "angle_deg", "loss_db", "mode_scope", "modal_basis", "solver", "grid_um",
               "step_um", "record_type", "center_above_higher_flank_db", "source_field",
               "source_csv", "source_row"]
    return fig, pd.concat([context, cases], ignore_index=True).reindex(columns=columns)


def solver_comparison(evidence):
    fig, (ax, plane) = create(
        "BeamPROP and FullWAVE solver diagnostics",
        "Representative angles and the 40° readout comparison · independent port and modal caveats",
        ncols=2, figsize=(11.4, 5.3), width_ratios=[1.35, 1],
    )
    representative = (5, 10, 15, 20, 30, 40, 45)
    b = clean(evidence.table(P4_BPM, "p4"), angle_deg=representative,
              stage=["baseline", "fine_grid_and_step", "phase3_corrected_45_context"])
    b = b.rename(columns={"fund_il_db": "loss_db"})
    b["solver"] = "BeamPROP"
    b["modal_basis"] = "scalar_fundamental"
    b["panel"] = "representative_angles"
    b["status"] = "native_comparison_candidate"
    for stage, label, marker, filled in (
        ("baseline", "BeamPROP baseline", "o", True),
        ("fine_grid_and_step", "BeamPROP fine", "D", False),
        ("phase3_corrected_45_context", "45° BPM context", "v", False),
    ):
        points(ax, clean(b, stage=[stage]), color=GREEN, label=label, marker=marker, filled=filled)
    central = loss_fdtd(clean(fdtd(evidence, P0), angle_deg=[45], grid_um=[0.10]), "fund")
    central["panel"] = "representative_angles"
    central["status"] = "native_unmatched_configuration"
    p4 = evidence.table(P4_MESH, "p4")
    p4 = clean(p4, quantity=["fundamental_relative_IL"])
    port = p4.melt(
        id_vars=["distance_um", "source_csv", "source_row", "status"],
        value_vars=["fullwave_024_db", "fullwave_018_db", "bpm_baseline_db", "bpm_finest_db"],
        var_name="quantity", value_name="loss_db",
    )
    port["angle_deg"] = 40
    final = evidence.table(P4_FINAL, "p4")
    bpm_grid = b.loc[b.angle_deg.eq(40)].set_index("stage").grid_um
    port["grid_um"] = port.quantity.map({"fullwave_024_db": 0.24, "fullwave_018_db": 0.18,
                                         "bpm_baseline_db": bpm_grid["baseline"],
                                         "bpm_finest_db": bpm_grid["fine_grid_and_step"]})
    port["panel"] = "40_degree_readout"
    port["solver"] = np.where(port.quantity.str.startswith("fullwave"), "FullWAVE", "BeamPROP")
    port["modal_basis"] = np.where(port.solver.eq("FullWAVE"), "vector_fundamental", "scalar_fundamental")
    finer = clean(evidence.table(P1, "p1"), angle_deg=[40], grid_um=[0.12], scope=["fund"],
                  port=["P2"], matched_native_verified=[True]).rename(columns={"excess_il_db": "loss_db"})
    finer["panel"] = "40_degree_readout"
    finer["modal_basis"] = "vector_fundamental"
    finer["quantity"] = "fullwave_012_db"
    value_40 = clean(final, angle_deg=[40]).fullwave_p2_fund_il_db.iloc[0]
    if not np.isclose(clean(finer, distance_um=[10]).loss_db.iloc[0], value_40):
        raise ValueError("P4 40° final value differs from the audited 0.12 µm P1 pair.")
    port = pd.concat([port, finer], ignore_index=True)
    at40 = clean(port, distance_um=[10], solver=["FullWAVE"]).copy()
    at40["panel"] = "representative_angles"
    for grid in (0.24, 0.18, 0.12):
        at_grid = clean(at40, grid_um=[grid])
        points(ax, at_grid, color=GRIDS[grid], label=f"FullWAVE {grid:.2f} µm", marker="s", filled=False)
        points(plane, clean(port, solver=["FullWAVE"], grid_um=[grid]), x="distance_um",
               color=GRIDS[grid], label=f"FullWAVE {grid:.2f} µm", marker="s", filled=False)
    points(ax, central, color=PURPLE, label="45° P0 candidate", marker="^", filled=False)
    for key, name, ls in (("bpm_baseline_db", "BeamPROP baseline", "--"),
                          ("bpm_finest_db", "BeamPROP fine", ":")):
        value = port.loc[port.quantity.eq(key), "loss_db"].iloc[0]
        plane.axhline(value, color=GREEN, ls=ls, lw=1.2, label=name)
    missing = final.loc[final.fullwave_p2_fund_il_db.isna(),
                        ["angle_deg", "fullwave_status", "source_csv", "source_row"]].copy()
    missing = missing.rename(columns={"fullwave_status": "status"})
    missing["solver"] = "FullWAVE"
    missing["modal_basis"] = "vector_fundamental"
    missing["panel"] = "representative_angles"
    ax.scatter(missing.angle_deg, [0.035] * len(missing), transform=ax.get_xaxis_transform(),
               color=GRAY, marker="x", s=20, label="No qualified FullWAVE", zorder=5)
    ax.set_title("Representative angles", loc="left")
    angle_axis(ax, 3, 47, 5)
    ax.set_ylabel("Fundamental additional loss (dB)")
    ax.legend(loc="upper right", ncol=2)
    plane.set_title("40° FullWAVE planes", loc="left")
    plane.set_xlabel("FullWAVE readout distance (µm)")
    plane.set_ylabel("Fundamental additional loss (dB)")
    plane.set_xticks([8, 10, 12])
    plane.legend(loc="upper left")
    footer(fig, "BeamPROP reference lines use its own output plane. A calibrated common guided-modal comparison remains unavailable.")
    port["native_port_distance_um"] = port.distance_um.where(port.solver.eq("FullWAVE"))
    columns = ["panel", "angle_deg", "solver", "grid_um", "stage", "loss_db",
               "native_port_distance_um", "quantity", "modal_basis", "status",
               "source_csv", "source_row"]
    central["native_port_distance_um"] = central.distance_um
    at40["native_port_distance_um"] = at40.distance_um
    return fig, pd.concat([b, central, at40, port, missing], ignore_index=True).reindex(columns=columns)


def modal_difference(evidence):
    fig, (bax, fax) = create(
        "Fundamental minus guided additional insertion loss",
        "Within each solver, differences use the same native pair and reference configuration",
        ncols=2, figsize=(10.6, 5.0),
    )
    baseline = bpm(evidence)
    neighbors = bpm(evidence, P2_NEIGHBORS)
    beams = pd.concat([baseline, neighbors], ignore_index=True).rename(
        columns={"fund_extra_il_db": "fund_loss_db", "guided_extra_il_db": "guided_loss_db"}
    )
    beams["difference_db"] = beams.fund_loss_db - beams.guided_loss_db
    beams["modal_basis"] = "scalar_fundamental_minus_three_scalar_modes"
    fw = clean(fdtd(evidence), port=["P2"], grid_um=[0.18, 0.10])
    index = ["case_id", "angle_deg", "grid_um", "solver", "source_csv", "source", "distance_um",
             "record_type"]
    left = clean(fw, scope=["fund"])[index + ["source_row", "excess_il_db"]]
    right = clean(fw, scope=["guided_relative_only"])[index + ["source_row", "excess_il_db"]]
    vec = left.merge(right, on=index, suffixes=("_fund", "_guided"), validate="one_to_one")
    vec = vec.rename(columns={"excess_il_db_fund": "fund_loss_db",
                              "excess_il_db_guided": "guided_loss_db"})
    vec["difference_db"] = vec.fund_loss_db - vec.guided_loss_db
    vec["modal_basis"] = "vector_fundamental_minus_six_vector_overlaps"
    for record_type, label, marker, filled in (
        ("native_baseline", "Baseline", "o", True),
        ("native_neighbor", "Supplemental", "D", False),
    ):
        points(bax, clean(beams, record_type=[record_type]), y="difference_db", color=GREEN,
               label=label, marker=marker, filled=filled)
    for grid, values in vec.groupby("grid_um"):
        points(fax, values, y="difference_db", color=GRIDS[grid], label=f"{grid:.2f} µm",
               marker="s" if grid == 0.18 else "^", filled=False)
    for ax in (bax, fax):
        ax.set_ylabel("Fundamental − guided loss (dB)")
        ax.legend(loc="upper right")
    bax.set_title("BeamPROP · three scalar modes", loc="left")
    fax.set_title("FullWAVE · six vector overlaps", loc="left")
    angle_axis(bax, 0, 41, 10)
    angle_axis(fax, 39, 91, 10)
    footer(fig, "A separate power audit is needed to estimate radiation loss.")
    beams["source_row_fund"] = beams.source_row
    beams["source_row_guided"] = beams.source_row
    columns = ["angle_deg", "solver", "grid_um", "step_um", "fund_loss_db", "guided_loss_db",
               "difference_db", "modal_basis", "distance_um", "record_type", "case_id",
               "source_csv", "source_row_fund", "source_row_guided"]
    return fig, pd.concat([beams, vec], ignore_index=True).reindex(columns=columns)


def crosstalk(evidence):
    fig, axes = create(
        "Directional crosstalk and conditional resolution",
        "Native candidates and configuration-specific resolution lines · 1310 nm",
        nrows=2, ncols=2, figsize=(11.2, 7.3),
    )
    fig.subplots_adjust(top=0.81, bottom=0.13, hspace=0.62)
    p2 = bpm(evidence)
    p1 = clean(fdtd(evidence), grid_um=[0.18], scope=["fund"])
    tables = []
    for index, scope in enumerate(MODE_LABELS):
        frame = p2.rename(columns={
            f"{scope}_p3_candidate_db": "source_candidate_db",
            f"{scope}_p3_status": "status",
            f"{scope}_p3_floor_power": "floor_power",
        }).copy()
        frame["candidate_db"] = frame.source_candidate_db.where(
            frame.status.eq("candidate_above_background")
        )
        frame["threshold_db"] = 10 * np.log10(10 * frame.floor_power.where(frame.floor_power.gt(0)))
        frame["direction"] = "P3"
        frame["mode_scope"] = scope
        frame["modal_basis"] = "scalar_fundamental" if scope == "fund" else "three_scalar_modes"
        frame["threshold_definition"] = "10 dB above BeamPROP floor power"
        frame["evidence_path"] = frame.pair_evidence
        axes[index].set_title(f"BeamPROP P3 · {MODE_LABELS[scope].lower()}", loc="left")
        angle_axis(axes[index], 0, 41, 10)
        tables.append(frame)
    for index, direction in enumerate(("P3", "P4"), start=2):
        frame = clean(p1, port=[direction]).rename(columns={
            "xt_candidate_db": "source_candidate_db",
            "conditional_xt_threshold_db": "threshold_db",
        })
        frame["candidate_db"] = frame.source_candidate_db.where(
            frame.status.eq("resolved_in_configuration")
        )
        frame["direction"] = direction
        frame["mode_scope"] = "fund"
        frame["modal_basis"] = "vector_fundamental"
        frame["threshold_definition"] = "FullWAVE configuration-specific resolution"
        axes[index].set_title(f"FullWAVE {direction} · fundamental", loc="left")
        angle_axis(axes[index], 39, 91, 10)
        tables.append(frame)
    for ax, frame in zip(axes, tables):
        points(ax, frame.dropna(subset=["candidate_db"]), y="candidate_db",
               color=GREEN if frame.solver.iloc[0] == "BeamPROP" else BLUE,
               label="Native candidate", marker="o", size=4.2)
        points(ax, frame.dropna(subset=["threshold_db"]), y="threshold_db", color=GRAY,
               label="Conditional resolution", marker="v", filled=False, size=3.6, alpha=0.8)
        ax.set_ylabel("Crosstalk (dB)")
    axes[3].legend(loc="best")
    missing = p2[["angle_deg", "grid_um", "step_um", "solver", "p4_status",
                  "source_csv", "source_row"]].rename(columns={"p4_status": "status"}).copy()
    missing["direction"] = "P4"
    missing["mode_scope"] = "unavailable"
    missing["record_type"] = "missing"
    tables.append(missing)
    footer(fig, "FullWAVE uses 0.18 µm grid at 10 µm. BeamPROP P4 is unavailable. Open triangles show conditional thresholds.")
    columns = ["angle_deg", "solver", "direction", "mode_scope", "modal_basis", "grid_um", "step_um",
               "distance_um", "candidate_db", "threshold_db", "source_candidate_db", "status",
               "record_type", "threshold_definition", "source_csv", "source_row", "evidence_path"]
    return fig, pd.concat(tables, ignore_index=True).reindex(columns=columns)

def engineering_range(evidence):
    base = loss_bpm(bpm(evidence), "fund").query("5 <= angle_deg <= 40")
    med = loss_fdtd(clean(fdtd(evidence), grid_um=[0.18]), "fund")
    fine = loss_fdtd(clean(fdtd(evidence), grid_um=[0.10]), "fund")
    fig, axes = create(
        "Engineering range for routing",
        "5°–90° · solver-specific native data and candidate engineering model segments",
        nrows=2, ncols=1, figsize=(10.5, 7.7), sharex=True,
    )
    fig.subplots_adjust(top=0.82, bottom=0.12, hspace=0.51)
    frames = []
    for ax, scope in zip(axes, MODE_LABELS):
        if scope == "guided":
            base = loss_bpm(bpm(evidence), scope).query("5 <= angle_deg <= 40")
            med = loss_fdtd(clean(fdtd(evidence), grid_um=[0.18]), scope)
            fine = loss_fdtd(clean(fdtd(evidence), grid_um=[0.10]), scope)
        points(ax, base, color=GREEN, label="BeamPROP native", size=3.4)
        points(ax, med, color=BLUE, label="FullWAVE 0.18 µm native", filled=False, marker="s",
               size=3.7)
        points(ax, fine, color=PURPLE, label="FullWAVE 0.10 µm sensitivity nodes", filled=False, marker="^",
               size=4.0)
        frames.append(loss_columns(pd.concat([base, med, fine], ignore_index=True)))
        ax.axvline(5.153763, color=GRAY, linestyle=":", lw=1)
        ax.axvline(40, color="#9aa9bb", linestyle="-.", lw=0.8)
        ax.set_title(MODE_LABELS[scope], loc="left")
        ax.set_ylabel("Additional loss (dB)")
        angle_axis(ax, 4.5, 91, 10, label=ax is axes[-1])
    try:
        predictions = evidence.table("09_curve_fitting/engineering_predictions.csv", "p6")
    except FileNotFoundError:
        predictions = pd.DataFrame()
    if not predictions.empty:
        predictions = clean(predictions, primary_in_solver=[True])
        for ax, scope in zip(axes, MODE_LABELS):
            scope_mask = predictions.mode_scope.eq("fundamental")
            rows = predictions[scope_mask if scope == "fund" else ~scope_mask]
            for (segment, solver, model), values in rows.groupby(["segment_id", "solver", "model_type"]):
                values = values.sort_values("angle_deg")
                kind = "interpolation" if any(x in model.lower() for x in ("pchip", "interp")) else "fit"
                color = GREEN if solver == "BeamPROP" else BLUE
                ax.plot(values.angle_deg, values.predicted_db, color=color,
                        ls=":" if kind == "interpolation" else "--", lw=1.8,
                        label=f"{solver} candidate {kind}", zorder=1)
                values = values.copy()
                values["record_type"] = f"candidate_engineering_{kind}"
                frames.append(values)
    axes[0].legend(loc="upper right", ncol=2)
    footer(fig, "Vertical lines mark the 5.154° routing minimum and the 40° solver seam. Continuous cross-solver calibration is unavailable." if
           not predictions.empty else "Dotted vertical line: 5.154° routing minimum. Candidate model outputs are pending.")
    return fig, pd.concat(frames, ignore_index=True)



MODEL_TYPES = {
    "power": ("Power", "#977149", "-"),
    "exponential": ("Exponential", "#7e5885", "--"),
    "inverse_sine": ("Inverse sine", "#758747", ":"),
    "inverse_sine_power": ("Inverse-sine power", "#ac6861", "-."),
    "inverse_sine_quadratic": ("Inverse-sine quadratic", "#626e7a", "--"),
    "rational": ("Rational", "#417c87", "-."),
    "piecewise_linear": ("Piecewise linear", "#943f70", ":"),
    "pchip": ("PCHIP", "#154c86", "-"),
}


def figure_models(evidence):
    prefix = "09_curve_fitting/"
    approved = evidence.table(prefix + "engineering_predictions.csv", "p6")
    candidates = evidence.table(prefix + "model_candidate_predictions.csv", "p6")
    metrics = evidence.table(prefix + "model_metrics.csv", "p6")
    residuals = evidence.table(prefix + "model_residuals.csv", "p6")
    training = evidence.table(prefix + "native_training.csv", "p6")
    fig, axes = create(
        "Candidate models and their out-of-sample residuals",
        "Primary solver segments · native-angle training data and leave-one-angle-out validation",
        nrows=4, ncols=2, figsize=(12.2, 12.3),
    )
    fig.subplots_adjust(top=0.79, bottom=0.10, hspace=0.60, wspace=0.30)
    primary = approved[approved.primary_in_solver].drop_duplicates("segment_id")
    for row, segment in enumerate(primary.itertuples(index=False)):
        curves, residual = axes[row * 2: (row + 1) * 2]
        models = clean(candidates, segment_id=[segment.segment_id])
        data = clean(training, segment_id=[segment.segment_id])
        errors = clean(residuals, segment_id=[segment.segment_id], validation=["leave_angle_out"])
        scope = "fundamental" if segment.mode_scope == "fundamental" else (
            "3 scalar modes" if segment.solver == "BeamPROP" else "6 vector overlaps"
        )
        selected = segment.model_type
        curves.set_title(f"{segment.solver} {segment.grid_um:.2f} µm · {scope}", loc="left")
        residual.set_title(f"{MODEL_TYPES[selected][0]} selected · leave-angle-out residuals", loc="left")
        residual.axhline(0, lw=0.8, color="#7d8795")
        for model in sorted(MODEL_TYPES, key=lambda entry: entry == selected):
            label, color, ls = MODEL_TYPES[model]
            if model == selected:
                width, opacity = 1.9, 1
            else:
                width, opacity = 0.9, 0.75
            values = clean(models, model_type=[model]).sort_values("angle_deg")
            curves.plot(values.angle_deg, values.predicted_db, color=color, ls=ls, lw=width,
                        alpha=opacity)
            errors_model = clean(errors, model_type=[model]).dropna(subset=["residual_db"])
            points(residual, errors_model, y="residual_db", color=color, label=label,
                   marker="o" if model == selected else "x", filled=model == selected,
                   size=3.4 if model == selected else 2.6, alpha=opacity)
        points(curves, data, y="value_db", color=INK, label="Native training node", marker="o",
               filled=False, size=3.0)
        margin = (data.angle_deg.max() - data.angle_deg.min()) * 0.02
        for ax in (curves, residual):
            angle_axis(ax, data.angle_deg.min() - margin, data.angle_deg.max() + margin,
                       5 if segment.solver == "BeamPROP" else 10, label=row == 3)
            ax.yaxis.set_major_locator(MaxNLocator(5))
        curves.set_ylabel("Loss (dB)")
        residual.set_ylabel("Prediction − native (dB)")
    handles = [Line2D([], [], color=color, ls=ls, label=label)
               for label, color, ls in MODEL_TYPES.values()]
    handles.append(Line2D([], [], color=INK, ls="None", marker="o", mfc="white",
                          label="Native training node"))
    fig.legend(handles=handles, ncol=5, loc="upper left", bbox_to_anchor=(0.095, 0.849),
               borderaxespad=0)
    footer(fig, "FullWAVE 0.10 µm is a sensitivity series: 8 native nodes, 6 interior holdouts, 2 edge stress checks.\n"
           "The CSV retains these results and all primary-series validation metrics.")
    frames = []
    for frame, label in (
        (training, "native_training"), (candidates, "candidate_model_prediction"),
        (residuals, "model_residual"), (metrics, "model_metric"),
    ):
        frame = frame.copy()
        frame["figure_quantity"] = label
        frames.append(frame)
    return fig, pd.concat(frames, ignore_index=True)

BOARD_COMPARISON = "11_board_evaluation/board_comparison.csv"
BOARD_XT = "11_board_evaluation/directional_xt_coverage.csv"
BOARDS = ("G4", "variable_radius", "G5", "G6", "G7")
BOARD_NAMES = ("G4", "Variable\nradius", "G5", "G6", "G7")
SUMMARY_METRICS = (("mean", "Mean"), ("median", "Median"), ("p95", "P95"),
                   ("p99", "P99"), ("max", "Max."))


def figure_board_databases(evidence):
    comparison = evidence.table(BOARD_COMPARISON, "board")
    fig, axes = create(
        "Board engineering loss with v1.0 and v2.0",
        "Frozen routing geometry · 1,024 routes per board · matched v1.0 replay versus v2.0 hybrid",
        nrows=2, ncols=1, figsize=(11.4, 7.4),
    )
    fig.subplots_adjust(top=0.82, bottom=0.13, hspace=0.55)
    variants = (("v1_replay", "v1.0 replay", OCHRE, "o", -0.04),
                ("v2_candidate_hybrid", "v2.0 hybrid", BLUE, "s", 0.04))
    for ax, scope in zip(axes, MODE_LABELS):
        subset = clean(comparison, scope=[scope])
        for index, board in enumerate(BOARDS):
            for offset, (metric, _) in enumerate(SUMMARY_METRICS):
                center = index + 0.13 * (offset - 2)
                values = []
                for variant, version_label, color, marker, shift in variants:
                    value = subset.loc[(subset.scheme == board) & (subset.variant == variant),
                                       f"{metric}_db"].iloc[0]
                    if pd.notna(value):
                        ax.plot(center + shift, value, marker=marker, ms=4.4, mew=0.9,
                                color=color, mfc="white" if variant == "v1_replay" else color)
                        values.append((center + shift, value))
                if len(values) == 2:
                    ax.plot([p[0] for p in values], [p[1] for p in values], color="#a2adba", lw=0.8,
                            zorder=1)
        hybrid = subset[subset.variant.eq("v2_candidate_hybrid")].set_index("scheme").reindex(BOARDS)
        missing = hybrid.mean_db.isna().to_numpy()
        if missing.any():
            ax.plot(np.flatnonzero(missing), np.full(missing.sum(), 0.045),
                    transform=ax.get_xaxis_transform(), marker="x", color=GRAY, ls="None", ms=5)
        ax.set_title(MODE_LABELS[scope], loc="left")
        ax.set_xticks(range(len(BOARDS)), BOARD_NAMES)
        ax.tick_params(axis="x", length=0, pad=6)
        ax.set_xlim(-0.46, len(BOARDS) - 0.54)
        ax.set_ylabel("Route loss (dB)")
    handles = [Line2D([], [], ls="None", color=color, marker=marker, label=label)
               for _, label, color, marker, _ in variants]
    if comparison.loc[comparison.variant.eq("v2_candidate_hybrid"), "mean_db"].isna().any():
        handles.append(Line2D([], [], ls="None", color=GRAY, marker="x", label="v2.0 budget unavailable"))
    axes[0].legend(handles=handles, loc="upper left", ncol=3)
    footer(fig, "Within each scheme, left to right: mean, median, P95, P99, maximum.\n"
           "The hybrid uses candidate crossing updates with v1.0 fallbacks. Absolute full-board v2.0 remains unavailable.")
    return fig, comparison


def figure_five_boards(evidence):
    comparison = evidence.table(BOARD_COMPARISON, "board")
    coverage = evidence.table(BOARD_XT, "board")
    coverage["v2_degree_candidate_coverage_pct"] = (
        100 * coverage["v2_degree_lookup_with_candidate"] / coverage["events"].where(coverage.events.gt(0))
    )
    low, high, mean = (comparison[key] for key in ("stress_lo_mean_db", "stress_hi_mean_db", "mean_db"))
    has_bounds = low.notna() & high.notna() & mean.notna()
    interval_ok = has_bounds & low.le(mean) & high.ge(mean) & comparison.stress_route_count.eq(
        comparison.route_count_with_budget
    )
    comparison["plotted_stress_status"] = np.select(
        [interval_ok, has_bounds], ["displayed", "source_bounds_inconsistent"], default="unavailable"
    )
    fig, axes = create(
        "Five routing schemes under the v2.0 candidate budget",
        "Mean loss contributions, stress ranges and candidate directional crosstalk coverage",
        nrows=2, ncols=3, figsize=(13.0, 7.8),
    )
    fig.subplots_adjust(left=0.08, right=0.965, top=0.81, bottom=0.14, wspace=0.33, hspace=0.54)
    x = np.arange(len(BOARDS))
    stacks = (
        ("contribution_propagation_mean_db", "Propagation", "#406990"),
        ("contribution_planar_radiation_envelope_mean_db", "Planar bend", "#c0d1e1"),
        ("contribution_complete_lift_mean_db", "Complete lift", "#618e7c"),
        ("contribution_crossing_mean_db", "Crossing", "#cb925d"),
    )
    for row, scope in enumerate(MODE_LABELS):
        budget, stress, xt = axes[row * 3: (row + 1) * 3]
        m = comparison[comparison.scope.eq(scope)].set_index(["variant", "scheme"])
        for variant, offset, opacity in (("v1_replay", -0.17, 0.57),
                                          ("v2_candidate_hybrid", 0.17, 1.0)):
            budget_rows = m.loc[variant].reindex(BOARDS)
            complete = budget_rows[[key for key, _, _ in stacks]].notna().all(axis=1).to_numpy()
            bottom = np.zeros(len(x))
            for key, label, color in stacks:
                heights = budget_rows[key].to_numpy()
                budget.bar(x[complete] + offset, heights[complete], bottom=bottom[complete],
                           label=label if variant == "v2_candidate_hybrid" else None,
                           color=color, width=0.31, alpha=opacity)
                bottom[complete] += heights[complete]
        budget.set_title(f"{MODE_LABELS[scope]} · contributions", loc="left")
        budget.set_ylabel("Mean loss (dB)")
        if row == 0:
            budget.set_ylim(top=1.26 * budget.get_ylim()[1])
            budget.legend(loc="upper left", ncol=2, fontsize=7.3)
        for variant, label, color, shift in (("v1_replay", "v1.0", OCHRE, -0.11),
                                             ("v2_candidate_hybrid", "v2.0 hybrid", BLUE, 0.11)):
            v = m.loc[variant].reindex(BOARDS)
            center = v.mean_db.to_numpy()
            low = v.stress_lo_mean_db.to_numpy()
            high = v.stress_hi_mean_db.to_numpy()
            complete = v.plotted_stress_status.eq("displayed").to_numpy()
            stress.vlines(x[complete] + shift, low[complete], high[complete], color=color, lw=2)
            stress.plot(x + shift, center, 'o', ms=4.5, color=color, label=label)
        stress.set_title(f"{MODE_LABELS[scope]} · mean stress", loc="left")
        stress.set_ylabel("Mean route loss (dB)")
        if row == 0:
            stress.legend(loc="upper left")
        crosstalk = coverage[coverage.scope.eq(scope)].set_index(["local_port", "scheme"])
        for direction, color, marker, offset in (
            ("P3", GREEN, "o", -0.13), ("P4", PURPLE, "s", 0.13),
        ):
            c = crosstalk.loc[direction].reindex(BOARDS)
            xt.plot(x + offset, c["v2_degree_candidate_coverage_pct"], ls="None", marker=marker, ms=5,
                    color=color, mfc="white", label=direction)
        xt.set_title(f"{MODE_LABELS[scope]} · XT candidates", loc="left")
        xt.set_ylabel("Directional events covered (%)")
        largest = crosstalk["v2_degree_candidate_coverage_pct"].max()
        upper = max(0.12, 1.25 * largest) if np.isfinite(largest) else 1
        xt.set_ylim(-0.06 * upper, upper)
        xt.yaxis.set_major_locator(MaxNLocator(5))
        if row == 0:
            xt.legend(loc="upper left")
        for ax in (budget, stress, xt):
            ax.set_xticks(x, BOARD_NAMES)
            ax.tick_params(axis="x", length=0)
            ax.set_xlim(-0.50, len(BOARDS) - 0.5)
    footer(fig, "Contributions: v1.0 light bars (left), v2.0 hybrid solid bars (right) where available. Stress bars require complete, ordered bounds.\n"
           "XT coverage counts degree-lookup candidates. Calibrated directional board XT coverage is 0%.")
    comparison["panel_source"] = "loss_contributions_and_stress"
    coverage["panel_source"] = "directional_crosstalk_coverage"
    return fig, pd.concat([comparison, coverage], ignore_index=True)


def write_figure(output, number, figure, csv):
    output.mkdir(parents=True, exist_ok=True)
    stem = output / f"fig{number:02}_{FIGURES[number]}"
    csv.to_csv(stem.with_suffix(".csv"), index=False, lineterminator="\n")
    try:
        figure.savefig(stem.with_suffix(".png"), dpi=300, metadata={"Software": "Matplotlib"})
        svg = stem.with_suffix(".svg")
        figure.savefig(svg, metadata={"Date": None})
        svg_text = svg.read_text(encoding="utf8")
        svg.write_text("\n".join(line.rstrip() for line in svg_text.splitlines()) + "\n",
                       encoding="utf8", newline="\n")
        figure.savefig(stem.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None})
    finally:
        plt.close(figure)
    print(f"{stem.name}: {len(csv)} CSV rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--experiment-root", type=Path, default=EXPERIMENT)
    parser.add_argument("--repo-root", type=Path, default=REPO)
    parser.add_argument("--output", type=Path, default=EXPERIMENT / "figures")
    parser.add_argument("--only", nargs="+", type=int, choices=tuple(FIGURES))
    parser.add_argument("--stage-root", action="append", default=[], metavar="STAGE=PATH",
                        help="Override an experiment root (p0 through p6 or board) before integration")
    args = parser.parse_args()
    stage_roots = dict((stage, Path(path)) for stage, path in
                       [setting.split("=", 1) for setting in args.stage_root])
    evidence = Evidence(args.experiment_root, args.repo_root, stage_roots)
    plots = {
        1: lambda e: angle_overview(e, "fund"),
        2: lambda e: angle_overview(e, "guided"),
        3: small_angles, 4: engineering_range, 5: mesh_angle_responses,
        6: key_angle_mesh, 7: historical_comparison, 8: shallow_peak,
        9: solver_comparison, 10: modal_difference, 11: crosstalk,
        12: figure_models, 13: figure_board_databases, 14: figure_five_boards,
    }
    for number in args.only or plots:
        if number not in plots:
            parser.error(f"Figure {number} requires the closeout model or board outputs")
        figure, csv = plots[number](evidence)
        write_figure(args.output, number, figure, csv)


if __name__ == "__main__":
    main()
