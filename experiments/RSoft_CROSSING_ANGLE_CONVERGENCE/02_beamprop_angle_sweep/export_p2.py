"""Write P2 figures, resource summary, and the numerical handoff from native evidence."""
import csv
import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from reduce_p2 import ROOT, write_table
from run_p2 import FIXTURES


def read_rows(name):
    path = ROOT / name
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def save(fig, stem):
    out = ROOT / "figures"
    out.mkdir(exist_ok=True)
    for suffix in ("png", "svg", "pdf"):
        file = out / f"{stem}.{suffix}"
        fig.savefig(file, dpi=220, bbox_inches="tight")
        if suffix == "svg":
            content = file.read_text(encoding="utf-8")
            file.write_text("\n".join(line.rstrip() for line in content.splitlines()) + "\n", encoding="utf-8")
    plt.close(fig)


def plot_baseline(baseline, neighbors):
    if not baseline:
        return
    fig, axes = plt.subplots(3, 1, figsize=(8.4, 8.7), layout="constrained")
    x = [float(row["angle_deg"]) for row in baseline]
    for scope, name, color in (("fund", "Fundamental", "#1c547c"), ("guided", "Three guided modes", "#a74724")):
        axes[0].scatter(x, [float(r[f"{scope}_extra_il_db"]) for r in baseline], s=14, label=name, color=color)
        candidates = [r for r in baseline if r[f"{scope}_p3_status"] == "candidate_above_background"]
        levels = [r for r in baseline if r[f"{scope}_p3_status"] == "conditional_floor"
                  and r[f"{scope}_p3_floor_power"] and float(r[f"{scope}_p3_floor_power"]) > 0]
        axes[2].scatter([float(r["angle_deg"]) for r in candidates],
                        [float(r[f"{scope}_p3_candidate_db"]) for r in candidates],
                        s=14, color=color, label=f"{name}, above background")
        axes[2].scatter([float(r["angle_deg"]) for r in levels],
                        [10*math.log10(float(r[f"{scope}_p3_floor_power"]))+10 for r in levels],
                        s=18, marker="_", color=color, label=f"{name}, conditional threshold")
    axes[1].scatter(x, [float(r["fund_extra_il_db"])-float(r["guided_extra_il_db"]) for r in baseline],
                    s=14, color="#416958")
    axes[0].set_ylabel("Excess loss (dB)")
    axes[1].set_ylabel("Fundamental − guided (dB)")
    axes[2].set_ylabel("Forward P3 (dB)")
    for ax in axes:
        ax.set(xlim=(0, 40.5), xlabel="Crossing angle (°)")
        ax.grid(alpha=.20)
    axes[0].annotate("0°: no independent crossing", xy=(.16, .93), xycoords="axes fraction", va="top")
    for ax in (axes[0], axes[2]):
        ax.legend(fontsize=8, frameon=False)
    save(fig, "beamprop_baseline")

    fig, ax = plt.subplots(figsize=(7.6, 3.6), layout="constrained")
    for scope, name, color in (("fund", "Fundamental", "#1c547c"), ("guided", "Three guided modes", "#a74724")):
        for source, marker, label in ((baseline, "o", "baseline"), (neighbors, "D", "peak follow-up")):
            selected = [r for r in source if 5 <= float(r["angle_deg"]) <= 15]
            if selected:
                ax.scatter([float(r["angle_deg"]) for r in selected],
                           [float(r[f"{scope}_extra_il_db"]) for r in selected],
                           color=color, marker=marker, label=f"{name}, {label}", s=23)
    ax.set(xlim=(5, 15), xlabel="Crossing angle (°)", ylabel="Excess loss (dB)")
    ax.grid(alpha=.2)
    ax.legend(fontsize=8, frameon=False)
    save(fig, "beamprop_peak_neighborhood")

    fig, axs = plt.subplots(2, 1, figsize=(7.6, 6.5), sharex=True, layout="constrained")
    for scope, label, color in (("fund", "Fundamental", "#1c547c"), ("guided", "Guided modes", "#a74724")):
        for source, marker, entry in ((baseline, "o", "baseline"), (neighbors, "D", "extra angle")):
            selected = [r for r in source if float(r["angle_deg"]) <= 3.25]
            if not selected:
                continue
            axs[0].scatter([float(r["angle_deg"]) for r in selected],
                           [float(r[f"{scope}_extra_il_db"]) for r in selected],
                           color=color, marker=marker, label=f"{label}, {entry}", s=23)
            resolved = [r for r in selected if r[f"{scope}_p3_status"] == "candidate_above_background"]
            axs[1].scatter([float(r["angle_deg"]) for r in resolved],
                           [float(r[f"{scope}_p3_candidate_db"]) for r in resolved],
                           color=color, marker=marker, s=23)
    axs[0].set_ylabel("Excess loss (dB)")
    axs[1].set(xlim=(.15, 3.25), xlabel="Crossing angle (°)", ylabel="Forward P3 candidate (dB)")
    axs[0].legend(fontsize=8, frameon=False)
    for ax in axs:
        ax.grid(alpha=.2)
    save(fig, "beamprop_small_angle_peaks")


def plot_convergence(baseline, control):
    if not any(row["stage"] in ("control_0", "control_1", "peak_resolution") for row in control):
        return
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.7), layout="constrained")
    starts = {r["angle_deg"]: r for r in baseline}
    for column, stage, key, title in ((0, "control_0", "grid_um", "Transverse grid (µm)"),
                                      (1, "control_1", "step_um", "Propagation step (µm)")):
        selected = [r for r in control if r["stage"] == stage or (
            stage == "control_0" and r["stage"] == "peak_resolution" and r["step_um"] == "0.35")]
        angles = sorted({r["angle_deg"] for r in selected}, key=float)
        for a in angles:
            rows = [r for r in selected if r["angle_deg"] == a]
            for axis, scope in zip(axes[:, column], ("fund", "guided")):
                comparable = sorted([starts[a], *rows], key=lambda row: float(row[key]))
                axis.plot([float(r[key]) for r in comparable],
                          [float(r[f"{scope}_extra_il_db"]) for r in comparable],
                          ".-", linewidth=.8, label=f"{a}°")
                axis.set(xlabel=title, ylabel=("Fundamental" if scope == "fund" else "Guided") + " loss (dB)")
                axis.grid(alpha=.20)
        if angles:
            axes[0, column].legend(fontsize=7, frameon=False, ncol=2)
    save(fig, "beamprop_convergence")


def plot_peak_resolution(triplets):
    if not triplets:
        return
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2), layout="constrained")
    for ax, scope, title in zip(axes, ("fund", "guided"), ("Fundamental", "Three guided modes")):
        for r in triplets:
            if r["scope"] != scope:
                continue
            coordinates = [7.25, 7.5, 7.75]
            loss = [r[key] for key in ("loss_at_7p25_db", "loss_at_7p5_db", "loss_at_7p75_db")]
            label = f"{r['grid_um']} / {r['step_um']} µm"
            ax.plot(coordinates, loss, "o-", linewidth=1.1, markersize=4, label=label)
        ax.set(xlabel="Crossing angle (°)", ylabel=f"{title} excess loss (dB)", xticks=coordinates)
        ax.grid(alpha=.20)
    axes[1].legend(title="Grid / step", fontsize=8, frameon=False)
    save(fig, "beamprop_peak_resolution")


def resource_rows():
    rows = []
    for path in sorted((ROOT / "native_local").glob("*/attempt-*/execution.json")):
        with path.open(encoding="utf-8") as stream:
            result = json.load(stream)
        if result.get("status") == "running":
            continue
        trace = path.with_name("resource_trace.json")
        samples = json.loads(trace.read_text(encoding="utf-8")) if trace.is_file() else []
        first = result.get("initial_resources", {})
        fields = ("cpu_percent", "available_bytes", "commit_available_bytes", "disk_free_bytes",
                  "fullwave_processes")
        rows.append(dict(case=path.parent.parent.name, attempt=path.parent.name,
                         **{key: result.get(key) for key in ("status", "failure", "priority",
                            "return_code", "wall_s", "cpu_s", "peak_working_set_bytes",
                            "peak_job_commit_bytes")},
                         **{f"initial_{key}": first.get(key) for key in fields},
                         **{f"minimum_{key}": min((s[key] for s in samples), default=first.get(key))
                            for key in ("available_bytes", "commit_available_bytes", "disk_free_bytes")},
                         peak_sampled_host_cpu_percent=max((s["cpu_percent"] for s in samples),
                                                          default=first.get("cpu_percent"))))
    return rows


def assess(baseline, neighbors, control, queue):
    settings = ("grid_um", "step_um", "pad_um", "pade_order", "boundary", "grid_shift_fraction_xy")
    indexed = {tuple(row[key] for key in ("angle_deg", *settings)): row
               for row in queue if row["state"] == "paired_native"}
    triplets = []
    for grid, step in (("0.25", "0.35"), ("0.175", "0.35"), ("0.125", "0.175"), ("0.1", "0.125")):
        rows = [indexed.get((angle, grid, step, "24", "2", "BC_STBC", "0"))
                for angle in ("7.25", "7.5", "7.75")]
        if all(rows):
            for scope in ("fund", "guided"):
                powers = [float(row[f"{scope}_extra_il_db"]) for row in rows]
                triplets.append(dict(scope=scope, grid_um=grid, step_um=step,
                                     loss_at_7p25_db=powers[0], loss_at_7p5_db=powers[1],
                                     loss_at_7p75_db=powers[2],
                                     center_above_higher_flank_db=powers[1]-max(powers[0], powers[2])))
    acceptance = []
    for angle in FIXTURES:
        target = [row for row in queue if row["angle_deg"] == str(angle)
                  and row["stage"] not in ("baseline", "peak_neighbor", "small_peak_neighbor")]
        observed = [row for row in control if row["angle_deg"] == str(angle)]
        for scope in ("fund", "guided"):
            spans = {}
            for stage, key in (("control_0", "grid_um"), ("control_1", "step_um")):
                axis_rows = sorted((r for r in observed if r["stage"] == stage and r[key]),
                                   key=lambda r: float(r[key]))[:3]
                field = "fine_grid" if stage == "control_0" else "fine_step"
                spans[f"{field}_count"] = len(axis_rows)
                if len(axis_rows) != 3:
                    continue
                loss = [float(r[f"{scope}_extra_il_db"]) for r in axis_rows]
                spans[f"{field}_loss_span_db"] = max(loss)-min(loss)
                if all(r[f"{scope}_p3_status"] == "candidate_above_background" for r in axis_rows):
                    xt = [float(r[f"{scope}_p3_candidate_db"]) for r in axis_rows]
                    spans[f"{field}_p3_span_db"] = max(xt)-min(xt)
            controls = [r for r in observed if r["stage"] in
                        ("control_2", "control_3", "control_4", "control_5")]
            if controls:
                spans["other_controls_max_change_from_baseline_db"] = max(
                    abs(float(r[f"{scope}_change_from_baseline_db"])) for r in controls)
            acceptance.append(dict(angle_deg=angle, scope=scope, control_pairs_completed=len(observed),
                                   control_pairs_planned=len(target), **spans,
                                   status="pending" if len(observed) != len(target)
                                   else "review_fine_grid_step_boundary_port_and_solver"))
    return acceptance, triplets


def summarize():
    baseline = read_rows("beamprop_baseline_native.csv")
    control = read_rows("beamprop_convergence_native.csv")
    neighbors = read_rows("beamprop_peak_neighbors_native.csv")
    queue = read_rows("p2_queue.csv")
    resources = resource_rows()
    write_table("beamprop_runtime_resources.csv", resources)
    plot_baseline(baseline, neighbors)
    plot_convergence([*baseline, *neighbors], control)
    summary = {
        "baseline_pairs_done": len(baseline),
        "baseline_pairs_planned": sum(r["stage"] == "baseline" for r in queue),
        "baseline_reused_pairs": sum(r["pair_status"] == r["control_status"] == "phase3_native" for r in baseline),
        "baseline_new_pairs": sum(r["pair_status"] == r["control_status"] == "new_native" for r in baseline),
        "baseline_mixed_pairs": sum(r["pair_status"] != r["control_status"] for r in baseline),
        "baseline_angles_unavailable": [r["angle_deg"] for r in queue
                                        if r["stage"] == "baseline" and r["state"] != "paired_native"],
        "control_pairs_done": len(control),
        "control_unique_configs_done": len({tuple(r[key] for key in
            ("angle_deg", "grid_um", "step_um", "pad_um", "pade_order", "boundary", "grid_shift_fraction_xy"))
            for r in control}),
        "control_pairs_new_native": sum(r["pair_status"] == r["control_status"] == "new_native" for r in control),
        "control_pairs_reused": sum(r["pair_status"] == r["control_status"] == "phase3_native" for r in control),
        "peak_followup_pairs_done": len(neighbors),
        "control_pairs_planned": sum(r["stage"] not in ("baseline", "peak_neighbor", "small_peak_neighbor") for r in queue),
        "peak_followup_pairs_planned": sum(r["stage"] in ("peak_neighbor", "small_peak_neighbor") for r in queue),
        "new_native_successes": sum(r["status"] == "success" for r in resources),
        "failed_attempts": [{key: r[key] for key in ("case", "attempt", "failure")}
                            for r in resources if r["status"] == "failed"],
        "nonbaseline_by_stage": {stage: sum(r["stage"] == stage and r["state"] == "paired_native" for r in queue)
                                 for stage in sorted({r["stage"] for r in queue if r["stage"] != "baseline"})},
    }
    if resources:
        complete = [r for r in resources if r["status"] == "success"]
        if complete:
            summary.update(sum_new_wall_s=round(sum(r["wall_s"] for r in complete), 3),
                           sum_new_cpu_s=round(sum(r["cpu_s"] for r in complete), 3),
                           max_new_peak_working_set_bytes=max(r["peak_working_set_bytes"] for r in complete),
                           max_new_peak_commit_bytes=max(r["peak_job_commit_bytes"] for r in complete),
                           min_observed_host_available_bytes=min(r["minimum_available_bytes"] for r in complete),
                           min_observed_host_commit_available_bytes=min(
                               r["minimum_commit_available_bytes"] for r in complete))
    zoom = sorted([r for r in [*baseline, *neighbors] if 5 <= float(r["angle_deg"]) <= 15],
                  key=lambda r: float(r["angle_deg"]))
    peaks = []
    for left, row, right in zip(zoom, zoom[1:], zoom[2:]):
        if float(right["angle_deg"])-float(left["angle_deg"]) > 2:
            continue
        for scope in ("fund", "guided"):
            val = lambda r: float(r[f"{scope}_extra_il_db"])
            if val(row) > max(val(left), val(right)):
                peaks.append(dict(scope=scope, angle_deg=float(row["angle_deg"]), loss_db=val(row),
                                  left_angle_deg=float(left["angle_deg"]), right_angle_deg=float(right["angle_deg"]),
                                  above_higher_neighbor_db=val(row)-max(val(left), val(right)),
                                  status="C_pending_convergence_and_cross_solver"))
    summary["local_peaks_5_to_15_deg"] = peaks
    small_angles = sorted([r for r in [*baseline, *neighbors] if float(r["angle_deg"]) <= 4],
                          key=lambda r: float(r["angle_deg"]))
    small = []
    for left, row, right in zip(small_angles, small_angles[1:], small_angles[2:]):
        for scope in ("fund", "guided"):
            value = lambda member: float(member[f"{scope}_extra_il_db"])
            prominence = value(row)-max(value(left), value(right))
            if prominence > 0:
                small.append(dict(scope=scope, angle_deg=float(row["angle_deg"]), loss_db=value(row),
                                  left_angle_deg=float(left["angle_deg"]), right_angle_deg=float(right["angle_deg"]),
                                  above_higher_neighbor_db=prominence,
                                  status="C_pending_convergence_and_cross_solver"))
    summary["small_angle_peak_candidates"] = small
    write_table("beamprop_small_angle_peaks_native.csv", small)
    acceptance, resolution = assess(baseline, neighbors, control, queue)
    write_table("beamprop_acceptance.csv", acceptance)
    write_table("beamprop_peak_resolution.csv", resolution)
    if resolution:
        plot_peak_resolution(resolution)
        summary["matched_peak_triplets"] = resolution
    write_table("beamprop_peaks_native.csv", peaks)
    path = ROOT / "p2_status.json"
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    tmp.replace(path)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    summarize()
