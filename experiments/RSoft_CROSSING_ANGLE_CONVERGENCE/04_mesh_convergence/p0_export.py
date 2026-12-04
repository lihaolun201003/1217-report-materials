"""Build shareable P0 CSVs, evidence index and plots from the native case ledger."""
import argparse
import ast
import csv
import json
import math
from pathlib import Path
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from p0_run import ANGLES, GRIDS, MATRIX, STUDY, case_name, read_json
from run_rsoft import digest, write_json

OUT = STUDY / "04_mesh_convergence"
FIG = STUDY / "figures"
COMPLETE = {"new_native", "strict_history", "mixed_native_strict_history"}
SCOPE = ("fund", "guided_relative_only")
MESH_COLORS = dict(zip(GRIDS, ("#6E7480", "#955D7D", "#685937", "#305C9B", "#558EAD",
                               "#A7432B", "#137A65", "#7D4294", "#9C5C17", "#2D3036")))
SOURCE_MARKERS = {"new_native": "o", "strict_history": "s", "mixed_native_strict_history": "D"}
SOURCE_NAMES = {"new_native": "New native", "strict_history": "Strict historical",
                "mixed_native_strict_history": "Mixed matched pair"}


def write_csv(path, rows, fields):
    tmp = path.with_suffix(".csv.tmp")
    with tmp.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def native_attempts(root):
    rows = []
    interrupted = {
        attempt.get("evidence_path")
        for state in (root / "state").glob("*.json")
        for attempt in read_json(state).get("attempt_history", [])
        if attempt.get("status") == "interrupted_environment"
    }
    for path in sorted((root / "runs").glob("*/*/attempt-*/execution.json")):
        job = read_json(path)
        traces = path.with_name("resource_trace.json")
        samples = read_json(traces) if traces.is_file() else []
        min_memory = min((s["available_bytes"] for s in samples), default=None)
        max_cpu = max((s["cpu_percent"] for s in samples), default=None)
        case_role = path.parent.parent.parent.name
        case, role = case_role.rsplit("_", 1)
        rows.append(dict(
            case_id=case, variant=role, attempt_path=path.parent.relative_to(root).as_posix(),
            input_sha256=job["parameters"]["input_sha256"],
            dispatch_estimated_bytes=job.get("estimated_job_bytes"),
            dispatch_available_bytes=job.get("dispatch_headroom", {}).get("available_bytes"),
            sampled_min_available_bytes=min_memory, sampled_peak_host_cpu_percent=max_cpu,
            peak_job_commit_bytes=(job.get("final_job_sample") or {}).get("peak_job_commit_bytes"),
            sampled_rank_rss_bytes=job.get("sampled_mpi_rank_aggregate_rss_bytes"),
            elapsed_s=job.get("time_s"), return_code=job.get("return_code"),
            status=("success" if job.get("success")
                    else "cancelled_memory_pressure" if job.get("cancellation_reason", "").startswith("host available memory")
                    else "failed" if "return_code" in job
                    else "interrupted_environment" if path.parent.relative_to(root).as_posix() in interrupted
                    else "running_at_snapshot"),
            timed_out=job.get("timed_out", False), cancelled=job.get("cancelled", False),
            solver_error_count=len(job.get("solver_errors", [])),
            resource_trace_sha256=digest(traces) if samples and "return_code" in job else None,
        ))
    return rows


def shared_resource_summary(root):
    path = root / "p0_shared_host.csv"
    if not path.is_file():
        return []
    groups = {}
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if not row.get("case_id") or not row.get("variant") or not row.get("beamprop_rss_bytes"):
                continue
            groups.setdefault((row["case_id"], row["variant"]), []).append(row)
    return [
        dict(case_id=case, variant=variant, sample_count=len(samples),
             fullwave_active_samples=sum(int(r["fullwave_processes"]) > 0 for r in samples),
             beamprop_overlap_samples=sum(int(r["beamprop_processes"]) > 0 and int(r["fullwave_processes"]) > 0
                                          for r in samples),
             min_phys_available_bytes=min(int(r["phys_available_bytes"]) for r in samples),
             max_system_commit_bytes=max((int(r["system_commit_bytes"]) for r in samples
                                          if r["system_commit_bytes"]), default=None),
             max_pagefile_used_bytes=max(int(r["pagefile_used_bytes"]) for r in samples),
             mean_host_cpu_percent=sum(float(r["cpu_percent"]) for r in samples) / len(samples),
             max_beamprop_rss_bytes=max(int(r["beamprop_rss_bytes"]) for r in samples))
        for (case, variant), samples in sorted(groups.items())
    ]


def dispatch_evidence(root, key):
    entries = []
    for record in sorted((root / "runs").glob(f"{key}_*/*/deferred.json")):
        data = read_json(record)
        raw = re.search(r"Native dispatch deferred: (\{.*\}), estimated job bytes (\d+), "
                        r"consecutive high CPU samples (\d+)$", data["reason"])
        entry = dict(evidence_path=record.relative_to(root).as_posix(), sha256=digest(record),
                     estimated_job_bytes=data["estimated_bytes"])
        if raw:
            sample = ast.literal_eval(raw[1])
            entry.update(last_available_bytes=sample["available_bytes"],
                         last_memory_percent=sample["memory_percent"], last_cpu_percent=sample["cpu_percent"],
                         estimated_post_launch_memory_percent=sample["estimated_post_launch_memory_percent"],
                         consecutive_high_cpu_samples=int(raw[3]))
        entries.append(entry)
    return entries


def snapshot_status(root, key, state):
    status = state.get("status", "not_run")
    role = state.get("active_variant")
    if status != "running" or not role:
        return status
    entries = sorted((root / "runs" / f"{key}_{role}").glob("*/*/execution.json"))
    if entries:
        latest = read_json(entries[-1])
        if "logical_cpu_affinity" in latest and "return_code" not in latest:
            return "running"
    return "dispatch_check"


def summarize(root):
    matrix, data, evidence = [], [], []
    for priority, (angle, grid) in enumerate(MATRIX, 1):
        key = case_name(angle, grid)
        path = root / "state" / (key + ".json")
        state = read_json(path) if path.is_file() else {}
        row = dict(case_id=key, phase="P0", angle_deg=angle, grid_um=grid,
                   queue_priority=priority, status=snapshot_status(root, key, state),
                   reason=state.get("reason", ""), active_variant=state.get("active_variant", ""))
        matrix.append(row)
        for obs in state.get("observables", []):
            if "excess_il_db" in obs:
                replay = -10 * math.log10(obs["pair_tail_ratio"] / obs["control_tail_ratio"])
                if not math.isclose(replay, obs["excess_il_db"], abs_tol=1e-12):
                    raise ValueError(f"De-embedding replay disagrees in {key}")
            value = dict(obs)
            if value["port"] == "P2":
                value.pop("observed_floor", None)
            if value["scope"] == "guided_relative_only" and "control_tail_ratio" in value:
                value["absolute_calibration_state"] = (
                    "straight_power_over_unity"
                    if value["control_tail_ratio"] > 10 ** (.005 / 10) else "relative_only"
                )
            data.append(dict(case_id=key, angle_deg=angle, grid_um=grid,
                             case_status=row["status"], **value))
        variants = state.get("variants", {})
        resource = dispatch_evidence(root, key)
        if variants or state.get("attempt_history") or resource:
            evidence.append(dict(case_id=key, status=row["status"], variants=variants,
                                 attempts=state.get("attempt_history", []), dispatch_observations=resource))
    return matrix, data, evidence


def comparisons(data, observed_only=False):
    rows = []
    eligible = {
        (row["angle_deg"], row["grid_um"], row["port"], row["scope"]): row
        for row in data if row["distance_um"] == 10 and row["case_status"] in COMPLETE
    }
    for angle in sorted(ANGLES):
        grids = (
            [g for g in GRIDS if "excess_il_db" in eligible.get((angle, g, "P2", "fund"), {})]
            if observed_only else GRIDS
        )
        for coarse, fine in zip(grids, grids[1:]):
            gaps = sum(coarse > x > fine for x in GRIDS)
            for port, scope, field, tolerance in (
                ("P2", "fund", "excess_il_db", .005),
                ("P2", "guided_relative_only", "excess_il_db", .005),
                ("P3", "fund", "xt_candidate_db", 1.0),
                ("P4", "fund", "xt_candidate_db", 1.0),
            ):
                a = eligible.get((angle, coarse, port, scope), {})
                b = eligible.get((angle, fine, port, scope), {})
                delta = None
                if field in a and field in b:
                    delta = abs(a[field] - b[field])
                    status = "within_project_threshold" if delta <= tolerance else "exceeds_project_threshold"
                elif a and b:
                    status = "not_comparable_at_observed_resolution"
                else:
                    status = "missing_observation"
                rows.append(dict(angle_deg=angle, coarse_grid_um=coarse, fine_grid_um=fine,
                                 intervening_target_grids=gaps, port=port, scope=scope,
                                 abs_change_db=delta, threshold_db=tolerance, screen_status=status))
    return rows


def core_rows(data, scope):
    return [row for row in data if row["scope"] == scope and row["port"] == "P2"
            and row["distance_um"] == 10 and row["case_status"] in COMPLETE and "excess_il_db" in row]


def save(fig, name):
    for ext in ("png", "svg", "pdf"):

        path = FIG / f"{name}.{ext}"
        metadata = {"Date": None} if ext == "svg" else {"CreationDate": None, "ModDate": None} if ext == "pdf" else {}
        fig.savefig(path, dpi=180, bbox_inches="tight", metadata=metadata)
        if ext == "svg":
            content = path.read_text(encoding="utf-8")
            path.write_text("\n".join(line.rstrip() for line in content.splitlines()) + "\n",
                            encoding="utf-8", newline="\n")
    plt.close(fig)


def plot(data, matrix):
    plt.rcParams.update({"figure.facecolor": "white", "font.size": 10, "svg.fonttype": "none",
                         "pdf.fonttype": 42, "svg.hashsalt": "rsoft-p0", "axes.spines.top": False, "axes.spines.right": False})
    colors = dict(zip(sorted(ANGLES), ("#216869", "#B94530", "#826322", "#425E91")))
    markers = SOURCE_MARKERS
    source_name = SOURCE_NAMES
    for xkey, grouping, name in (("grid_um", "angle_deg", "p0_mesh_response"),
                                 ("angle_deg", "grid_um", "p0_matched_angle_response")):
        fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0), sharey=True, layout="constrained")
        for ax, scope, title in zip(axes, SCOPE, ("Fundamental mode", "Six-mode relative candidate")):
            rows = core_rows(data, scope)
            groups = sorted({r[grouping] for r in rows})
            for group in groups:
                values = sorted((r for r in rows if r[grouping] == group), key=lambda r: r[xkey])
                color = colors[group] if grouping == "angle_deg" else MESH_COLORS[group]
                label = f"{group:g}°" if grouping == "angle_deg" else f"{group:g} µm"
                ax.plot([r[xkey] for r in values], [r["excess_il_db"] for r in values],
                        linewidth=1.0, alpha=.72, color=color, label=label)
                for r in values:
                    ax.scatter(r[xkey], r["excess_il_db"], marker=markers[r["case_status"]],
                               s=39, color=color, zorder=3)
            ax.set_title(title, loc="left", fontsize=11, fontweight="semibold")
            ax.set_xlabel("Mesh spacing (µm)" if xkey == "grid_um" else "Crossing angle (°)")
            ax.grid(axis="y", alpha=.23)
            ax.set_xticks(sorted(GRIDS) if xkey == "grid_um" else sorted(ANGLES))
            if xkey == "grid_um":
                ax.tick_params(axis="x", labelrotation=45)
                ax.invert_xaxis()
            if groups:
                ax.legend(frameon=False, ncols=2, fontsize=8)
        axes[0].set_ylabel("Matched excess insertion loss (dB)")
        present = [s for s in markers if any(r["case_status"] == s for r in data)]
        handles = [plt.Line2D([], [], marker=markers[s], color="#202931", linewidth=0,
                              label=source_name[s]) for s in present]
        if handles:
            fig.legend(handles=handles, frameon=False, loc="outside lower center", ncols=len(handles))
        save(fig, name)

    fig, axes = plt.subplots(1, 2, figsize=(9.4, 4.3), layout="constrained")
    gaps = (
        ("x", "#993B35", "Native measurement rejected", {"failed_quality", "failed_trace"}),
        ("^", "#535D70", "Resource deferred", {"resource_deferred"}),
        ("+", "#7C5168", "Execution incomplete", {"interrupted_environment", "failed_native", "failed_dispatch"}),
    )
    gap_statuses = set().union(*(statuses for _, _, _, statuses in gaps))
    for ax, scope, title in zip(axes, SCOPE, ("Fundamental mode", "Six-mode relative candidate")):
        rows = core_rows(data, scope)
        observed = {(r["angle_deg"], r["grid_um"]) for r in rows}
        empty = [r for r in matrix if (r["angle_deg"], r["grid_um"]) not in observed
                 and r["status"] not in gap_statuses]
        if empty:
            ax.scatter([r["angle_deg"] for r in empty], [r["grid_um"] for r in empty],
                       s=32, c="#C8CDD3", marker="s", label="No usable observation")
        for marker, color, label, statuses in gaps:
            points = [r for r in matrix if r["status"] in statuses]
            if points:
                ax.scatter([r["angle_deg"] for r in points], [r["grid_um"] for r in points],
                           s=38, c=color, marker=marker, label=label)
        if rows:
            values = ax.scatter([r["angle_deg"] for r in rows], [r["grid_um"] for r in rows],
                                s=58, c=[r["excess_il_db"] for r in rows], marker="s", cmap="viridis")
            fig.colorbar(values, ax=ax, label="Excess IL (dB)", shrink=.84)
        ax.set_xticks(sorted(ANGLES))
        ax.set_yticks(sorted(GRIDS))
        ax.set_xlabel("Crossing angle (°)")
        ax.set_title(title, loc="left", fontsize=11, fontweight="semibold")
    axes[0].set_ylabel("Mesh spacing (µm)")
    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, frameon=False, loc="outside lower center", ncols=len(handles), fontsize=9)
    save(fig, "p0_angle_mesh_matrix")


def through_plane_diagnostics(data):
    by_case = {}
    for row in data:
        if (row["case_status"] in COMPLETE and row["port"] == "P2"
                and row["scope"] == "fund" and "excess_il_db" in row):
            by_case.setdefault(row["case_id"], []).append(row)
    diagnostics = []
    for case, rows in by_case.items():
        values = {r["distance_um"]: r["excess_il_db"] for r in rows}
        if set(values) != {8., 10., 12.}:
            continue
        span = max(values.values()) - min(values.values())
        diagnostics.append(dict(case_id=case, angle_deg=rows[0]["angle_deg"],
                                grid_um=rows[0]["grid_um"], source=rows[0]["case_status"],
                                fund_at_8_um_db=values[8.], fund_at_10_um_db=values[10.],
                                fund_at_12_um_db=values[12.], span_db=span,
                                marker="above_project_il_tolerance" if span > .005 else "within_project_il_tolerance"))
    return diagnostics


def mode_differences(data):
    guided = {r["case_id"]: r["excess_il_db"] for r in core_rows(data, "guided_relative_only")}
    return [
        dict(case_id=r["case_id"], angle_deg=r["angle_deg"], grid_um=r["grid_um"],
             case_status=r["case_status"], fundamental_excess_il_db=r["excess_il_db"],
             six_mode_relative_excess_il_db=guided[r["case_id"]],
             fundamental_minus_six_mode_db=r["excess_il_db"] - guided[r["case_id"]])
        for r in core_rows(data, "fund") if r["case_id"] in guided
    ]


def mesh_legend(grids):
    return [plt.Line2D([], [], color=MESH_COLORS[g], linewidth=1.7, label=f"{g:g} µm")
            for g in sorted(grids)]


def source_legend(rows):
    return [plt.Line2D([], [], marker=marker, color="#202931", linewidth=0, label=SOURCE_NAMES[state])
            for state, marker in SOURCE_MARKERS.items() if any(row["case_status"] == state for row in rows)]


def plot_port_diagnostics(data, difference):
    if difference:
        fig, ax = plt.subplots(figsize=(6.6, 4.2), layout="constrained")
        grids = {r["grid_um"] for r in difference}
        for grid in sorted(grids):
            points = sorted((r for r in difference if r["grid_um"] == grid), key=lambda r: r["angle_deg"])
            ax.plot([r["angle_deg"] for r in points], [r["fundamental_minus_six_mode_db"] for r in points],
                    linewidth=1.1, color=MESH_COLORS[grid], alpha=.75)
            for r in points:
                ax.scatter(r["angle_deg"], r["fundamental_minus_six_mode_db"], s=40,
                           color=MESH_COLORS[grid], marker=SOURCE_MARKERS[r["case_status"]], zorder=3)
        ax.set(xlabel="Crossing angle (°)", ylabel="Fundamental − six-mode relative excess IL (dB)",
               xticks=sorted(ANGLES))
        ax.grid(axis="y", alpha=.2)
        ax.legend(handles=mesh_legend(grids), frameon=False, fontsize=8, ncols=2)
        sources = source_legend(difference)
        fig.legend(handles=sources, frameon=False, loc="outside lower center", ncols=len(sources))
        save(fig, "p0_modal_excess_difference")

    rows = [r for r in data if r["distance_um"] == 10 and r["scope"] == "fund"
            and r["port"] in ("P3", "P4") and r["case_status"] in COMPLETE
            and "conditional_xt_threshold_db" in r]
    if rows:
        fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2), sharey=True, layout="constrained")
        for ax, port in zip(axes, ("P3", "P4")):
            for r in rows:
                if r["port"] != port:
                    continue
                color = MESH_COLORS[r["grid_um"]]
                ax.scatter(r["angle_deg"], r["conditional_xt_threshold_db"], marker="v", s=41,
                           facecolors="none", edgecolors=color, linewidths=1.1)
                if "xt_candidate_db" in r:
                    ax.scatter(r["angle_deg"], r["xt_candidate_db"], marker=SOURCE_MARKERS[r["case_status"]],
                               color=color, s=31, zorder=3)
            ax.set(title=port, xlabel="Crossing angle (°)", xticks=sorted(ANGLES))
            ax.grid(axis="y", alpha=.2)
        axes[0].set_ylabel("Fundamental crosstalk (dB)")
        grids = {r["grid_um"] for r in rows}
        handles = mesh_legend(grids)
        handles.append(plt.Line2D([], [], marker="v", markerfacecolor="none", color="#202931",
                                  linewidth=0, label="Conditional resolution line"))
        handles.extend(source_legend([r for r in rows if "xt_candidate_db" in r]))
        fig.legend(handles=handles, frameon=False, loc="outside lower center", ncols=min(len(handles), 4))
        save(fig, "p0_directional_resolution")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-root", type=Path, required=True)
    args = parser.parse_args()
    root = args.native_root.resolve(strict=True)
    matrix, data, evidence = summarize(root)
    FIG.mkdir(exist_ok=True)
    manifest = dict(
        phase="P0", frozen_main="922eb87d3aa174afe2ff72b4132c88d77dbf3cf3",
        phase5_comparison="27a1c011858c0da46501a6cb1b1f9445b00f1a91",
        branch="codex/rsoft-crossing-angle-convergence",
        solver="RSoft FullWAVE 2020.03", baseline_mpi_ranks=4, fine_grid_simultaneous_cases=1,
        model=dict(wavelength_um=1.31, core_index=1.5065, cladding_index=1.5,
                   width_normal_um=7, height_um=7, pml_width_um=2,
                   domain_xyz_um=[[-18, 18], [0, 10], [-18, 18]],
                   symmetry="y-even TM fundamental", launch="Phase 3 native TM waveguide mode",
                   launch_z_um=-14, port_distances_um=[8, 10, 12],
                   aperture_um=16, maximum_ct_um=150,
                   time_step="FullWAVE automatic; realized cdt is in native evidence"),
        evidence_roots=dict(new_native="native-root/runs",
                            cpu_benchmark="native-root/cpu_benchmark",
                            strict_history="phase3-history/02_fullwave_convergence"),
        input_fingerprint=read_json(root / "fingerprint.json"), cases=evidence,
    )
    write_csv(STUDY / "experiment_matrix.csv", matrix, list(matrix[0]))
    obs_fields = ("case_id angle_deg grid_um case_status port distance_um scope native_input_overlap_min "
                  "status pair_tail_ratio control_tail_ratio observed_floor excess_il_db tail_delta_db "
                  "conditional_xt_threshold_db xt_candidate_db absolute_calibration_state").split()
    write_csv(OUT / "p0_native_observables.csv", data, obs_fields)
    checks = comparisons(data)
    write_csv(OUT / "p0_adjacent_mesh_checks.csv", checks, list(checks[0]))
    write_csv(OUT / "p0_observed_mesh_changes.csv", comparisons(data, observed_only=True), list(checks[0]))
    attempts = native_attempts(root)
    if attempts:
        write_csv(OUT / "p0_native_attempts.csv", attempts, list(attempts[0]))
    shared = shared_resource_summary(root)
    if shared:
        write_csv(OUT / "p0_shared_resources.csv", shared, list(shared[0]))
    bench_results = [read_json(path) for path in sorted((root / "cpu_benchmark").glob("a*.json"))]
    if bench_results:
        write_json(OUT / "p0_cpu_benchmarks.json", dict(
            documentation="FullWAVE 2020.03 manual, sections 7.A.2 and 7.D",
            native_evidence_root="native-root/cpu_benchmark", benchmarks=bench_results,
        ))
    write_json(STUDY / "simulation_manifest.json", manifest)
    plot(data, matrix)
    difference = mode_differences(data)
    if difference:
        write_csv(OUT / "p0_modal_excess_difference.csv", difference, list(difference[0]))
    plot_port_diagnostics(data, difference)
    planes = through_plane_diagnostics(data)
    if planes:
        write_csv(OUT / "p0_through_plane_diagnostics.csv", planes, list(planes[0]))
    print({status: sum(row["status"] == status for row in matrix)
           for status in sorted({row["status"] for row in matrix})})


if __name__ == "__main__":
    main()
