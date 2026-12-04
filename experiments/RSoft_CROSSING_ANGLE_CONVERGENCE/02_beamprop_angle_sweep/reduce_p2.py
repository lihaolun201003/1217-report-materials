"""Validate matched monitor evidence and export independently solved P2 nodes."""
import csv
from concurrent.futures import ThreadPoolExecutor
import math
import os
import time

import numpy as np

from run_p2 import (BASE, OPTIONS, ROOT, cases, digest, monitor_data,
                    non_fullwave_affinity, resources, run_member, write_json)

REPOSITORY = ROOT.parents[2]
ANCHOR = 26.0
MIN_PORT_SEPARATION = 20.0
P3_CLEARANCE_DB = 10.0


def geometry(a, config):
    angle = math.radians(a)
    axial = 2 * ANCHOR / math.tan(angle)
    projected = 7 / math.cos(angle)
    return dict(guide_normal_width_um=projected * math.cos(angle),
                oblique_x_width_um=projected, length_um=axial,
                center_separation_each_end_um=ANCHOR,
                input_normal_distance_um=ANCHOR * math.cos(angle),
                input_cross_section_edge_gap_um=ANCHOR-(7+projected)/2,
                x_boundary_clearance_lower_um=config[2]-abs(config[0]*config[5])-projected/2)


def evidence(attempt):
    if attempt is None:
        return "", "", "", ""
    return (attempt.relative_to(REPOSITORY).as_posix(), digest(attempt / "design.ind"),
            digest(attempt / "out.mon"), digest(attempt / "log.txt"))


def reduce_pair(a, config, control, pair):
    c = monitor_data(control)
    p = monitor_data(pair)
    length = 2 * ANCHOR / math.tan(math.radians(a))
    if len(c) != len(p) or not np.allclose(c[:, 0], p[:, 0], rtol=0, atol=1e-7):
        raise ValueError("control and crossing do not sample the same z coordinates")
    if p[-1, 0] < length - OPTIONS["monitor_step_size"] - config[1]:
        raise ValueError("truncated output monitor")
    if abs(p[0, 1]-c[0, 1]) / c[0, 1] > 1e-5:
        raise ValueError("crossing and matching control input overlaps disagree")
    through = np.array([1, 3, 4])
    cross = np.array([5, 6, 7])
    p_normalized = p[:, 1:] / p[0, 1]
    c_normalized = c[:, 1:] / c[0, 1]
    separations = (p[:, 0] - length/2) * math.tan(math.radians(a))
    separated = np.flatnonzero(separations >= MIN_PORT_SEPARATION)
    if not len(separated):
        raise ValueError("output monitor does not reach independent-port separation")
    end = separated[-1]
    near = separated[-min(4, len(separated)):]
    if abs(p[0, 5]) / p[0, 1] > 1e-6:
        raise ValueError("input tilted guide overlap too high")
    row = dict(
        output_monitor_z_um=p[end, 0], output_monitor_separation_um=separations[end],
        separated_tail_samples=len(near), pair_input_fund_overlap=p[0, 1],
        control_input_fund_overlap=c[0, 1], pair_input_oblique_overlap=p[0, 5]/p[0, 1],
        total_plane_power_ratio=p_normalized[end, 1], p4_status="unavailable_forward_BPM",
        reflection_status="unavailable_forward_BPM",
        raw_p3_basis1=p_normalized[end, cross[1]-1], raw_p3_basis2=p_normalized[end, cross[2]-1],
    )
    for index in through:
        row[f"p2_mode{list(through).index(index)}_power_per_input"] = p_normalized[end, index-1]
    for scope, n in (("fund", 1), ("guided", 3)):
        t = through[:n] - 1
        x = cross[:n] - 1
        pt = p_normalized[:, t].sum(axis=1)
        ct = c_normalized[:, t].sum(axis=1)
        px = p_normalized[:, x].sum(axis=1)
        cx = c_normalized[:, x].sum(axis=1)
        if min(pt[end], ct[end]) <= 0 or np.min(pt[near]) <= 0 or np.min(ct[near]) <= 0:
            raise ValueError("nonpositive through power")
        il = -10*np.log10(pt[near] / ct[near])
        drift = float(np.ptp(px[near])) if len(near) >= 2 else None
        floor = max(float(cx[end]), drift) if drift is not None else None
        resolved = floor is not None and px[end] > 0 and px[end] >= 10**(P3_CLEARANCE_DB/10)*floor
        row.update({f"{scope}_extra_il_db": float(il[-1]),
                    f"{scope}_tail_span_il_db": float(np.ptp(il)) if len(near) >= 2 else None,
                    f"{scope}_p3_power": px[end], f"{scope}_p3_blank_power": cx[end],
                    f"{scope}_p3_tail_span_power": drift, f"{scope}_p3_floor_power": floor,
                    f"{scope}_p3_candidate_db": 10*math.log10(px[end]) if px[end] > 0 else None,
                    f"{scope}_p3_status": "candidate_above_background"
                    if resolved else "insufficient_tail" if floor is None else "conditional_floor"})
    return row


def write_table(filename, rows):
    if not rows:
        return
    path = ROOT / filename
    temporary = path.with_suffix(f".{os.getpid()}.{time.time_ns()}.tmp")
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def export(rows):
    write_table("p2_queue.csv", rows)
    complete = [row for row in rows if row["state"] == "paired_native"]
    baseline = sorted((row for row in complete if row["stage"] == "baseline"),
                      key=lambda row: row["angle_deg"])
    write_table("beamprop_baseline_native.csv", baseline)
    write_table("beamprop_peak_neighbors_native.csv",
                [row for row in complete if row["stage"] in ("peak_neighbor", "small_peak_neighbor")])
    by_angle = {row["angle_deg"]: row for row in complete
                if row["stage"] in ("baseline", "peak_neighbor", "small_peak_neighbor")}
    comparisons = []
    for row in complete:
        if row["stage"] in ("baseline", "peak_neighbor", "small_peak_neighbor") or row["angle_deg"] not in by_angle:
            continue
        base = by_angle[row["angle_deg"]]
        changes = {}
        for scope in ("fund", "guided"):
            changes[f"{scope}_change_from_baseline_db"] = (
                row[f"{scope}_extra_il_db"]-base[f"{scope}_extra_il_db"])
            if all(r[f"{scope}_p3_status"] == "candidate_above_background" for r in (row, base)):
                changes[f"{scope}_p3_change_from_baseline_db"] = (
                    row[f"{scope}_p3_candidate_db"] - base[f"{scope}_p3_candidate_db"])
        comparisons.append({**row, **changes})
    write_table("beamprop_convergence_native.csv", comparisons)


def inspect_case(row, exe, inputs, hashes, solver_hash, allow):
    a = row["angle_deg"]
    config = tuple(row[key] for key in ("grid_um", "step_um", "pad_um", "pade_order",
                                        "boundary", "grid_shift_fraction_xy"))
    finished, blocked = [], False
    for pair in (False, True):
        role = "pair" if pair else "control"
        state, attempt = run_member(exe, inputs, hashes, solver_hash, a, config, pair, allow)
        row[role + "_status"] = state
        for suffix, value in zip(("evidence", "design_sha256", "monitor_sha256", "log_sha256"),
                                 evidence(attempt)):
            row[role + "_" + suffix] = value
        finished.append(attempt)
        if state in ("resource_deferred", "P0 host resource reserve", "P0 resumed during idle-host retry", "paused", "operator pause",
                     "license unavailable"):
            allow = False
            blocked = True
    row["state"] = "incomplete"
    if all(finished):
        try:
            row.update(reduce_pair(a, config, *finished))
            row["state"] = "paired_native"
        except ValueError as error:
            row.update(state="invalid_native_pair", reason=str(error))
    return blocked


def process_queue(exe, inputs, hashes, solver_hash, inventory):
    from os import environ
    phase = environ.get("P2_QUEUE_PHASE", "all")
    angle_order = {a: i for i, a in enumerate((7.5, 10, 40, 5, 20, 30, 1))}
    small_stages = ("small_peak_neighbor", "small_peak_grid", "small_peak_step")
    def priority(item):
        stage, a, _ = item
        if stage == "baseline":
            return (0, a < 1, -a)
        if stage == "peak_neighbor":
            return (1, abs(a-7.5), a)
        if stage == "peak_resolution":
            return (2, abs(a-7.5), a)
        if stage in small_stages:
            return (4, small_stages.index(stage), -a)
        return (3 if a == 7.5 else 5, angle_order[a], stage)
    rows = []
    for stage, a, config in sorted(cases(), key=priority):
        g, z, pad, order, bc, shift = config
        row = dict(stage=stage, angle_deg=a, grid_um=g, step_um=z, pad_um=pad, pade_order=order,
                   boundary=bc, grid_shift_fraction_xy=shift, **geometry(a, config))
        inspect_case(row, exe, inputs, hashes, solver_hash, False)
        rows.append(row)
    export(rows)
    if inventory:
        return 0
    limits = {"baseline": ("baseline",), "peak": ("peak_neighbor", "peak_resolution"), "small": small_stages}
    groups = {}
    for row in rows:
        a = row["angle_deg"]
        classification = priority((row["stage"], a, None))[0]
        groups.setdefault(classification, []).append(row)
    setting = ROOT / "worker_limit.local"
    desired = 2 if setting.is_file() and setting.read_text().strip() == "2" else 1
    with ThreadPoolExecutor(max_workers=2 if desired == 2 else 1) as pool:
        for group, plan in groups.items():
            if group > 0 and any(r["stage"] == "baseline" and r["state"] != "paired_native" for r in rows):
                break
            pending = [row for row in plan if row["state"] == "incomplete"
                       and (phase == "all" or row["stage"] in limits.get(phase, ()))]
            while pending:
                selected = [pending.pop(0)]
                if desired == 2 and pending and dual_headroom():
                    first, next_row = selected[0], pending[0]
                    fields = ("angle_deg", "grid_um", "step_um", "pad_um",
                              "pade_order", "boundary", "grid_shift_fraction_xy")
                    if any(first[key] != next_row[key] for key in fields):
                        selected.append(pending.pop(0))
                futures = [pool.submit(inspect_case, row, exe, inputs, hashes, solver_hash, True)
                           for row in selected]
                blocked = [future.result() for future in futures]
                export(rows)
                if any(blocked):
                    states = {row[role + "_status"] for row in selected for role in ("control", "pair")}
                    if len(selected) == 2 and not (ROOT / "PAUSED").exists() and states & {
                        "resource_deferred", "P0 host resource reserve", "license unavailable"
                    }:
                        print("P2 reduces to one worker after resource or license pressure.", flush=True)
                        desired = 1
                        pending[:0] = [row for row in selected if row["state"] == "incomplete"]
                        continue
                    print("P2 dispatch paused; matched native progress saved.", flush=True)
                    return 1
    return int(any(row["state"] != "paired_native"
                   and (phase == "all" or row["stage"] in limits.get(phase, ())) for row in rows))


def dual_headroom():
    gib = 2**30
    sample = resources()
    available_cpus = non_fullwave_affinity()
    return (not (ROOT / "external_worker.local").exists() and sample["available_bytes"] >= 3*gib and sample["commit_available_bytes"] >= 4*gib
            and sample["cpu_percent"] < 65 and len(available_cpus) >= 4
            and (not sample["fullwave_processes"] or len(available_cpus) <= 16))


def stats():
    from collections import Counter
    with (ROOT / "p2_queue.csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    print(dict(Counter((row["stage"], row["state"]) for row in rows)))
    print("baseline missing", [row["angle_deg"] for row in rows
                              if row["stage"] == "baseline" and row["state"] != "paired_native"])


if __name__ == "__main__":
    stats()
