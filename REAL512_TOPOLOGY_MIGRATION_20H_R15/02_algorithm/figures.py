"""Scientific plots from the frozen inputs and audited exported geometry."""
from __future__ import annotations

from collections import defaultdict
from itertools import groupby
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np

from common import *
from four_side_1024.fsd25d import path3d

FIG = ROOT / "06_figures"
COLORS = matplotlib.colormaps["turbo"](np.linspace(.03, .96, 20))
Z_COLORS = {round(HEIGHT[pid], 9): COLORS[i] for i, pid in enumerate(MODEL["plane_ids"])}
Z_IDS = {round(z, 9): pid for pid, z in HEIGHT.items()}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False})


def save(fig, filename):
    path = FIG / filename
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def xy_style(ax, title=None):
    ax.set(xlim=(0, 150), ylim=(0, 150), xlabel="X (mm)", ylabel="Y (mm)", aspect="equal")
    if title:
        ax.set_title(title)
    ax.grid(alpha=.14)


def port_and_topology():
    _, ports, _ = frozen()
    raw = read_csv(TOPOLOGY / "permutations.csv")
    ranks = {z: [r for r in raw if r["interface"] == z] for z in ("Z1", "Z2")}
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), layout="constrained")
    for layer, (ax, mapping) in enumerate(zip(axes[:, 0], ranks.values()), 1):
        groups = {side: sorted((p for p in ports.values() if p["side"] == side and p["row"] == layer),
                               key=lambda p: p["routing_xy"][1]) for side in ("W", "E")}
        for side, bank in groups.items():
            xy = np.array([p["routing_xy"] for p in bank])
            ax.scatter(xy[:, 0], xy[:, 1], s=3, label=side, clip_on=False)
        segments = [[groups["W"][int(r["west_rank"])-1]["routing_xy"],
                     groups["E"][int(r["east_rank"])-1]["routing_xy"]] for r in mapping]
        ax.add_collection(LineCollection(segments, colors="#36727b", alpha=.15, linewidths=.4))
        xy_style(ax, f"Z{layer} mapped topology and MPO ports")
    for z, ax in zip(ranks, axes[:, 1]):
        ax.scatter([int(r["west_rank"]) for r in ranks[z]], [int(r["east_rank"]) for r in ranks[z]],
                   marker="s", s=5, c="#246e89")
        ax.set(xlim=(0, 257), ylim=(0, 257), aspect="equal", xlabel="W port rank",
               ylabel="E port rank", title=f"{z} connection matrix")
    save(fig, "mapped_ports_topology_and_connection_matrix.png")

    edges = read_csv(TOPOLOGY / "chord_conflict_edges.csv")
    matrix = np.zeros((512, 512), dtype=np.uint8)
    sort_ids = [int(r["route_id"]) for z in ranks
                for r in sorted(ranks[z], key=lambda r: int(r["west_rank"]))]
    idx = {rid: i for i, rid in enumerate(sort_ids)}
    for row in edges:
        i, j = idx[int(row["route_a"])], idx[int(row["route_b"])]
        matrix[i, j] = matrix[j, i] = 1
    fig, ax = plt.subplots(figsize=(7.5, 6.3), layout="constrained")
    ax.imshow(matrix, cmap="Blues", interpolation="nearest")
    ax.axvline(255.5, color="#c45c39", lw=.8)
    ax.axhline(255.5, color="#c45c39", lw=.8)
    ax.set(xlabel="Routes ordered by interface and W rank", ylabel="Routes",
           title=f"Full endpoint-chord conflict graph · {len(edges):,} edges")
    save(fig, "global_chord_conflict_graph.png")

    curve = read_csv(TOPOLOGY / "partition_curve.csv")
    fig, ax = plt.subplots(figsize=(8, 4.5), layout="constrained")
    for label, color in (("all", "#263551"), ("Z1", "#027b76"), ("Z2", "#bd694a")):
        rows = [r for r in curve if r["scope"] == label]
        k = [int(r["heights"]) for r in rows]
        v = [int(r["attainable_upper_bound"]) for r in rows]
        lo = [int(r["clique_lower_bound"]) for r in rows]
        ax.plot(k, v, "o-", color=color, label=f"{label}: found upper bound")
        ax.plot(k, lo, ":", color=color, label=f"{label}: clique lower bound")
    ax.set(xlabel="Number of planes in the abstract partition", ylabel="Intraplane chord edges",
           title="Graph partition bounds · distinct from 3D routing")
    ax.legend(ncols=2, fontsize=8)
    save(fig, "chord_partition_bounds.png")


def e0_figures():
    fig, axes = plt.subplots(1, 2, figsize=(10, 8), layout="constrained")
    raw = read_json(IMPORT / "real_512_original_geometry.json")["routes"]
    for i, ax in enumerate(axes, 1):
        paths = [path3d.path_polyline(r["primitives"], step=.7)
                 for r in raw if r["source_layer"] == i]
        ax.add_collection(LineCollection(paths, colors=["#137a88"], linewidths=.35, alpha=.35))
        ax.add_patch(plt.Rectangle((0, 0), 120, 362, fill=False, color="#332d2b", lw=1.1))
        ax.set(xlim=(-54, 174), ylim=(0, 362), aspect="equal", xlabel="CAD X (mm)",
               ylabel="CAD Y (mm)", title=f"Source drawing {i} · physical Z unknown")
    fig.suptitle("E0  Original CAD. Board 120 × 362 mm including external leads")
    save(fig, "E0/original_cad.png")


def tracks(routes):
    flat = defaultdict(list)
    xy, xyz, colors, vertical = [], [], [], []
    radii, angles = [], []
    for route in routes:
        for part in route["parts"]:
            if part["kind"] == "transition":
                pts = np.asarray(path3d.transition_samples(part, step=.35))
                xy.append(pts[:, :2])
                vertical.append(pts)
                radii.extend([part["radius_mm"]] * 2)
                angles.extend([math.degrees(part["theta_rad"])] * 2)
                continue
            z = round(part["z_mm"], 9)
            pts = np.asarray(path3d.path_polyline(part["primitives"], step=1.05))
            xy.append(pts)
            xyz.append(np.column_stack((pts, np.full(len(pts), z))))
            colors.append(Z_COLORS[z])
            flat[z].append(pts)
            for primitive in part["primitives"]:
                if primitive["kind"] == "arc":
                    radii.append(primitive["radius"])
                    angles.append(abs(math.degrees(primitive["sweep"])))
    return flat, xy, xyz, colors, vertical, radii, angles


def stage_figures(key):
    output = stage(key)
    d = read_json(output / "validation.json")["summary"]
    routes = read_json(output / "routes_l3d.json")["routes"]
    per = read_csv(output / "per_route_metrics.csv")
    by_layer = read_csv(output / "per_layer_metrics.csv")
    events = read_csv(output / "crossing_events.csv")
    flat, xy, xyz, colors, vertical, radii, angles = tracks(routes)
    fig = plt.figure(figsize=(13, 6), layout="constrained")
    a = fig.add_subplot(1, 2, 1)
    a.add_collection(LineCollection(xy, colors="#194d60", linewidths=.29, alpha=.3))
    a.scatter([float(e["x"]) for e in events], [float(e["y"]) for e in events],
              s=3, c="#d8472b", alpha=.22, linewidths=0)
    xy_style(a, "XY projection · red dots mark validated same-height events")
    b = fig.add_subplot(1, 2, 2, projection="3d")
    b.add_collection3d(Line3DCollection(xyz, colors=colors, linewidths=.31, alpha=.48), autolim=False)
    b.add_collection3d(Line3DCollection(vertical, colors="#313d47", linewidths=.25, alpha=.25), autolim=False)
    b.set(xlim=(0, 150), ylim=(0, 150), zlim=(-.35, .65), xlabel="X (mm)", ylabel="Y (mm)", zlabel="Z (mm)",
          title="Full 3D geometry (Z exaggerated)")
    b.view_init(22, -68)
    b.set_box_aspect((1, 1, .48))
    fig.suptitle(f"{key} · {d['routed']}/512 routes · 150 × 150 mm", fontweight="bold")
    save(fig, f"{key}/projection_and_3d.png")

    fig, axes = plt.subplots(4, 5, figsize=(15, 12), layout="constrained")
    z_to_events = defaultdict(list)
    for ev in events:
        z_to_events[round(float(ev["z_mm"]),9)].append((float(ev["x"]), float(ev["y"])))
    for i, (z, ax) in enumerate(zip(Z_COLORS, axes.flat)):
        ax.add_collection(LineCollection(flat[z], colors=[Z_COLORS[z]], linewidths=.48, alpha=.63))
        hits = z_to_events[z]
        if hits:
            xs, ys = zip(*hits)
            ax.scatter(xs, ys, c="#d83721", alpha=.58, s=4, linewidths=0)
        ax.set(xlim=(0, 150), ylim=(0, 150), xticks=[0, 75, 150], yticks=[0, 75, 150],
               aspect="equal", title=f"Plane {Z_IDS[z]} · {z:+.3f} mm | {len(hits)} events")
        ax.grid(alpha=.14)
    fig.suptitle(f"{key} · physical-height route map", fontweight="bold")
    save(fig, f"{key}/per_height_routes.png")

    fig, axes = plt.subplots(2, 4, figsize=(15, 7), layout="constrained")
    levels = np.arange(len(by_layer))
    labels = [f"{float(r['z_mm']):+.3f}" for r in by_layer]
    for ax, field, title in zip(axes[0, :2], ("crossings", "routes"), ("Events by height", "Route occupancy by height")):
        ax.bar(levels, [int(r[field]) for r in by_layer], color=COLORS)
        ax.set_xticks(levels, labels, rotation=65, fontsize=6)
        ax.set_title(title)
    histograms = [
        ([int(r["crossings"]) for r in per], "Crossings per route", "Events", 22),
        ([float(e["angle_deg"]) for e in events], "Crossing angle", "Degrees", np.arange(0, 95, 5)),
        ([float(r["length_mm"]) for r in per], "Route arc length", "Length (mm)", 23),
        (angles, "Absolute arc sweep", "Degrees", 22),
        (radii, "Arc radius, including transitions", "Radius (mm)", 22),
    ]
    for ax, (data, name, label, bins) in zip(list(axes[0, 2:]) + list(axes[1, :3]), histograms):
        ax.hist(data, bins=bins, color="#276f8a")
        ax.set(title=name, xlabel=label, ylabel="Count")
    ax = axes[1, 3]
    ax.hist([[int(r["up"]) for r in per], [int(r["down"]) for r in per]],
            bins=np.arange(-.5, max(int(r["up"]) for r in per) + 1.6, 1),
            color=["#248987", "#c5654b"], label=["Rise", "Fall"])
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set(title="Vertical transitions per route", xlabel="Count", ylabel="Routes")
    ax.legend()
    save(fig, f"{key}/engineering_distributions.png")


def coldstart_search_figures():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    e1 = read_json(stage("E1") / "runtime.json")
    epochs = defaultdict(int)
    for item in e1.get("polish_epochs", []):
        epochs[item["epoch"]] += item["routed"]
    labels = ["Initial legal subset"] + [f"Repair {i}" for i in sorted(epochs)]
    counts = [sum(256 - len(read_json(
        stage("E1") / "search" / str(r["interface"]) / str(r["seed"]) /
        "routes_l3d.json")["failed"]) for r in e1["selected"])] + [epochs[i] for i in sorted(epochs)]
    axes[0].plot(labels, counts, "o-", color="#248977", linewidth=2)
    axes[0].bar_label(axes[0].bar(labels, counts, color="none"), fmt="%.0f", padding=4)
    axes[0].axhline(512, color="#999999", ls=":")
    axes[0].set(ylim=(min(counts)-7, 520), ylabel="Routed channels", title="E1 fixed two-layer coverage")

    e2_seeds = read_csv(stage("E2") / "seed_comparison.csv")
    y = [int(r["flat_events"]) for r in e2_seeds]
    labels = [r["seed"] for r in e2_seeds]
    colors = ["#276f8a" if row["all_world_violations"] == "0" else "#c98268" for row in e2_seeds]
    bars = axes[1].bar(labels, y, color=colors)
    axes[1].bar_label(bars, padding=4)
    axes[1].set(ylim=(0, 1200), xlabel="Assignment seed", ylabel="Same-height events",
                title="E2 geometry-aware assignment")
    axes[1].legend(handles=[plt.Rectangle((0,0),1,1,color="#276f8a", label="3D world passed"),
                            plt.Rectangle((0,0),1,1,color="#c98268", label="3D conflict")],
                   fontsize=8)
    save(fig, "E1_E2_search_coverage_and_seeds.png")


def comparisons():
    summaries = [read_json(stage(k) / "validation.json")["summary"] for k in STAGES]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    comp = summaries[1:]
    partial = not comp[0]["complete"]
    for ax, label, field in zip(axes, ("Same-height crossing events", "Total length (m)"), ("events", "length_mm")):
        values = [r[field] / (1000 if field == "length_mm" else 1) for r in comp]
        bars = ax.bar(["E1*" if partial else "E1", "E2", "E3", "E4"], values,
                      color=["#989da3", "#3c8394", "#248977", "#355c7c"])
        if partial:
            bars[0].set_hatch("//")
        ax.bar_label(bars, fmt="%.1f" if field == "length_mm" else "%.0f", padding=4)
        ax.set_title(label)
        ax.set_ylim(0, max(values)*1.17)
        if field == "events":
            ax.set_yscale("log")
            ax.set_ylim(100, 68000)
    if partial:
        fig.suptitle(f"* E1 partial coverage ({comp[0]['routed']}/512). E2–E4 cover all 512 routes")
    else:
        fig.suptitle("Matched 512-channel experiment · 150 × 150 mm, R15")
    save(fig, "E1_E4_crossings_and_length.png")

    e3 = read_csv(stage("E3") / "optimization_history.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), layout="constrained")
    axes[0].plot([0] + list(range(1, len(e3)+1)), [summaries[2]["events"]] +
                 [int(r["crossings"]) for r in e3], color="#1d817e")
    axes[0].set(xlabel="Accepted changes", ylabel="Same-height events", title="E3 local 3D search")
    arm_stats = []
    for name, color in (("E4-A", "#bd6346"), ("E4-B", "#2d708e")):
        folder = stage("E4") / name
        log = read_csv(folder / "optimization_history.csv")
        arm_start = summaries[3]["events"]
        axes[1].step([0] + [int(r["evaluation"]) for r in log],
                     [arm_start] + [int(r["best_crossings"]) for r in log], where="post",
                     label=name, color=color)
        arm_stats.append((name, read_json(folder / "validation.json")["summary"],
                          read_json(folder / "runtime.json")))
    axes[1].set(xlabel="Geometry evaluations", ylabel="Best same-height events", title="Paired E4 search")
    axes[1].legend()
    save(fig, "E3_E4_convergence.png")
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.7), layout="constrained")
    for ax, name, getter in (
        (axes[0], "Same-height events", lambda a, r: a["events"]),
        (axes[1], "Total length (m)", lambda a, r: a["length_mm"]/1000),
        (axes[2], "Actual geometry evaluations", lambda a, r: r["actual_evaluations"]),
    ):
        values = [getter(a,r) for _,a,r in arm_stats]
        bars = ax.bar([x[0] for x in arm_stats], values, color=["#bd6346", "#2d708e"])
        ax.bar_label(bars, fmt="%.3f" if "length" in name else "%.0f", padding=4)
        ax.set(title=name, ylim=(0, max(values)*1.2))
    save(fig, "E4_single_arc_vs_combination.png")

    before = {r["route_id"]:r for r in read_json(stage("E2") / "routes_l3d.json")["routes"]}
    after = {r["route_id"]:r for r in read_json(stage("E3") / "routes_l3d.json")["routes"]}
    moves = [r for r in e3 if r["removed"] and r["removed"] != "[]"
             and after[int(r["route_id"])].get("excursions")]
    selected = max(moves, key=lambda r: int(r["removed_events"]) - int(r["added_events"]))
    rid = int(selected["route_id"])
    deleted = json.loads(selected["removed"])
    _, _, _, cx, cy = deleted[0]
    fig = plt.figure(figsize=(12, 5), layout="constrained")
    z_values = []
    for layout in (before, after):
        for other in {rid, *(k for x in deleted for k in x[:2])}:
            for part in layout[other]["parts"]:
                if part["kind"] == "transition":
                    pts = np.asarray(path3d.transition_samples(part, step=.18))
                else:
                    xy = np.asarray(path3d.path_polyline(part["primitives"], step=.35))
                    pts = np.column_stack((xy, np.full(len(xy), part["z_mm"])))
                in_window = (abs(pts[:, 0]-cx) <= 12) & (abs(pts[:, 1]-cy) <= 12)
                z_values.extend(pts[in_window, 2])
    zlim = (min(z_values)-.007, max(z_values)+.007)
    for index, (label, layout) in enumerate((("E2", before), ("E3", after)), 1):
        ax = fig.add_subplot(1, 2, index, projection="3d")
        for other in {rid, *(k for x in deleted for k in x[:2])}:
            for part in layout[other]["parts"]:
                if part["kind"] == "transition":
                    pts = np.asarray(path3d.transition_samples(part, step=.18))
                else:
                    path = np.asarray(path3d.path_polyline(part["primitives"], step=.35))
                    pts = np.column_stack((path, np.full(len(path), part["z_mm"])))
                dx, dy = pts[:, 0]-cx, pts[:, 1]-cy
                pts[(abs(dx)>12) | (abs(dy)>12)] = np.nan
                ax.plot(*pts.T, c="#b74d2a" if other == rid else "#356f84",
                        lw=2.2 if other == rid else .9, alpha=.89)
        ax.set(xlim=(cx-12,cx+12), ylim=(cy-12,cy+12), xlabel="X (mm)", ylabel="Y (mm)",
               zlim=zlim, title=f"{label} · route {rid} in orange | Z (mm)")
        ax.view_init(25, -62)
        ax.set_box_aspect((1, 1, .6))
    save(fig, "example_local_3d_before_after.png")


if __name__ == "__main__":
    port_and_topology()
    e0_figures()
    for stage_name in ("E1", "E2", "E3", "E4"):
        stage_figures(stage_name)
    coldstart_search_figures()
    comparisons()
