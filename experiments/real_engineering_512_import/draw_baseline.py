"""Recreate original contours and paths and draw the measured endpoints."""
import os

import ezdxf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle

from experiment_io import ROOT, read_csv, read_json
from router_adapter import load_geometry
from four_side_1024.geometry import sample

COLORS = {1: "#18639a", 2: "#b44a24"}
PLOTS = ROOT / "plots"


def redraw_dxf(files, routes):
    for file in files:
        layer = file["source_layer"]
        doc = ezdxf.new("R2018", units=4)
        doc.layers.new("CAD_BOARD_OUTLINE")
        for route in (r for r in routes if r["source_layer"] == layer):
            cad_layer = route["cad_layer"]
            if cad_layer not in doc.layers:
                doc.layers.new(cad_layer)
            doc.modelspace().add_lwpolyline(route["vertices_xyseb"], format="xyseb",
                dxfattribs={"layer": cad_layer, "elevation": route["cad_z_mm"]})
        doc.modelspace().add_lwpolyline(file["board_cad_vertices_xyseb"], format="xyseb",
                                       close=True, dxfattribs={"layer": "CAD_BOARD_OUTLINE"})
        path = PLOTS / f"redrawn_layer{layer}_cad.dxf"
        with path.open("w", encoding=doc.output_encoding, newline="\r\n") as file:
            doc.write(file)


def axis_setup(ax, layer, frames, name):
    x0, y0, x1, y1 = frames[layer]
    ax.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fill=False,
                           edgecolor="#20262e", linewidth=1.1, linestyle="--", zorder=5))
    ax.set(xlim=(x0-63, x1+63), ylim=(y0-12, y1+12), aspect="equal",
           xlabel="Engineering x (mm)", ylabel="Engineering y (mm)", title=name)
    ax.spines[["top", "right"]].set_visible(False)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(PLOTS / f"{name}.png", dpi=220, facecolor="white")
    plt.close(fig)


def main():
    PLOTS.mkdir(exist_ok=True)
    # ezdxf uses this variable to make timestamps and GUIDs reproducible.
    ezdxf.options.write_fixed_meta_data_for_testing = True
    os.environ["SOURCE_DATE_EPOCH"] = "0"
    files = read_json(ROOT / "extraction_evidence.json")["files"]
    routes = read_json(ROOT / "real_512_original_geometry.json")["routes"]
    frames = {r["source_layer"]: r["board_engineering_bounds_mm"] for r in files}
    active = load_geometry()
    plan = {layer: [r for r in routes if r["source_layer"] == layer] for layer in frames}

    def render_paths(ax, layers, title):
        for layer in layers:
            segments = [sample([p.raw for p in active[r["route_id"]].prims], sagitta=.003)
                        for r in plan[layer]]
            paths = LineCollection(segments, linewidths=.4, colors=COLORS[layer],
                                   alpha=.48 if len(layers) == 1 else .34, label=f"Layer {layer}")
            ax.add_collection(paths)
        axis_setup(ax, layers[0], frames, title)
        ax.legend(loc="upper left", frameon=False)

    for layer in frames:
        fig, ax = plt.subplots(figsize=(6.25, 8.4))
        render_paths(ax, [layer], f"Original layer {layer} | {len(plan[layer])} centerlines")
        save(fig, f"original_layer{layer}")
    fig, ax = plt.subplots(figsize=(6.25, 8.4))
    render_paths(ax, list(frames), "Original layers | board-aligned XY projection")
    save(fig, "layers_overlay_xy")

    ports = read_csv(ROOT / "real_512_ports.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 7.7), sharey=True)
    for layer, ax in zip(frames, axes):
        for side, marker in [("W", "o"), ("E", "^")]:
            dots = [(float(r["x_mm"]), float(r["y_mm"])) for r in ports
                    if int(r["source_layer"]) == layer and r["side"] == side]
            ax.scatter(*zip(*dots), s=4, c=COLORS[layer], marker=marker, label=f"{side} ({len(dots)})")
        axis_setup(ax, layer, frames, f"Layer {layer} | original CAD endpoints")
        ax.legend(loc="upper center", bbox_to_anchor=(.5, .94), ncol=2, frameon=False)
    save(fig, "port_distribution")

    fig, axes = plt.subplots(1, 2, figsize=(10.6, 7.7), sharey=True)
    for layer, ax in zip(frames, axes):
        graph = [[route["start_xy"], route["end_xy"]] for route in plan[layer]]
        ax.add_collection(LineCollection(graph, colors=COLORS[layer], linewidths=.4, alpha=.42))
        axis_setup(ax, layer, frames, f"Layer {layer} | connection edges")
    fig.suptitle("CAD endpoint pairing shown as straight graph edges", fontsize=12)
    save(fig, "connection_graph")
    redraw_dxf(files, routes)


if __name__ == "__main__":
    main()
