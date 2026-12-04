"""Render the five independent, uniformly spaced P1 neighborhood nodes for one grid."""
import argparse
import csv
from decimal import Decimal
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

HERE = Path(__file__).resolve().parent
ANGLES = (55, 57.5, 60, 62.5, 65)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=Decimal, required=True)
    grid = parser.parse_args().grid
    with (HERE / "p1_same_grid_center_observables.csv").open(encoding="utf-8", newline="") as stream:
        rows = [r for r in csv.DictReader(stream)
                if Decimal(r["grid_um"]) == grid and r["port"] == "P2"
                and float(r["angle_deg"]) in ANGLES and r["status"] == "relative_candidate"]
    if len(rows) != 10 or len({r["series"] for r in rows}) != 1:
        raise ValueError("Plot requires all five measured nodes in one configuration and grid")
    fig, axes = plt.subplots(ncols=2, figsize=(8.3, 3.55), sharex=True, layout="constrained")
    styles = {"P1_native": ("o", "#047B87", "New P1 native pair"),
              "P0_reuse": ("D", "#9A4E13", "Verified P0 pair")}
    for axis, scope, title in zip(axes, ("fund", "guided_relative_only"),
                                  ("Fundamental mode", "Six-mode relative result")):
        series = sorted((r for r in rows if r["scope"] == scope), key=lambda r: Decimal(r["angle_deg"]))
        if tuple(float(r["angle_deg"]) for r in series) != ANGLES:
            raise ValueError(f"Incomplete {scope} curve")
        axis.plot(ANGLES, [float(r["excess_il_db"]) for r in series], color="#56747D", lw=1.2)
        for source, (marker, color, label) in styles.items():
            points = [r for r in series if r["source"] == source]
            axis.scatter([float(r["angle_deg"]) for r in points],
                         [float(r["excess_il_db"]) for r in points],
                         marker=marker, s=36, color=color, label=label, zorder=3)
        axis.set(title=title, xlabel="Crossing angle (°)", ylabel="Excess insertion loss (dB)",
                 xticks=ANGLES)
        axis.grid(axis="y", alpha=.25)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=2, frameon=False)
    fig.suptitle(f"FullWAVE matched 10 μm through plane, grid {grid:.2f} μm", fontsize=12)
    for ext in ("pdf", "svg", "png"):
        output = HERE / f"p1_neighborhood_g{grid:.2f}.{ext}"
        fig.savefig(output, dpi=220)
        if ext == "svg":
            lines = output.read_text(encoding="utf-8").splitlines()
            output.write_text("".join(line.rstrip() + "\n" for line in lines), encoding="utf-8")
    plt.close(fig)


if __name__ == "__main__":
    main()
