"""Shared typography, annotations and exports for 150 mm thesis figures."""
import os
from pathlib import Path
import re
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
import numpy as np
from common.data_loader import ROOT

BLUE = "#22496b"
BLUE2 = "#52768d"
ORANGE = "#b86c35"
WARM = "#dc9a4a"
RED = "#963c42"
GRAY = "#666e77"
PALE = "#b8c1ca"
GLASS = "#deedf5"
INK = "#20262c"
WHITE = "#ffffff"
WIDTH = 150 / 25.4


def set_fonts():
    candidates = (("Times New Roman", "THESIS_TIMES_FONT"),
                  ("SimSun", "THESIS_SONG_FONT"))
    found = []
    for family, key in candidates:
        path = os.environ.get(key)
        try:
            if path:
                font_manager.fontManager.addfont(path)
                prop = font_manager.FontProperties(fname=path)
                if prop.get_name() != family:
                    raise ValueError(f"expected {family}, found {prop.get_name()}")
            else:
                path = font_manager.findfont(family, fallback_to_default=False)
            found.append((family, Path(path).name))
        except (OSError, ValueError) as error:
            raise RuntimeError(f"安装 {family} 或设置 {key} 指向字体文件。") from error
    matplotlib.rcParams.update({
        "font.family": [x[0] for x in found], "font.size": 8.0, "text.color": INK,
        "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman",
        "mathtext.it": "Times New Roman:italic", "mathtext.bf": "Times New Roman:bold",
        "mathtext.sf": "Times New Roman", "mathtext.fallback": "stix",
        "axes.unicode_minus": True, "axes.edgecolor": GRAY, "axes.labelcolor": INK,
        "figure.facecolor": WHITE, "savefig.facecolor": WHITE, "pdf.fonttype": 42,
        "svg.fonttype": "path", "svg.hashsalt": "thesis-chapter-2",
        "path.simplify": False, "lines.solid_capstyle": "round",
    })
    return dict(found)


def canvas(height, nrows=1, ncols=1, **subplots):
    fig, axs = plt.subplots(nrows, ncols, figsize=(WIDTH, height), squeeze=False, **subplots)
    return fig, axs


def limits(ax, x, y, equal=True):
    ax.set(xlim=x, ylim=y, aspect="equal" if equal else "auto", anchor="C")
    ax.axis("off")


def mixed_text(owner, xy, s, transform, size, color, ha, va):
    """Lay out each math run next to ordinary text so SimSun handles CJK."""
    runs = [part for part in re.split(r"(\$[^\$]*\$)", s) if part]
    children = [TextArea(part, textprops=dict(fontsize=size, color=color)) for part in runs]
    content = HPacker(children=children, mode="fixed", align="baseline", pad=0, sep=0)
    box = AnnotationBbox(content, xy, xycoords=transform, frameon=False, pad=0,
                         annotation_clip=False, box_alignment=(
                             {"left":0,"center":.5,"right":1}[ha],
                             {"bottom":0,"center":.5,"top":1}[va]))
    box.set_clip_on(False)
    box.set_zorder(10)
    owner.add_artist(box)
    return box


def label(ax, xy, s, *, size=8, color=INK, ha="center", va="center", **kw):
    if "$" in s and any(ord(c)>0x2e80 for c in s):
        return mixed_text(ax, xy, s, kw.get("transform", ax.transData), size, color, ha, va)
    return ax.text(*xy, s, fontsize=size, color=color, ha=ha, va=va, **kw)


def panel(ax, letter, name="", y=1.01, x=0.0, ha="left"):
    return label(ax, (x, y), f"({letter})  {name}".rstrip(), size=8.5, ha=ha,
                 transform=ax.transAxes, clip_on=False)


def note(fig, message, y=0.038):
    if "$" in message and any(ord(c)>0x2e80 for c in message):
        mixed_text(fig, (.5,y), message, fig.transFigure, 7.4, GRAY, "center", "center")
    else:
        fig.text(.5,y,message,ha="center",va="center",color=GRAY,fontsize=7.4)


def draw(ax, points, color=BLUE, lw=1.7, **kw):
    return ax.plot(*np.asarray(points).T, color=color, lw=lw, **kw)[0]


def path(ax, chain, color=BLUE, lw=2.05):
    for segment in chain:
        draw(ax, segment.points(), color, lw)


def guide(ax, a, b, color=PALE, ls=(0, (2.4, 2.2)), lw=.65, **kw):
    return draw(ax, (a, b), color, lw, ls=ls, **kw)


def point(ax, xy, s="", offset=(4, 5), color=BLUE, open=False, size=3.4):
    ax.plot(*xy, "o", ms=size, mfc=WHITE if open else color, mec=color, mew=.8, zorder=9)
    if s:
        ax.annotate(s, xy, xytext=offset, textcoords="offset points",
                    ha="left" if offset[0] >= 0 else "right",
                    va="bottom" if offset[1] >= 0 else "top", fontsize=8, color=INK,
                    zorder=10, annotation_clip=False)


def arrow(ax, a, b, color=BLUE, lw=1.0, style="-|>", scale=8, **kw):
    return ax.annotate("", xy=b, xytext=a, annotation_clip=False,
                       arrowprops=dict(arrowstyle=style, color=color, lw=lw, mutation_scale=scale,
                                       shrinkA=0, shrinkB=0, **kw), zorder=8)


def direction(ax, seg, at=.56, color=BLUE, span=.16):
    arrow(ax, seg.points(at-span), seg.points(at), color, lw=1.08)


def tangent(ax, xy, angle, length, s=None, off=(0, .25), color=BLUE):
    from common.geometry import unit
    end = np.asarray(xy) + length * unit(angle)
    arrow(ax, xy, end, color)
    if s:
        label(ax, end + off, s, color=color)


def dim(ax, a, b, s, off=(0, 0), *, color=GRAY, size=8, outside=False, **kw):
    a, b = np.asarray(a), np.asarray(b)
    if outside:
        span = .45 * (b - a)
        arrow(ax, a-span, a, color, lw=.67, scale=6.5)
        arrow(ax, b+span, b, color, lw=.67, scale=6.5)
    else:
        arrow(ax, a, b, color, lw=.68, style="<->", scale=7)
    label(ax, (a+b)/2 + off, s, color=color, size=size, **kw)


def hdim(ax, a, b, y, s, offset=.24, **kw):
    guide(ax, a, (a[0], y)); guide(ax, b, (b[0], y))
    dim(ax, (a[0], y), (b[0], y), s, (0, offset), **kw)


def vdim(ax, a, b, x, s, offset=.21, dy=0, **kw):
    guide(ax, a, (x, a[1])); guide(ax, b, (x, b[1]))
    dim(ax, (x, a[1]), (x, b[1]), s, (offset, dy), ha="left", **kw)


def polygon(ax, points, face=GLASS, alpha=1, edge=PALE, lw=.65, zorder=0):
    ax.add_patch(Polygon(points, closed=True, facecolor=face, edgecolor=edge,
                         linewidth=lw, alpha=alpha, zorder=zorder))


def export(fig, name, output=ROOT / "figures"):
    for kind in ("svg", "pdf", "png"):
        dest = output / kind
        dest.mkdir(parents=True, exist_ok=True)
        metadata = ({"Date": None} if kind == "svg" else
                    {"CreationDate": None, "ModDate": None} if kind == "pdf" else None)
        file = dest / f"{name}.{kind}"
        fig.savefig(file, dpi=600, metadata=metadata)
        if kind == "svg":
            # Matplotlib leaves spaces at vector path line breaks.
            lines = file.read_text(encoding="utf-8").splitlines()
            file.write_bytes(("\n".join(line.rstrip() for line in lines) + "\n").encode("utf-8"))
    plt.close(fig)


def standalone(name, build):
    set_fonts()
    fig, evidence = build()
    export(fig, name)
    print(name, evidence)
