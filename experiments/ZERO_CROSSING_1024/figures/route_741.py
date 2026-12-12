"""Reproduce route_741.png from the two published centerline geometries.

Run python route_741.py with Python 3.10+, numpy, matplotlib and a CJK font.
All positions are in mm in the JSON. Height labels are in micrometres.
"""
from pathlib import Path
import argparse
import json
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, lines
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TEAL, AMBER, GREY = "#006C69", "#D54A09", "#687996"
INK, MUTED, GRID = "#122E40", "#405B6B", "#DCE5EA"


def load(path):
    items = json.loads(path.read_text(encoding="utf-8-sig"))["routes"]
    route, = [r for r in items if r["route_id"] == 741]
    return route


def sample(route):
    """Each block carries an analytic 3D length and a constant-speed parametrization."""
    blocks = []
    u = np.linspace(0, 1, 301)
    lifts = 0
    heights = [route["start_z_mm"]]

    def add(kind, xyz, length, radius=None):
        s = blocks[-1]["s"][-1] if blocks else 0.
        if blocks:
            np.testing.assert_allclose(blocks[-1]["p"][-1], xyz[0], atol=1e-7, rtol=0)
        blocks.append(dict(kind=kind, p=xyz, s=s+length*u, radius=radius))

    def segment(p, q):
        add("line", np.asarray(p) + u[:, None]*(np.asarray(q)-p), math.dist(p, q))

    for part in route["parts"]:
        if part["kind"] == "flat":
            z = part["z_mm"]
            for item in part["primitives"]:
                if item["kind"] == "line":
                    segment([*item["p0"], z], [*item["p1"], z])
                elif item["kind"] == "arc":
                    a = item["start_angle"] + u*item["sweep"]
                    r = item["radius"]
                    xy = item["center"] + r*np.stack((np.cos(a), np.sin(a)), axis=1)
                    add("flat_arc", np.c_[xy, np.full(len(u), z)], r*abs(item["sweep"]), r)
                else:
                    raise ValueError(item["kind"])
            continue
        if part["kind"] == "transition":
            h = part["z1"] - part["z0"]
            r = part["radius_mm"]
            theta = math.acos(1-abs(h)/(2*r))
            # Two opposing R15 vertical arcs, traversed at constant speed.
            a = 2*u*theta
            t = np.minimum(a, 2*theta-a)
            x = r*np.sin(t)
            z = math.copysign(r, h)*(1-np.cos(t))
            late = u > .5
            x[late] = 2*r*math.sin(theta)-x[late]
            z[late] = h-z[late]
            xy = part["start"] + x[:, None]*part["direction"]
            add("transition", np.c_[xy, z+part["z0"]], 2*r*theta, r)
        elif part["kind"] == "through_ramp":
            for piece in part["pieces"]:
                if piece["kind"] == "line3":
                    segment(piece["start"], piece["end"])
                    continue
                c = np.asarray(piece["center"])
                p, q = piece["start"]-c, piece["end"]-c
                n = np.cross(p, q)
                n = n/np.linalg.norm(n)
                a = u[:, None]*piece["sweep_rad"]
                xyz = c + np.cos(a)*p + np.sin(a)*np.cross(n, p)
                r = piece["radius_mm"]
                np.testing.assert_allclose(xyz[-1], piece["end"], atol=1e-7, rtol=0)
                np.testing.assert_allclose(np.linalg.norm(xyz-c, axis=1), r, atol=1e-7, rtol=0)
                add(piece["kind"], xyz, r*piece["sweep_rad"], r)
        else:
            raise ValueError(part["kind"])
        lifts += 1
        heights.append(blocks[-1]["p"][-1, 2])
    s = np.concatenate([b["s"] for b in blocks])
    p = np.concatenate([b["p"] for b in blocks])
    dz = abs(np.diff(p[:, 2])).sum()*1000
    np.testing.assert_allclose(dz, abs(np.diff(heights)).sum()*1000, atol=1e-6)
    return dict(blocks=blocks, p=p, s=s, lifts=lifts, dz=dz, heights=np.array(heights)*1000)


def render(old, new, output):
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    choices = ["Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "PingFang SC",
               "Noto Sans SC", "SimHei", "WenQuanYi Zen Hei"]
    font = next((name for name in choices if name in fonts), None)
    if not font:
        raise RuntimeError("Install Noto Sans CJK SC or Microsoft YaHei to render the Chinese labels.")
    plt.rcParams.update({"font.family": ["DejaVu Sans", font], "font.size": 12, "axes.unicode_minus": False,
                         "axes.labelcolor": MUTED, "text.color": INK, "axes.labelsize": 12,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.axisbelow": True})
    arc, = [b for b in new["blocks"] if b["kind"] == "tilted_arc"]
    p = arc["p"]
    z = p[:, 2]*1000
    s = arc["s"]
    angle = math.degrees((s[-1]-s[0])/arc["radius"])
    assert np.all(np.diff(z) < 0) and (old["lifts"], new["lifts"]) == (3, 2)
    np.testing.assert_allclose(old["p"][[0,-1]], new["p"][[0,-1]], atol=1e-7)
    fig = plt.figure(figsize=(14.4, 8.8), facecolor="white")
    def text(x, y, label, size=13, color=INK, bold=False, ha="left"):
        fig.text(x, y, label, fontsize=size, color=color, fontweight="bold" if bold else "normal",
                 ha=ha, va="center")

    def rule(x1, y1, x2, y2, color=GRID, width=1):
        fig.add_artist(lines.Line2D([x1, x2], [y1, y2], transform=fig.transFigure, color=color, lw=width))

    def axes(rect):
        ax = fig.add_axes(rect)
        ax.set_facecolor("#FAFCFD")
        ax.grid(color=GRID, lw=.8)
        for side in ax.spines.values():
            side.set_visible(False)
        ax.tick_params(length=0, pad=7, labelsize=11)
        return ax

    def section(x, y, letter, label):
        text(x, y, letter, 15, TEAL, True)
        text(x+.027, y, label, 15, INK, True)

    def draw(ax, x, y, color, width=3):
        ax.plot(x, y, color=color, lw=width, solid_capstyle="round",
                ls=(0,(4,2.2)) if color == GREY else "-", zorder=3)

    def mark(ax, xy, caption, offset, ha):
        ax.scatter(*xy, s=84, c=AMBER, edgecolors="white", lw=1.7, zorder=5)
        ax.annotate(caption, xy, xytext=offset, textcoords="offset points", ha=ha, va="center",
                    fontsize=12, color=AMBER, fontweight="bold", zorder=6,
                    bbox=dict(boxstyle="round,pad=.15", fc="white", ec="none", alpha=.93))

    text(.044, .936, f"第 741 路   在转弯中下降 {z[0]-z[-1]:.2f} μm", 23, INK, True)
    text(.954, .936, f"升降次数   {old['lifts']} → {new['lifts']}", 20, TEAL, True, "right")
    text(.045, .871, f"全程垂向行程   {old['dz']:.0f} → {new['dz']:.0f} μm"
         f"       三维长度   {old['s'][-1]:.2f} → {new['s'][-1]:.2f} mm", 13, MUTED)
    for x, label, color in [(.63, "原版", GREY), (.72, "最终版", TEAL), (.83, "转弯并下降", AMBER)]:
        fig.add_artist(lines.Line2D([x, x+.032], [.871]*2, transform=fig.transFigure, color=color,
                                    lw=3, ls=(0,(4,2)) if color == GREY else "-"))
        text(x+.04, .871, label, 12, color, True)
    rule(.043,.824,.957,.824)
    rule(.454,.088,.454,.79)
    section(.045,.772,"A","起点附近的板面投影")
    section(.485,.772,"B","全程高度变化")
    section(.485,.409,"C","倾斜圆弧的高度变化")
    text(.952,.409,f"弧长  {s[-1]-s[0]:.2f} mm",12,MUTED,False,"right")

    xy = axes([.083,.182,.346,.561])
    xy.set_aspect("equal")
    xy.set(xlim=(122,152), ylim=(12,42), xlabel="X (mm)", ylabel="Y (mm)",
           xticks=np.arange(125,151,5), yticks=np.arange(15,41,5))
    for r,color in [(old,GREY),(new,TEAL)]:
        draw(xy, r["p"][:,0], r["p"][:,1], color)
    draw(xy,p[:,0],p[:,1],AMBER,4)
    mark(xy,p[0,:2],"入弯",(-5, -17),"center")
    mark(xy,p[-1,:2],"出弯",(-15, -9),"right")
    start = new["p"][0,:2]
    xy.scatter(*start, s=69, c=TEAL, zorder=5, edgecolors="white", lw=1.5)
    xy.annotate("起点", start, xytext=(0,14), textcoords="offset points", ha="center", color=TEAL, fontsize=12)
    xy.annotate("", p[170,:2], p[137,:2], arrowprops=dict(arrowstyle="-|>",color=AMBER,
                lw=1.5, mutation_scale=20), zorder=7)
    text(.25,.091,f"空间半径  {arc['radius']:.2f} mm    ·    圆心角  {angle:.2f}°",12,MUTED,False,"center")

    profile = axes([.555,.541,.394,.182])
    end = max(old["s"][-1],new["s"][-1])
    profile.set(xlim=(-1,end+2),ylim=(165,692),xticks=np.arange(0,end+2,30),
                yticks=[225,375,525,625], xlabel="距起点的弧长 (mm)", ylabel="高度 (μm)")
    for r,color in [(old,GREY),(new,TEAL)]:
        draw(profile,r["s"],1000*r["p"][:,2],color,2.7)
    draw(profile,s,z,AMBER,4)
    profile.axvspan(s[0],s[-1],color="#FFE8D7",zorder=0)
    for r,color in [(old,GREY),(new,TEAL)]:
        level = r["heights"][1]
        profile.text(68,level+20,f"{level:.0f} μm",ha="center",color=color,fontweight="bold",fontsize=11)

    detail=axes([.555,.144,.394,.211])
    detail.set(xlim=(s[0]-1.5,s[-1]+1.5),ylim=(425,487),yticks=[430,440,450,460,470,480],
               xlabel="距起点的弧长 (mm)",ylabel="高度 (μm)")
    detail.set_xticks(np.arange(math.ceil((s[0]-1)/4)*4,s[-1]+1,4))
    detail.axvspan(s[0],s[-1],color="#FFF2E8",zorder=0)
    draw(detail,s,z,AMBER,3.5)
    mark(detail,(s[0],z[0]),f"入弯  {z[0]:.2f} μm",(11,10),"left")
    mark(detail,(s[-1],z[-1]),f"出弯  {z[-1]:.2f} μm",(-11,-10),"right")
    fig.savefig(output,dpi=160,facecolor="white",metadata={"Software":"Matplotlib"})
    plt.close(fig)
    print(f"741   {old['lifts']} -> {new['lifts']}   arc {angle:.4f} deg  drop {z[0]-z[-1]:.4f} um")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--baseline",type=Path,default=ROOT/"support/ten_ideas_1024/result/routes_ramp.json")
    ap.add_argument("--final",type=Path,default=ROOT/"result/routes_ramp.json")
    ap.add_argument("--out",type=Path,default=HERE/"route_741.png")
    args=ap.parse_args()
    render(sample(load(args.baseline)),sample(load(args.final)),args.out)
