"""Spatial clearances evaluated over entire exact vertical S bends."""
from math import acos, atan2, pi, sin
import numpy as np
from common.data_loader import load
from common.geometry import DEG, Projection, check_chain, check_equal, norm, transition, xyz
from common.plot_style import (BLUE, BLUE2, GLASS, GRAY, ORANGE, RED,
                               canvas, draw, guide, label, limits, note,
                               point, polygon, standalone)

NAME="fig_2_17_3d_clearance_constraints"


def min_to_arc(seg, q):
    """Exact nearest point in the vertical plane, including endpoints."""
    start=atan2(*(seg.a-seg.center)[::-1])
    th=atan2(*(q-seg.center)[::-1])
    frac=[0.,1.]
    for n in range(-2,3):
        for phase in (th+2*n*pi,th+(2*n+1)*pi):
            f=(phase-start)/seg.sweep
            if 0<f<1:
                frac.append(f)
    p=seg.points(frac)
    index=np.argmin(np.linalg.norm(p-q,axis=1))
    return norm(p[index]-q),p[index]


def closest_example(segments, z_flat, distance):
    first=segments[0]
    r=first.radius
    # An outward common normal on the first arc determines the flat line's x.
    c=first.center
    phase=acos((c[1]-z_flat)/(r+distance))
    assert phase<first.sweep
    q=np.array([c[0]+(r+distance)*sin(phase),z_flat])
    # Minimization over a y-directed line reduces to the XZ plane, since y=0
    # belongs to the segment and the entire lift lies at y=0.
    candidates=[min_to_arc(s,q) for s in segments]
    minimum,p=min(candidates,key=lambda row:row[0])
    return np.array([p[0],0.,p[1]]),np.array([q[0],0.,q[1]]),minimum,candidates


def build():
    fig,axs=canvas(2.95,1,3,gridspec_kw={"width_ratios":(1,1.08,1.08)})
    fig.subplots_adjust(left=.031,right=.970,top=.82,bottom=.238,wspace=.15)
    a,b,c=axs.flat
    rules=load("process_rules")
    g=rules["min_3d_clearance_mm"]
    r=rules["min_bend_radius_mm"]
    z0,z1,zmid=.025,.325,.075
    p=Projection(35*DEG,23*DEG,13,z0)
    f=2.17
    for z,delta in ((z0,0),(z0+g,1)):
        polygon(a,p([(-f,-1.60,z),(f,-1.60,z),(f,1.60,z),(-f,1.60,z)]),
                face=GLASS,alpha=.48 if delta else .63)
    draw(a,p([(-f,0,z0),(f,0,z0)]),BLUE,1.8)
    draw(a,p([(0,-1.60,z0+g),(0,1.60,z0+g)]),BLUE2,1.8)
    guide(a,p([(0,-1.60,z0),(0,1.60,z0)])[0],p([(0,-1.60,z0),(0,1.60,z0)])[1])
    low,high=p([(0,0,z0),(0,0,z0+g)])
    draw(a,[low,high],ORANGE,1.2,zorder=7)
    for q in (low,high):
        point(a,q,color=ORANGE,size=2.5)
    guide(a,high,high+(1.08,.47),color=GRAY)
    label(a,high+(1.20,.54),r"$50\ \mathrm{\mu m}$",ha="left",size=7.6)
    label(a,(-1.11,-1.38),r"$z=+0.025\ \mathrm{mm}$",size=7.27)
    label(a,(-.93,1.55),r"$z=+0.075\ \mathrm{mm}$",size=7.27)
    label(a,(0,-1.92),"虚线为上方波导的投影",size=7.2,color=GRAY)
    limits(a,(-3.13,3.18),(-2.20,2.43))
    headings=[("a","跨高度投影交叉")]
    segments=transition(z0,z1,r)
    f=segments[-1].b[0]
    results={}
    for ax,key,distance,title,col in ((b,"b",.062,"升降段空间间距",GRAY),
                                      (c,"c",.032,"三维间距不足",RED)):
        e,k,d,candidates=closest_example(segments,zmid,distance)
        for seg in segments:
            draw(ax,p(xyz((0,0),(1,0),seg.points())),ORANGE,2.04)
        draw(ax,p([(-.59,0,z0),(0,0,z0)]),BLUE,1.5)
        draw(ax,p([(f,0,z1),(f+.52,0,z1)]),BLUE,1.5)
        draw(ax,p([(k[0],-1.41,k[2]),(k[0],1.73,k[2])]),BLUE2,1.77)
        pe,pk=p([e,k])
        draw(ax,[pe,pk],col,1.15,zorder=7)
        point(ax,pe,color=ORANGE,size=2.6)
        point(ax,pk,color=col,size=2.6,open=True)
        tip=(pe+pk)/2+(-1.41,1.34)
        guide(ax,(pe+pk)/2,tip,color=col)
        expr=r"$d_{\min}=%.0f\ \mathrm{\mu m}$"%(1000*d)
        label(ax,tip+(-.27,.20),expr,ha="left",color=col,size=7.5)
        label(ax,(1.89,-.51),r"$d_{\min}\geq50\ \mathrm{\mu m}$" if d>=g else
              r"$d_{\min}<50\ \mathrm{\mu m}$",color=col,size=7.65)
        limits(ax,(-.84,4.56),(-.8,5.22))
        headings.append((key,title))
        residual=check_equal(d,distance)
        assert (d>=g)==(key=="b")
        results[key]=dict(minimum_um=1000*d,expected_um=1000*distance,
                          check_residual_mm=residual,
                          nearest_lift_xyz_mm=e.tolist(),nearest_flat_xyz_mm=k.tolist(),
                          per_arc_minima_um=[float(1000*v[0]) for v in candidates])
    for ax,(letter,title) in zip(axs.flat,headings):
        fig.text(ax.get_position(original=True).x0,.848,f"({letter})  {title}",
                 fontsize=8.5,ha="left",va="center")
    note(fig,r"高度方向非等比例显示（$Z$ 放大 13 倍）。距离按未缩放的三维中心线计算。",.136)
    note(fig,r"跨高度／升降段三维阈值 $50\ \mathrm{\mu m}$，同高度非交叉阈值 $80\ \mathrm{\mu m}$。",.078)
    note(fig,r"(b)、(c) 升降段均为 $R=15\ \mathrm{mm}$ 双圆弧，最近距离取两段圆弧的全局最小值。",.028)
    return fig,{"a":{"minimum_um":1000*g,"gap_residual_mm":check_equal(norm([0,0,z0+g-z0]),g)},
                **results,"lift":check_chain(segments)}


if __name__ == "__main__":
    standalone(NAME,build)
