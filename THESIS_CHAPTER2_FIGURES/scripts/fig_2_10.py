"""Closed U connections with positive and zero intermediate straight length."""
from math import pi
from common.geometry import chain, check_chain, check_equal
from common.plot_style import (GRAY, canvas, direction, guide, hdim, label,
                               limits, note, panel, path, point, standalone, vdim)

NAME="fig_2_10_u_structure"


def build():
    fig,((a,b),)=canvas(2.67,1,2,gridspec_kw={"width_ratios":(1.42,1)})
    fig.subplots_adjust(left=.045,right=.974,bottom=.16,top=.82,wspace=.12)
    checks={}
    for ax,w,letter,title in ((a,2.55,"a","一般 U 型"),(b,0,"b","退化半圆")):
        r,l1,l2=1.13,1.64,1.64
        cmds=[("line",l1),("arc",r,-pi/2)]
        if w>0:
            cmds.append(("line",w))
        cmds.extend([("arc",r,-pi/2),("line",l2)])
        segs=chain((0,0),pi/2,cmds)
        start,end=segs[0].a,segs[-1].b
        turn1,turn2=segs[1],segs[-2]
        limits(ax,(-1.07,2*r+w+.96),(-1.15,3.88))
        panel(ax,letter,title)
        guide(ax,(-.55,0),(end[0]+.56,0))
        path(ax,segs)
        point(ax,start,r"$A$",(-4,-2)); point(ax,end,r"$B$",(4,-2))
        direction(ax,segs[0],.58); direction(ax,segs[-1],.66)
        hdim(ax,start,end,-.82,r"$d$" if w else r"$d=2R$",offset=.19)
        if w:
            hdim(ax,turn1.b,turn2.a,3.36,r"$w$",offset=.22)
            vdim(ax,start,turn1.a,-.69,r"$l_1$",offset=-.37)
            vdim(ax,end,turn2.b,end[0]+.66,r"$l_2$",offset=.06)
        else:
            label(ax,(r,3.31),r"$w=0$")
        arcs=(turn1,turn2) if w else (turn1,)
        for j,t in enumerate(arcs):
            cx,cy=t.center
            point(ax,t.center,r"$C_%d$"%(j+1) if w else r"$C$",(-3,-4),color=GRAY)
            guide(ax,t.center,t.a,color=GRAY); guide(ax,t.center,t.b,color=GRAY)
            label(ax,(cx+(.22 if j==0 else -.27),cy+.64),r"$R$",color=GRAY)
            if w:
                label(ax,(cx+(-.37 if j==0 else .34),cy+.36),r"$90^\circ$",color=GRAY,size=7.2)
        if not w:
            guide(ax,turn2.center,turn2.b,color=GRAY)
        if not w:
            point(ax,turn1.b,open=True,size=2.5)
        checks[letter]=dict(check_chain(segs),offset_residual=check_equal(end[0],2*r+w),
                            side_closure_residual=check_equal(end[1],l1-l2),
                            endpoint_turn_residual=check_equal(segs[-1].end_angle-segs[0].angle,-pi),
                            length_residual=check_equal(sum(s.length for s in segs),l1+l2+w+pi*r))
    note(fig,r"$d=2R+w,\qquad l_{\mathrm{U}}=l_1+l_2+w+\pi R$。同一直线侧边：$l_1=l_2$。")
    return fig,checks


if __name__ == "__main__":
    standalone(NAME,build)
