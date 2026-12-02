"""Three terminal orientation relationships in plan view."""
from math import sin
from common.geometry import DEG, chain, check_chain, check_equal
from common.plot_style import (canvas, direction, label, limits, panel, path, point,
                               polygon, standalone)

NAME="fig_2_06_connection_topology"


def build():
    fig,axs=canvas(2.13,1,3)
    fig.subplots_adjust(left=.05,right=.964,top=.82,bottom=.095,wspace=.16)
    cases=[
        ("同侧连接",(2.2,0),90,[("line",3.8),("arc",1.6,-90*DEG),("line",2.4),
                                ("arc",1.6,-90*DEG),("line",3.8)],(7.8,0),-180),
        ("对侧连接",(0,3.1),0,[("line",2),("arc",3,55*DEG),("arc",3,-55*DEG),
                              ("line",8-6*sin(55*DEG))],(10,None),0),
        ("相邻侧连接",(0,3),0,[("line",2.6),("arc",3.1,90*DEG),("line",3.9)],(5.7,10),90),
    ]
    checks={}
    for ax,case,l in zip(axs.flat,cases,"abc"):
        name,start,t,cmd,end,turn=case
        segments=chain(start,t*DEG,cmd)
        limits(ax,(-.85,10.85),(-1.15,10.6))
        panel(ax,l,name,1.015)
        polygon(ax,[(0,0),(10,0),(10,10),(0,10)],face="#f1f6f8")
        path(ax,segments)
        direction(ax,segments[0],.65); direction(ax,segments[-1],.74)
        point(ax,start,r"$A$",(3,-5) if start[0]==0 else (0,6))
        point(ax,segments[-1].b,r"$B$",(5,-6) if l=="c" else (-8,5))
        label(ax,(5,8.2 if l=="a" else 1.20),"切向夹角 $%d^\\circ$" % abs(turn))
        expected=[v for v in end if v is not None]
        observed=[segments[-1].b[i] for i,v in enumerate(end) if v is not None]
        checks[l]=dict(check_chain(segments),edge_residual=check_equal(observed,expected),
                       tangent_angle_residual=check_equal(segments[-1].end_angle-t*DEG,turn*DEG))
    return fig,checks


if __name__ == "__main__":
    standalone(NAME,build)
