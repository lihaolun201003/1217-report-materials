"""Orthographic projection of the 64 two-row interface arrays."""
import numpy as np
from common.data_loader import BOARD, SIDES, interface_centers, load, ports
from common.geometry import DEG, Projection, check_equal
from common.plot_style import (BLUE, BLUE2, GLASS, arrow, canvas, dim, guide,
                               label, limits, note, polygon, standalone)

NAME="fig_2_04_routing_space"


def build():
    fig,((ax,),)=canvas(3.61)
    fig.subplots_adjust(left=.035,right=.965,bottom=.085,top=.985)
    p=Projection(36*DEG,31*DEG,15,-.35)
    g=load("layer_planes")["glass"]
    z0,z1=g["z_min_mm"],g["z_max_mm"]
    b=BOARD
    base=[(0,0,z0),(b,0,z0),(b,b,z0),(0,b,z0)]
    top=[(x,y,z1) for x,y,_ in base]
    polygon(ax,p(base),alpha=.51)
    for i in range(4):
        j=(i+1)%4
        polygon(ax,p([base[i],base[j],top[j],top[i]]),alpha=.37,face="#bed8e7")
    polygon(ax,p(top),face=GLASS,alpha=.32,zorder=2)
    coords=ports()
    for side,rows in zip(SIDES,coords):
        ax.scatter(*p(rows.reshape(-1,3)).T,color=BLUE if side in "SW" else BLUE2,
                   s=.145,linewidths=0,zorder=4)
    for side,xy,off in (("S",(75,0),(10,-16)),("W",(0,75),(-15,-8)),
                        ("N",(75,b),(-7,9)),("E",(b,75),(9,8))):
        label(ax,p((*xy,z1))+off,side,size=9.5,color=BLUE)
    for a,e,textoff in ((base[0],base[1],(3,-6)),(base[0],base[3],(-3,-6))):
        pa,pb=p([a,e])
        ea,eb=pa+(0,-12),pb+(0,-12)
        guide(ax,pa,ea); guide(ax,pb,eb)
        dim(ax,ea,eb,r"$150\ \mathrm{mm}$",textoff)
    a,e=p([base[1],top[1]])
    guide(ax,a,a+(15,0)); guide(ax,e,e+(15,0))
    dim(ax,a+(15,0),e+(15,0),r"$1\ \mathrm{mm}$",(3,0),ha="left")
    key=np.array([-86.,-3.])
    for s,d in (("$X$",(22,0,0)),("$Y$",(0,22,0)),("$Z$",(0,0,.92))):
        v=p(d)-p((0,0,0))
        arrow(ax,key,key+v,BLUE2)
        label(ax,key+v+2.7*v/np.linalg.norm(v),s,
              ha="right" if s=="$Y$" else "center",size=8)
    limits(ax,(-121,157),(-23,126))
    label(ax,(16,72),r"每侧 16 组，中心距 $9\ \mathrm{mm}$")
    label(ax,(16,61),"共 64 组／2048 个端口")
    note(fig,r"轴测投影，$XY$ 等比例。高度方向非等比例显示（$Z$ 放大 15 倍）。")
    return fig,{"sides":len(coords),"interfaces":64,"ports":int(coords.size//3),
                "interface_pitch_residual_mm":check_equal(np.diff(interface_centers()),9),
                "thickness_residual_mm":check_equal(z1-z0,1)}


if __name__ == "__main__":
    standalone(NAME,build)
