"""Qualitative optical mechanisms drawn as vector fields and exact arcs."""
from matplotlib.collections import LineCollection
from matplotlib.patches import Ellipse
import numpy as np
from common.geometry import DEG, Projection, chain, check_chain, unit
from common.plot_style import (BLUE2, GRAY, ORANGE, RED, WARM, arrow, canvas, dim,
                               draw, guide, hdim, label, limits, note, panel, path,
                               point, standalone, vdim)

NAME = "fig_2_02_loss_and_crosstalk"


def field(ax, p, width, height, angle=0, color=WARM):
    for scale, alpha in ((1.7,.11),(1.30,.19),(1,.34),(.65,.51)):
        ax.add_patch(Ellipse(p,width*scale,height*scale,angle=angle,facecolor=color,
                             edgecolor="none",alpha=alpha,zorder=2))


def band(ax, segments):
    path(ax,segments,BLUE2,8)
    path(ax,segments,"#d4e3eb",6.5)


def build():
    fig, axs = canvas(3.58,2,3)
    fig.subplots_adjust(left=.04,right=.97,bottom=.114,top=.88,wspace=.22,hspace=.38)
    names=("传播损耗","弯曲辐射损耗","模式失配损耗","交叉损耗与串扰","相邻波导耦合","跨高度波导耦合")
    for ax,name,letter in zip(axs.flat,names,"abcdef"):
        limits(ax,(-.45,5.25),(-1.69,2.34))
        panel(ax,letter,name,y=1.04)
    a,b,c,d,e,f=axs.flat
    band(a,chain((0,0),0,[("line",4.75)]))
    x=np.linspace(0,4.75,130)
    xy=np.column_stack((x,np.zeros_like(x)))
    a.add_collection(LineCollection(np.stack((xy[:-1],xy[1:]),axis=1),
                      colors=[(.8,.38,.12,float(v)) for v in np.exp(-.52*x[:-1])],
                      linewidth=5,zorder=4))
    label(a,(.12,.47),r"$P_0$")
    label(a,(4.57,.47),r"$P(l)$")
    arrow(a,(.45,0),(1.13,0),ORANGE)
    for s in (1.62,2.65,3.71):
        arrow(a,(s,.19),(s+.29,.74),RED,lw=.75)
    label(a,(2.80,1.04),"散射／辐射",size=7.3,color=RED)
    hdim(a,(0,0),(4.75,0),-.91,r"$l$")
    bend=chain((0,-.60),0,[("line",1.45),("arc",2.15,65*DEG)])
    turn=bend[1]
    band(b,bend)
    for frac in (.29,.51,.72):
        p=turn.points(frac)
        theta=turn.angle+frac*turn.sweep
        outer=unit(theta-np.pi/2)
        field(b,p+.14*outer,.63,.34,theta/DEG)
        arrow(b,p+.29*outer,p+.78*outer+.18*unit(theta),RED,lw=.70)
    s=turn.points(.2)
    guide(b,turn.center,s,color=GRAY)
    point(b,turn.center,color=GRAY,size=2.2)
    label(b,(s+turn.center)/2+(-.26,.01),r"$R$")
    label(b,(4.27,-.97),"向包层泄漏",size=7.1,color=RED)
    band(c,bend)
    field(c,(.85,-.60),.62,.43)
    theta=turn.angle+.32*turn.sweep
    field(c,turn.points(.32)+.16*unit(theta-np.pi/2),.68,.56,theta/DEG,ORANGE)
    guide(c,(.85,-.36),(.72,.47))
    guide(c,turn.points(.34)+(.06,.20),(3.04,1.23))
    label(c,(.77,.72),"直波导模式",size=7.1)
    label(c,(3.46,1.51),"弯曲局部本征模式",size=7.1)
    point(c,turn.a,color=GRAY,size=2.5)
    label(c,(2.22,-1.32),"曲率突变处发生模式转换",size=7.1)
    q=np.array([2.45,.2])
    m=.57
    draw(d,[(0,.2),(4.92,.2)],BLUE2,5.4)
    draw(d,[(0,.2-2.45*m),(4.92,.2+2.47*m)],BLUE2,5.4)
    arrow(d,(.15,.2),(1.63,.2),WARM,lw=1.65)
    arrow(d,(3.24,.2),(4.78,.2),WARM,lw=1.65)
    arrow(d,(3.09,.565),(4.56,1.403),RED,lw=1.15)
    s=np.linspace(0,np.arctan(m),38)
    draw(d,q+1.12*np.column_stack((np.cos(s),np.sin(s))),GRAY,.75)
    label(d,(3.93,.64),r"$\theta$")
    label(d,(.18,.64),r"$P_{\mathrm{in}}$",ha="left")
    label(d,(4.94,-.33),r"$P_{\mathrm{through}}$",ha="right")
    label(d,(4.72,1.98),r"$P_{\mathrm{cross}}$",ha="right")
    for z in (0,1):
        draw(e,[(0,z),(4.70,z)],BLUE2,5.8)
        draw(e,[(.62,z),(4.12,z)],"#e4c19b",2.5)
        field(e,(2.4,z),1.39,.82)
    for u in (2.0,2.74):
        arrow(e,(u,.21),(u,.79),ORANGE,style="<->",lw=.74)
    label(e,(2.41,1.82),"倏逝场重叠",size=7.2)
    guide(e,(2.41,1.62),(2.41,1.19))
    vdim(e,(4.70,0),(4.70,1),4.83,r"$d$",offset=.15)
    hdim(e,(.62,0),(4.12,0),-.78,r"$L_{\mathrm{c}}$",offset=-.22)
    label(e,(2.34,-1.51),"中心线间距与耦合长度",size=7)
    p=Projection(-35*DEG,27*DEG,1.55)
    for y,z in ((.5,0),(1.25,.72)):
        draw(f,p([(0,y,z),(4,y,z)]),BLUE2,5.8)
        field(f,p((2.01,y,z)),1.55,.59,-17)
        arrow(f,p((.35,y,z)),p((.97,y,z)),ORANGE)
    j=p([(3.40,1.25,0),(3.40,1.25,.72)])
    guide(f,p((3.4,.5,0)),j[0])
    dim(f,*j,r"$\Delta z$",(.45,-.02))
    label(f,(2.13,-1.21),"空间分离影响耦合",size=7.2)
    note(fig,"各子图均为物理机制示意。场强为定性表达，高度方向非等比例显示。")
    return fig,{"straight_arc":check_chain(bend)}


if __name__ == "__main__":
    standalone(NAME,build)
