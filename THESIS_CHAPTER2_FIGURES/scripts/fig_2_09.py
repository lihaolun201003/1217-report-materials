"""Line length and polar parameters of a general circular arc."""
import numpy as np
from common.geometry import DEG, arc, check_chain, check_equal, line, unit
from common.plot_style import (GRAY, arrow, canvas, dim, draw, guide, label,
                               limits, panel, path, point, standalone, tangent)

NAME="fig_2_09_line_and_arc"


def build():
    fig,((a,b),)=canvas(2.57,1,2)
    fig.subplots_adjust(left=.052,right=.955,bottom=.09,top=.82,wspace=.24)
    s=line((.64,1.23),29*DEG,4.3)
    limits(a,(-.48,5.72),(-.6,4.25))
    panel(a,"a","直波导")
    path(a,[s])
    point(a,s.a,r"$A$",(-3,-5)); point(a,s.b,r"$B$",(3,5))
    n=unit(s.angle-90*DEG)
    for p in (s.a,s.b):
        guide(a,p,p+.66*n)
    dim(a,s.a+.66*n,s.b+.66*n,r"$l_{\mathrm{s}}$",.28*n)
    tangent(a,s.points(.24)+(-.27,.45),s.angle,1.32,r"$\hat{\mathbf{t}}_{\mathrm{s}}$",(.13,.33))
    for axis, q, p in (("$x$",(1.12,0),(1.32,0)),("$y$",(0,1.02),(0,1.23))):
        arrow(a,(0,0),q,GRAY); label(a,p,axis,color=GRAY)
    label(a,(-.11,-.19),"$O$",color=GRAY)
    c=np.array([1.50,.89])
    r=2.11
    start,sweep=24*DEG,76*DEG
    s2=arc(c+r*unit(start),start+90*DEG,r,sweep)
    limits(b,(-.05,5.24),(-.25,4.51))
    panel(b,"b","圆弧波导")
    path(b,[s2])
    point(b,c,r"$C$",(-3,-3),color=GRAY)
    point(b,s2.a,r"$A$",(5,-3)); point(b,s2.b,r"$B$",(-4,5))
    for p in (s2.a,s2.b):
        guide(b,c,p,color=GRAY)
    guide(b,c,c+(2.68,0),color=GRAY)
    for deg0,deg1,rad,msg,pos in ((0,24,.87,r"$\theta_0$",(1.33,.28)),
                                    (24,100,.68,r"$\Delta\theta>0$",(.98,1.15))):
        ph=np.linspace(deg0,deg1,90)*DEG
        xy=c+rad*np.stack((np.cos(ph),np.sin(ph)),axis=1)
        draw(b,xy,GRAY,.66); arrow(b,xy[-13],xy[-1],GRAY,lw=.66,scale=5.5)
        label(b,c+pos,msg,color=GRAY)
    label(b,(3.08,1.85),r"$R$",color=GRAY)
    tangent(b,s2.a,s2.angle,.91,r"$\hat{\mathbf{t}}_A$",(.53,.10))
    tangent(b,s2.b,s2.end_angle,.9,r"$\hat{\mathbf{t}}_B$",(0,-.27))
    label(b,c+r*unit(start+.53*sweep)+(.65,.73),r"$l_{\mathrm{b}}=R|\Delta\theta|$")
    return fig,{"line":dict(check_chain([s]),length_error=check_equal(np.linalg.norm(s.b-s.a),s.length)),
                "arc":dict(check_chain([s2]),center_residual=check_equal(s2.center,c),
                           length_error=check_equal(s2.length,r*sweep))}


if __name__ == "__main__":
    standalone(NAME,build)
