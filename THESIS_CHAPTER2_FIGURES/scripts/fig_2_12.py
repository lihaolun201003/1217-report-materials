"""Equal-radius, opposed-sweep circular S-bend derivation."""
from math import cos, sin, sqrt
import numpy as np
from common.geometry import DEG, check_chain, check_equal, s_pair, unit
from common.plot_style import (GRAY, arrow, canvas, draw, guide, hdim,
                               label, limits, note, path, point, standalone,
                               tangent, vdim)

NAME="fig_2_12_s_structure"


def angle_mark(ax,c,start,stop,r=.62):
    p=np.array([c+r*unit(t) for t in np.linspace(start,stop,60)])
    draw(ax,p,GRAY,.68)


def build():
    fig,((ax,),)=canvas(3.22)
    fig.subplots_adjust(left=.055,right=.948,bottom=.19,top=.99)
    r,theta=3.40,45*DEG
    s,t=s_pair((0,0),0,r,theta)
    a,m,b=s.a,s.b,t.b
    limits(ax,(-.86,6.93),(-2.05,3.99))
    for q,text in (((6.14,0),"$u$"),((0,3.75),"$v$")):
        arrow(ax,(0,0),q,GRAY,lw=.7)
        label(ax,q+np.array((.21,0) if text=="$u$" else (.24,-.06)),text,color=GRAY)
    path(ax,[s,t])
    point(ax,a,r"$A$",(-6,-4)); point(ax,m,r"$M$",(1,5)); point(ax,b,r"$B$",(5,-9))
    for i,seg in enumerate((s,t),1):
        c=seg.center
        point(ax,c,r"$C_%d$"%i,(-4,5) if i==1 else (3,-5),color=GRAY)
        guide(ax,c,seg.a,color=GRAY); guide(ax,c,seg.b,color=GRAY)
        ang=-90*DEG if i==1 else 90*DEG
        angle_mark(ax,c,ang,ang+theta)
        label(ax,c+1.01*unit(ang+.55*theta),r"$\theta$",color=GRAY)
    label(ax,(1.04,2.48),r"$R$",color=GRAY)
    label(ax,(3.77,-.73),r"$R$",color=GRAY)
    hdim(ax,a,m,-.77,r"$u_1$",offset=.17)
    vdim(ax,(m[0],0),m,3.06,r"$v_1$",offset=.11)
    hdim(ax,a,b,-1.79,r"$F_{\mathrm{S}}$",offset=.19)
    vdim(ax,a,b,5.95,r"$d$",offset=.14)
    tangent(ax,(.10,-.37),0,.9,r"$\hat{\mathbf{t}}_A$",(0,.18))
    tangent(ax,b+(.06,.29),0,.77,r"$\hat{\mathbf{t}}_B$",(.14,.23))
    note(fig,r"$u_1=R\sin\theta,\qquad v_1=R(1-\cos\theta)$",.102)
    note(fig,r"$F_{\mathrm{S}}=2R\sin\theta=\sqrt{4Rd-d^2},\qquad d=2R(1-\cos\theta)$",.041)
    u1,v1=r*sin(theta),r*(1-cos(theta))
    return fig,dict(check_chain([s,t]),midpoint_residual=check_equal(m,(u1,v1)),
                    displacement_residual=check_equal(b,(2*u1,2*v1)),
                    center_residual=check_equal([s.center,t.center],[(0,r),(2*u1,2*v1-r)]),
                    radical_residual=check_equal(b[0],sqrt(4*r*b[1]-b[1]**2)),
                    terminal_tangent_residual=check_equal(t.end_angle,0))


if __name__ == "__main__":
    standalone(NAME,build)
