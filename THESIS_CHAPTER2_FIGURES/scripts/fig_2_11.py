"""The exact Z unit and optional collinear extensions."""
from math import pi
from common.geometry import chain, check_chain, check_equal
from common.plot_style import (BLUE, GRAY, canvas, guide, hdim, label, limits,
                               note, path, point, standalone, tangent, vdim)

NAME="fig_2_11_z_structure"


def build():
    fig,((ax,),)=canvas(2.96)
    fig.subplots_adjust(left=.07,right=.94,bottom=.15,top=.97)
    r,w=1.26,1.13
    parts=chain((0,0),0,[("arc",r,pi/2),("line",w),("arc",r,-pi/2)])
    s,m,t=parts
    a,b=s.a,t.b
    limits(ax,(-3.0,5.6),(-1.02,4.41))
    guide(ax,(-1.62,0),a,color=BLUE)
    guide(ax,b,b+(1.62,0),color=BLUE,lw=.88,zorder=4)
    path(ax,parts)
    point(ax,a,r"$A$",(-8,5)); point(ax,b,r"$B$",(4,5))
    hdim(ax,a,b,-.68,r"$F_{\mathrm{Z}}=2R$",offset=-.22)
    vdim(ax,a,b,4.66,r"$d$",offset=.16)
    vdim(ax,m.a,m.b,1.02,r"$w$",offset=-.47)
    for j,seg in enumerate((s,t)):
        off=(-8,-4) if j==0 else (10,1)
        point(ax,seg.center,r"$C_%d$"%(j+1),off,color=GRAY)
        guide(ax,seg.center,seg.a,color=GRAY); guide(ax,seg.center,seg.b,color=GRAY)
        label(ax,seg.center+(.66, .18) if j==0 else seg.center+(-.66,-.19),r"$R$",color=GRAY)
    tangent(ax,(-1.59,.20),0,.79,r"$\hat{\mathbf{t}}_A$",(0,.25))
    tangent(ax,b+(.37,-.25),0,.85,r"$\hat{\mathbf{t}}_B$",(0,-.34))
    label(ax,(-1.34,-.30),"可选延伸段",size=7,color=GRAY)
    label(ax,(3.96,4.15),"可选延伸段",size=7,color=GRAY)
    note(fig,r"$d=2R+w,\qquad F_{\mathrm{Z}}=2R,\qquad l_{\mathrm{Z}}=\pi R+w$")
    return fig,dict(check_chain(parts),displacement_residual=check_equal(b-a,(2*r,2*r+w)),
                    tangent_residual=check_equal(t.end_angle,s.angle),
                    length_residual=check_equal(sum(s.length for s in parts),pi*r+w))


if __name__ == "__main__":
    standalone(NAME,build)
