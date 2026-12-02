"""A quarter-circle connection with perpendicular incidence on adjacent edges."""
from math import pi
from common.geometry import chain, check_chain, check_equal
from common.plot_style import (GRAY, canvas, guide, hdim,
                               label, limits, note, path, point, polygon, standalone,
                               tangent, vdim)

NAME="fig_2_13_adjacent_turn"


def build():
    fig,((ax,),)=canvas(2.92)
    fig.subplots_adjust(left=.065,right=.935,bottom=.145,top=.975)
    r,l1,l2=1.67,2.39,2.10
    s,q,t=chain((0,.82),0,[("line",l1),("arc",r,pi/2),("line",l2)])
    a,b=s.a,t.b
    limits(ax,(-1.05,6.8),(-.99,5.34))
    polygon(ax,[(0,0),(5.03,0),(5.03,b[1]),(0,b[1])],face="#f1f6f8")
    path(ax,[s,q,t])
    point(ax,a,r"$A$",(-5,-4)); point(ax,b,r"$B$",(4,4))
    point(ax,q.center,r"$C$",(-5,4),color=GRAY)
    guide(ax,q.center,q.a,color=GRAY); guide(ax,q.center,q.b,color=GRAY)
    label(ax,q.center+(1.02,-.23),r"$R$",color=GRAY)
    label(ax,q.center+(.48,-.53),r"$90^\circ$",color=GRAY)
    hdim(ax,a,q.a,-.27,r"$l_1$",offset=-.26)
    vdim(ax,q.b,b,5.59,r"$l_2$",offset=.12)
    tangent(ax,(.34,1.20),0,1.22,r"$\hat{\mathbf{t}}_A$",(-.25,.25))
    tangent(ax,(3.69,2.96),pi/2,1.22,r"$\hat{\mathbf{t}}_B$",(-.36,-.12))
    note(fig,r"$l_{\mathrm{L}}=l_1+l_2+\pi R/2$")
    return fig,dict(check_chain([s,q,t]),edge_residual=check_equal(b,(l1+r,.82+r+l2)),
                    turn_residual=check_equal(t.end_angle-s.angle,pi/2),
                    length_residual=check_equal(s.length+q.length+t.length,l1+l2+pi*r/2))


if __name__ == "__main__":
    standalone(NAME,build)
