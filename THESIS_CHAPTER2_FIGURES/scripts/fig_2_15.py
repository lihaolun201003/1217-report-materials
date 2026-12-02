"""R15 vertical S-bend and its equal-scale circular-arc derivation."""
from math import cos, sqrt
import numpy as np
from common.data_loader import load
from common.geometry import DEG, Projection, check_chain, check_equal, s_pair, transition, unit, xyz
from common.plot_style import (BLUE, BLUE2, GRAY, ORANGE, arrow, canvas, dim,
                               draw, guide, hdim, label, limits, note, panel, path,
                               point, polygon, standalone, tangent, vdim)

NAME="fig_2_15_vertical_transition"


def build():
    fig,((a,b),)=canvas(3.02,1,2,gridspec_kw={"width_ratios":(1,1.12)})
    fig.subplots_adjust(left=.047,right=.963,bottom=.225,top=.835,wspace=.24)
    rules=load("process_rules")
    z0,z1=rules["z1_interface_mm"],rules["z2_interface_mm"]
    r=rules["min_bend_radius_mm"]
    segments=transition(z0,z1,r)
    s,t=segments
    f=t.b[0]
    p=Projection(31*DEG,27*DEG,6,z0)
    for z,x0,x1 in ((z0,-1.4,1.28),(z1,f-1.27,f+1.42)):
        polygon(a,p([(x0,-1.06,z),(x1,-1.06,z),(x1,1.06,z),(x0,1.06,z)]),alpha=.64)
    for seg in segments:
        draw(a,p(xyz((0,0),(1,0),seg.points())),ORANGE,2.15)
    ca,cm,cb=p([(0,0,z0),(s.b[0],0,s.b[1]),(f,0,z1)])
    draw(a,p([(-1.15,0,z0),(0,0,z0)]),BLUE,1.6)
    draw(a,p([(f,0,z1),(f+1.10,0,z1)]),BLUE,1.6)
    point(a,ca,r"$A$",(5,-4)); point(a,cm,r"$M$",(-4,6),color=ORANGE)
    point(a,cb,r"$B$",(5,-7))
    u=p((f+.76,1.08,z1))
    label(a,u+(-.12,.49),r"$z_b$",color=BLUE)
    label(a,p((-.82,1.05,z0))+(-.35,-.47),r"$z_a$",color=BLUE)
    j=p([(f+.55,-1.27,z0),(f+.55,-1.27,z1)])
    guide(a,cb,j[1])
    guide(a,p((f,0,z0)),j[0])
    dim(a,*j,r"$\Delta z$",(.18,-.02),ha="left")
    o=p((-1.65,.77,z0))+np.array([0.,1.10])
    for v,label_ in (((1.32,0,0),r"$\mathbf{t}_{\mathrm{h}}$"),((0,0,.21),r"$\mathbf{e}_z$")):
        terminal=o+p(v)-p((0,0,0))
        arrow(a,o,terminal,BLUE2)
        label(a,terminal+( .18,-.21) if v[0] else terminal+(-.24,.10),label_,color=BLUE2)
    limits(a,(-2.52,6.47),(-1.09,5.47))
    panel(a,"a","三维空间结构",y=1.055)

    rs,theta=2.63,46*DEG
    ss,tt=s_pair((0,0),0,rs,theta)
    aa,mm,bb=ss.a,ss.b,tt.b
    path(b,[ss,tt],ORANGE,2.1)
    limits(b,(-1.07,5.25),(-1.54,3.12))
    panel(b,"b","竖直平面内的解析几何",y=1.055)
    point(b,aa,r"$A$",(-5,-5)); point(b,mm,r"$M$",(-4,5),color=ORANGE)
    point(b,bb,r"$B$",(4,7))
    for i,seg in enumerate((ss,tt),1):
        c=seg.center
        for end in (seg.a,seg.b):
            guide(b,c,end,color=GRAY)
        point(b,c,r"$C_%d$"%i,(-4,5) if i==1 else (5,-4),color=GRAY)
        ph0=-90*DEG if i==1 else 90*DEG
        draw(b,np.array([c+.59*unit(ph) for ph in np.linspace(ph0,ph0+theta,48)]),GRAY,.69)
        label(b,c+.96*unit(ph0+.54*theta),r"$\theta$",color=GRAY)
    label(b,(.98,1.84),r"$R$",color=GRAY)
    label(b,(2.89,-.48),r"$R$",color=GRAY)
    hdim(b,aa,bb,-1.35,r"$F_{\mathrm{h}}$",offset=.26)
    vdim(b,aa,bb,4.73,r"$h$",offset=.13)
    tangent(b,(-.84,.24),0,.73,color=BLUE)
    tangent(b,bb+(.06,.20),0,.66,color=BLUE)
    note(fig,r"(a) $R=15\ \mathrm{mm}$，高度方向非等比例显示（$Z$ 放大 6 倍）。",.155)
    note(fig,r"(b) 等比例解析示意，为辨识圆心与转角选用较大 $\theta$。",.116)
    note(fig,r"$h=2R(1-\cos\theta),\qquad \theta=\arccos[1-h/(2R)]$",.073)
    note(fig,r"$F_{\mathrm{h}}=\sqrt{4Rh-h^2},\qquad l_{\mathrm{h}}=2R\theta$",.031)
    h=z1-z0
    return fig,{"physical_r15":dict(check_chain(segments),
                                    h_mm=h,projection_mm=f,
                                    height_residual_mm=check_equal(t.b[1]-s.a[1],h),
                                    projection_residual_mm=check_equal(f,sqrt(4*r*h-h*h)),
                                    length_residual_mm=check_equal(s.length+t.length,2*r*abs(s.sweep)),
                                    terminal_tangent_residual=check_equal(t.end_angle,0)),
                "equal_scale_derivation":dict(check_chain([ss,tt]),
                    height_residual=check_equal(bb[1],2*rs*(1-cos(theta))),
                    projection_residual=check_equal(bb[0],sqrt(4*rs*bb[1]-bb[1]**2)))}


if __name__ == "__main__":
    standalone(NAME,build)
