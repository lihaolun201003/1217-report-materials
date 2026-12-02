"""Equal-scale local D56 spacing and orthogonal crossing examples (micrometres)."""
from math import pi
import numpy as np
from common.data_loader import MIN_CROSS_ANGLE, SAGITTA, load
from common.geometry import check_equal, crossing_window_rule, unit
from common.plot_style import (BLUE2, GLASS, GRAY, ORANGE, RED, canvas,
                               draw, guide, hdim, label, limits, note, panel,
                               polygon, standalone, vdim)

NAME="fig_2_16_same_plane_constraints"


def strip(ax,a,b,w,color=GLASS,edge=BLUE2):
    a,b=np.asarray(a),np.asarray(b)
    d=b-a
    n=np.array([-d[1],d[0]])/np.linalg.norm(d)*w/2
    polygon(ax,[a+n,b+n,b-n,a-n],face=color,edge=edge,alpha=.75)
    draw(ax,[a,b],edge,.70,ls=(0,(3,2)))


def build():
    fig,axs=canvas(4.48,2,2)
    fig.subplots_adjust(left=.055,right=.965,top=.895,bottom=.135,hspace=.31,wspace=.18)
    a,b,c,d=axs.flat
    names=("合法平行排布","合法横向交叉","非法非交叉贴近","非法重叠")
    for ax,l,name in zip(axs.flat,"abcd",names):
        panel(ax,l,name,y=1.015)
    rules=load("process_rules")
    w=1000*rules["waveguide_width_mm"]
    g=1000*rules["same_layer_2d_clearance_mm"]
    edge=g-w
    limits(a,(-166,196),(-128,137))
    for y in (-g/2,g/2):
        strip(a,(-155,y),(33,y),w)
    vdim(a,(33,15),(33,65),53,r"$50\ \mathrm{\mu m}$",offset=7,dy=11)
    vdim(a,(33,-15),(33,15),53,r"$30\ \mathrm{\mu m}$",offset=7)
    vdim(a,(33,-40),(33,40),131,r"$80\ \mathrm{\mu m}$",offset=7)
    for y,s in ((98,"等效宽度"),(-93,"边缘间距"),(-114,"中心线间距")):
        label(a,(-56,y),s,size=7.5,color=GRAY)
    half=1000*crossing_window_rule(g/1000,SAGITTA)
    limits(b,(-164,167),(-184,141))
    strip(b,(-149,0),(149,0),w)
    strip(b,(0,-129),(0,129),w)
    for x,y in [((-half,0),(half,0)),((0,-half),(0,half))]:
        draw(b,[x,y],ORANGE,2.4,alpha=.84,zorder=5)
    for x,y in [((-half,-12),(-half,12)),((half,-12),(half,12)),
                ((-12,-half),(12,-half)),((-12,half),(12,half))]:
        draw(b,[x,y],ORANGE,.82,zorder=6)
    angles=np.linspace(0,pi/2,80)
    draw(b,[44*unit(t) for t in angles],GRAY,.67,zorder=7)
    label(b,(69,59),r"$\theta=90^\circ$",color=GRAY,size=7.4)
    guide(b,(-half,-10),(-107,-54),color=ORANGE)
    label(b,(-161,-66),"局部交叉豁免",ha="left",size=7.15,color=ORANGE)
    hdim(b,(-half,-12),(half,-12),-148,r"$2a=162\ \mathrm{\mu m}$",offset=-15,size=7.5)
    limits(c,(-166,171),(-104,115))
    local_d=60
    for y in (-local_d/2,local_d/2):
        strip(c,(-143,y),(64,y),w)
    polygon(c,[(-142,-5),(64,-5),(64,5),(-142,5)],face="#dfacac",edge=RED,alpha=.75)
    vdim(c,(64,-local_d/2),(64,local_d/2),88,r"$60\ \mathrm{\mu m}$",offset=7,color=RED)
    label(c,(-39,-85),r"$d<80\ \mathrm{\mu m}$",color=RED)
    limits(d,(-166,171),(-104,115))
    strip(d,(-150,0),(48,0),w)
    strip(d,(-45,0),(150,0),w,color="#d9e5e9")
    polygon(d,[(-45,-w/2),(48,-w/2),(48,w/2),(-45,w/2)],face="#ead1d1",edge=RED)
    draw(d,[(-45,0),(48,0)],RED,1.2,ls="--",zorder=6)
    guide(d,(0,25),(0,50),color=RED)
    label(d,(0,68),"两中心线共线重叠",color=RED)
    label(d,(0,-70),"横向交叉豁免不适用",color=GRAY,size=7.5)
    note(fig,r"D56 基础几何交叉角门限为 $5^\circ$。合法交叉只在橙色局部区间豁免间距约束。",.067)
    note(fig,r"$50\ \mathrm{\mu m}$ 为等效几何宽度。$5^\circ$ 为几何门限，光学安全角待验证。",.028)
    assert 0 < local_d < g and MIN_CROSS_ANGLE < 90
    return fig,{"effective_width_um":w,"edge_gap_um":edge,"same_plane_centerline_um":g,
                "parallel_sum_residual_um":check_equal(w+edge,80),
                "d56_crossing_angle_deg":90,"d56_angle_threshold_deg":MIN_CROSS_ANGLE,
                "d56_local_half_window_um":half,"d56_sagitta_um":1000*SAGITTA,
                "d56_window_residual_um":check_equal([half,2*half],[81,162]),
                "noncrossing_illegal_distance_um":local_d,"overlap_centerline_distance_um":0}


if __name__ == "__main__":
    standalone(NAME,build)
