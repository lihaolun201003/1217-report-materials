"""Physical height stack in the final G4 baseline."""
import numpy as np
from common.data_loader import load, planes
from common.geometry import check_equal
from common.plot_style import (BLUE, GRAY, ORANGE, canvas, draw, label, limits,
                               polygon, standalone, vdim)

NAME="fig_2_07_twenty_height_model"


def build():
    fig,((ax,),)=canvas(4.86)
    fig.subplots_adjust(left=.018,right=.988,bottom=.053,top=.958)
    gh=load("layer_planes")["glass"]
    lo,hi=gh["z_min_mm"],gh["z_max_mm"]
    data=planes()
    limits(ax,(0,11.1),(lo-.047,hi+.057),equal=False)
    polygon(ax,[(3.05,lo),(6.78,lo),(6.78,hi),(3.05,hi)],alpha=.74)
    label(ax,(4.96,hi+.032),"玻璃截面",size=8.3)
    label(ax,(7.15,hi+.032),r"$z\ /\ \mathrm{mm}$",ha="left",size=8.3)
    label(ax,(8.90,hi+.032),"高度标签",ha="left",size=8.3)
    for p in data:
        z=p["z_mm"]
        col=ORANGE if p["is_interface"] else BLUE
        draw(ax,[(3.2,z),(6.64,z)],col,1.14 if p["is_interface"] else .69,
             ls="-" if p["is_interface"] else (0,(4,3)))
        label(ax,(7.15,z),f"{z:+.3f}".replace("-","−"),ha="left",color=col)
        label(ax,(8.90,z),p["label"],ha="left",color=col)
    for z,name in ((lo,"下表面"),(hi,"上表面")):
        draw(ax,[(3.05,z),(6.78,z)],GRAY,.9)
        label(ax,(7.15,z),f"{z:+.3f}".replace("-","−"),ha="left",size=7.2,color=GRAY)
        label(ax,(8.90,z),name,ha="left",size=7.2,color=GRAY)
    vdim(ax,(3.05,lo),(3.05,hi),.38,r"$1\ \mathrm{mm}$",offset=.14)
    z1,z2=[p["z_mm"] for p in data if p["is_interface"]]
    vdim(ax,(3.05,z1),(3.05,z2),1.48,r"$500\ \mathrm{\mu m}$",offset=.13)
    vdim(ax,(3.05,-.225),(3.05,-.175),1.48,r"$50\ \mathrm{\mu m}$",offset=.13)
    for zc,zs in ((-.325,lo),(.625,hi)):
        vdim(ax,(3.05,min(zc,zs)),(3.05,max(zc,zs)),1.48,r"$25\ \mathrm{\mu m}$",
             offset=.13,outside=True,size=7.5)
    fig.text(.275,.024,"—  主体布线高度（18）",ha="left",color=BLUE,fontsize=7.7)
    fig.text(.62,.024,"—  接口高度（2）",ha="left",color=ORANGE,fontsize=7.7)
    zs=[p["z_mm"] for p in data]
    labels="L2 L3 L4 L5 L6 L7 L20 Z1_INTERFACE L8 L9 L10 L11 L12 L13 L14 L15 L16 Z2_INTERFACE L17 L18".split()
    assert [p["label"] for p in data]==labels
    return fig,{"ordered_planes":dict(zip(labels,zs)),"height_residual_mm":check_equal(zs,-.325+.05*np.arange(20)),
                "surface_margin_residual_mm":check_equal([zs[0]-lo,hi-zs[-1]],.025),
                "thickness_residual_mm":check_equal(hi-lo,1),
                "interface_gap_residual_mm":check_equal(z2-z1,.5)}


if __name__ == "__main__":
    standalone(NAME,build)
