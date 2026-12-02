"""End-face port projection and neighbouring interface centers."""
import numpy as np
from common.data_loader import CENTER0, columns, interface_centers, ports
from common.geometry import check_equal
from common.plot_style import (BLUE, GRAY, canvas, guide, hdim, label, limits, note,
                               panel, standalone, vdim)

NAME="fig_2_05_mpo_port_array"


def row(ax,x,y,size):
    ax.plot(x,np.full_like(x,y),"o",ms=size,mec=BLUE,mfc="#e1edf3",mew=.78,zorder=5)


def build():
    fig,((a,),(b,))=canvas(2.83,2,1,gridspec_kw={"height_ratios":(1.36,1)})
    fig.subplots_adjust(left=.06,right=.95,top=.88,bottom=.154,hspace=.49)
    cs=columns()
    limits(a,(-2.83,2.83),(-.65,1.04))
    panel(a,"a","单组接口正视图",y=1.035)
    for i,y in enumerate((0,.5),1):
        row(a,cs,y,4.4)
        label(a,(-2.02,y),f"第 {i} 行",ha="right")
    for i,x in enumerate(cs,1):
        label(a,(x,-.23),str(i),size=7)
    label(a,(-2.02,-.23),"列号",ha="right",size=7.5)
    vdim(a,(cs[-1],0),(cs[-1],.5),2.02,r"$500\ \mathrm{\mu m}$",offset=.08)
    hdim(a,(cs[7],.5),(cs[8],.5),.78,r"$250\ \mathrm{\mu m}$",offset=.15,outside=True)
    label(a,(0,-.49),"32 个光学端口")
    limits(b,(-1.25,20.2),(-.76,1.86))
    panel(b,"b","相邻接口组",y=1.13)
    for i,c in enumerate(interface_centers()[:2],1):
        for y in (0,.5):
            row(b,c+cs,y,2.7)
        guide(b,(c,-.20),(c,1.4),color=GRAY)
        label(b,(c,-.49),f"第 {i} 组")
    guide(b,(0,-.08),(0,.7),color=GRAY)
    label(b,(0,-.49),"侧边起点",size=7.5)
    hdim(b,(0,.68),(CENTER0,.68),1.20,r"$7.5\ \mathrm{mm}$",offset=.30)
    hdim(b,(CENTER0,.68),(CENTER0+9,.68),1.20,r"$9\ \mathrm{mm}$",offset=.30)
    note(fig,r"$9\ \mathrm{mm}$ 为接口中心距的几何建模参数")
    pp=ports()
    assert pp.shape==(4,16,2,16,3) and len(np.unique(pp.reshape(-1,3),axis=0))==2048
    return fig,{"ports_shape":list(pp.shape),"unique_coordinates":2048,
                "column_pitch_residual_mm":check_equal(np.diff(cs),.25),
                "row_pitch_residual_mm":check_equal(pp[:,:,1,:,2]-pp[:,:,0,:,2],.5),
                "group_pitch_residual_mm":check_equal(np.diff(interface_centers()),9),
                "first_center_residual_mm":check_equal(interface_centers()[0],7.5)}


if __name__ == "__main__":
    standalone(NAME,build)
