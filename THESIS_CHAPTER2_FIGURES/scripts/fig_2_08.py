"""Three complete frozen G4 routes and their physical height profiles."""
import numpy as np
from common.data_loader import ROUTE_IDS, load, routes
from common.geometry import DEG, Projection
from common.route_geometry import route_geometry
from common.plot_style import (BLUE, ORANGE, PALE, canvas, draw,
                               label, limits, note, panel, point, standalone)

NAME="fig_2_08_three_route_types"


def build():
    fig,axs=canvas(3.08,2,3,gridspec_kw={"height_ratios":(1.47,1)})
    fig.subplots_adjust(left=.10,right=.975,bottom=.198,top=.846,wspace=.47,hspace=.55)
    records=routes()
    radius=load("process_rules")["min_bend_radius_mm"]
    names=("接口高度直连","单主体高度连接","多主体高度连接")
    p=Projection(37*DEG,28*DEG,82)
    evidence={}
    for i,(name,rid) in enumerate(zip(names,ROUTE_IDS)):
        a,b=axs[:,i]
        r=records[rid]
        parts,checks=route_geometry(r,radius)
        all_=np.concatenate([v for _,curves,_,_ in parts for v in curves])
        local=all_[0].copy()
        projected=p(all_-local)
        start,end=projected[0],projected[-1]
        span=max(np.ptp(projected[:,0]),np.ptp(projected[:,1]),10)
        x0,y0=(projected.min(axis=0)+projected.max(axis=0))/2
        limits(a,(x0-.67*span,x0+.67*span),(y0-.48*span,y0+.48*span))
        panel(a,"abc"[i],name,y=1.231,x=.5,ha="center")
        label(a,(.50,1.056),f"Route {rid}  ·  {r['n_transitions']} 个升降段",
              size=7.2,transform=a.transAxes,clip_on=False)
        s0=0.0
        for kind, curves, offsets, horizontal in parts:
            color=ORANGE if kind=="transition" else BLUE
            for curve,s,length in zip(curves,offsets,horizontal):
                draw(a,p(curve-local),color,1.9)
                draw(b,np.column_stack((s0+s,curve[:,2])),color,1.45,zorder=4)
                s0+=length
        pt_off=((-2,6),(5,-5)) if start[0]<end[0] else ((5,5),(-5,-5))
        point(a,start,"$A$",pt_off[0]); point(a,end,"$B$",pt_off[1])
        a.text(.5,-.135,r"$A$ %s  ·  $B$ %s"%(r["source_endpoint"],r["target_endpoint"]),
               ha="center",va="center",transform=a.transAxes,fontsize=7.05)
        zs=sorted(set(round(float(z),6) for z in r["layer_z_sequence"]))
        assert (r["n_transitions"]==0 and len(zs)==1 if i==0 else
                r["n_transitions"]==2 and len(zs)==2 if i==1 else
                r["n_transitions"]>=4 and len(zs)>=3)
        b.set(xlim=(0,s0),ylim=(zs[0]-.041,zs[-1]+.041))
        b.set_yticks(zs,[("%+.3f"%z).replace("-","−") for z in zs],fontsize=7)
        b.set_xticks([0,s0/2,s0],[f"{s:.0f}" for s in [0,s0/2,s0]],fontsize=7)
        for spine in ("top","right"):
            b.spines[spine].set_visible(False)
        b.tick_params(axis="both",length=2.5,width=.6,pad=2)
        b.grid(axis="y",color=PALE,ls=":",lw=.55)
        b.set_xlabel(r"$s_{xy}\ /\ \mathrm{mm}$",labelpad=1,fontsize=7.6)
        if i==0:
            b.set_ylabel(r"$z\ /\ \mathrm{mm}$",labelpad=2,fontsize=7.6)
        evidence[str(rid)]=dict(checks,source=r["source_endpoint"],target=r["target_endpoint"],
                                heights_mm=zs,transitions=r["n_transitions"])
    note(fig,r"轴测图各自适框，$XY$ 等比例。高度方向非等比例显示（$Z$ 放大 82 倍）。",.075)
    note(fig,r"蓝色为平面段，橙色为升降段。$s_{xy}$ 为累计水平投影弧长。",.034)
    return fig,evidence


if __name__ == "__main__":
    standalone(NAME,build)
