"""Seven classified circular-arc combinations extracted from the G4 baseline."""
from math import pi, sin, cos, atan2
import numpy as np
from common.data_loader import ARC_TYPES, ROOT, load, read_json, routes
from common.geometry import check_chain, check_equal, from_record, unit
from common.plot_style import (BLUE, GRAY, ORANGE, arrow, canvas, draw,
                               label, limits, note, panel, point, standalone)

NAME="fig_2_14_multi_arc_structures"
UNIT_COLORS={"S":BLUE,"Z":ORANGE,"Q":"#477b74"}
SEQUENCES=("S","S+S","S+Z","Z+S","S+Q","Q+S","S+S+Q")


def block_geometry(kind, segments, radius):
    r=radius
    theta=segments[0].sweep
    check_equal([s.radius for s in segments if s.center is not None],r)
    start=segments[0].angle
    x,y=unit(start),unit(start+pi/2)
    delta=segments[-1].b-segments[0].a
    turn=segments[-1].end_angle-start
    observed=[delta@x,delta@y,atan2(sin(turn),cos(turn))]
    sig=np.sign(theta)
    if kind=="S":
        assert len(segments)==2 and 0<abs(theta)<pi/2
        check_equal(segments[-1].sweep,-theta)
        expected=[2*r*sin(abs(theta)),sig*2*r*(1-cos(theta)),0]
    elif kind=="Z":
        assert len(segments)==3 and segments[1].center is None and segments[1].length>0
        check_equal([theta,segments[-1].sweep],[sig*pi/2,-sig*pi/2])
        expected=[2*r,sig*(2*r+segments[1].length),0]
    else:
        assert kind=="Q" and len(segments)==1
        check_equal(abs(theta),pi/2)
        expected=[r,sig*r,theta]
    return np.asarray(expected),check_equal(observed,expected)


def build():
    fig,axs=canvas(5.55,4,2)
    fig.subplots_adjust(left=.035,right=.967,top=.885,bottom=.092,wspace=.12,hspace=.53)
    fig.text(.045,.973,"对侧连接",ha="left",va="center",fontsize=9.2,color=BLUE)
    fig.text(.045,.508,"相邻侧连接",ha="left",va="center",fontsize=9.2,color=BLUE)
    manifest=read_json(ROOT/"data/structure_examples.json")
    records=routes()
    radius=load("process_rules")["min_bend_radius_mm"]
    evidence={}
    for i,(seq,typ) in enumerate(zip(SEQUENCES,ARC_TYPES)):
        ax=axs.flat[i]
        record=manifest[typ]
        rid,part_index=record["route_id"],record["flat_part_index"]
        raw=records[rid]["parts"][part_index]["primitives"]
        units=record["units"]
        assert [u["kind"] for u in units]==seq.split("+")
        i0,i1=units[0]["first"],units[-1]["last"]
        geometry=[from_record(item) for item in raw[i0:i1+1]]
        max_block=0.0
        colors={}
        vectors={}
        last_indices={}
        for u in units:
            j,k=u["first"]-i0,u["last"]-i0
            expected,error=block_geometry(u["kind"],geometry[j:k+1],radius)
            vectors[j]=expected
            last_indices[j]=k
            max_block=max(max_block,error)
            colors.update({m:UNIT_COLORS[u["kind"]] for m in range(j,k+1)})
        assert all(s.center is None or j in colors for j,s in enumerate(geometry))
        a=geometry[0].a
        x=unit(geometry[0].angle)
        y=unit(geometry[0].angle+pi/2)
        rotation=np.column_stack([x,y])
        xyz=[(s.points()-a)@rotation for s in geometry]
        cloud=np.concatenate(xyz)
        center=(cloud.min(axis=0)+cloud.max(axis=0))/2
        for j,p in enumerate(xyz):
            draw(ax,p-center,colors.get(j,GRAY),1.85)
        start,end=-center,xyz[-1][-1]-center
        d=unit(geometry[-1].end_angle-geometry[0].angle)
        arrow(ax,start-(7,0),start,GRAY,lw=.75,scale=6)
        arrow(ax,end,end+7*d,GRAY,lw=.75,scale=6)
        point(ax,start,open=True,size=2.65)
        point(ax,end,open=True,size=2.65)
        for block in units[:-1]:
            point(ax,xyz[block["last"]-i0][-1]-center,open=True,size=2.15)
        limits(ax,(-60,60),(-35,35))
        panel(ax,"abcdefg"[i],seq.replace("+"," + "),y=1.055)
        label(ax,(.99,1.055),f"Route {rid}",size=7.3,ha="right",color=GRAY,
              transform=ax.transAxes,clip_on=False)
        turn=geometry[-1].end_angle-geometry[0].angle
        expected=0 if typ.startswith("6") else np.copysign(pi/2,sin(turn))
        turn_error=check_equal(unit(turn),unit(expected))
        # Compose the closed-form unit displacements and neutral lines independently.
        displacement=np.zeros(2)
        total_turn=0.0
        j=0
        while j<len(geometry):
            if j in vectors:
                u,v,delta=vectors[j]
                j=last_indices[j]+1
            else:
                u,v,delta=geometry[j].length,0.0,0.0
                j+=1
            displacement+=u*unit(total_turn)+v*unit(total_turn+pi/2)
            total_turn+=delta
        position_error=check_equal(displacement,xyz[-1][-1])
        check_equal(unit(total_turn),unit(turn))
        evidence[typ]=dict(check_chain(geometry),route_id=rid,flat_part_index=part_index,
                           sequence=seq,indices=[i0,i1],classifier_units=units,
                           displacement_uv_mm=displacement.tolist(),
                           terminal_direction_residual=turn_error,block_residual_mm=max_block,
                           composition_endpoint_residual_mm=position_error)
    key=axs.flat[-1]
    key.axis("off")
    for ypos,(k,desc) in zip((.72,.49,.26),[("S","双圆弧横移"),("Z","含直线的横移"),("Q","四分之一圆弧")]):
        draw(key,[(.16,ypos),(.33,ypos)],UNIT_COLORS[k],1.85,transform=key.transAxes)
        label(key,(.40,ypos),f"{k}  {desc}",ha="left",transform=key.transAxes)
    note(fig,"各片段保持同一比例。灰实线为单元间的直线，灰箭头为两端切向。",.044)
    return fig,evidence


if __name__ == "__main__":
    standalone(NAME,build)
