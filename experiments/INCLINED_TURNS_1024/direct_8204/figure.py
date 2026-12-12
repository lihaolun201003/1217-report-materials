"""Render one matched turning window from the two exported, audited boards.

python -B figure.py study/A/result --target study/A/target --out route.png
"""
import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'optimize_1024/master'))
from solve import expand

INK='#122D3C'
MUTED='#506778'
TEAL='#027E7D'
AMBER='#D35621'
GRID='#DDE6E9'
COOL='#5D7185'
ARC={'tilted_arc','inclined_arc'}


def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        if path.suffix=='.csv':return list(csv.DictReader(f))
        return {r['route_id']:r for r in json.load(f)['routes']}


def length(span):
    a=span.arc
    return a.radius*a.angle if a.center else math.dist(a.p,a.q)


def tangent(s,end=False):
    a=s.arc
    u,v=np.array(a.p),np.array(a.q)
    t=v-u
    if a.center:
        u,v=u-a.center,v-a.center
        t=np.cross(np.cross(u,v),v if end else u)
    return t/np.linalg.norm(t)


def lifts(spans):
    moving=False
    n=0
    for s in spans:
        if s.lo!=s.hi and not moving:n+=1
        moving=s.lo!=s.hi
    return n


def direction_change(spans):
    degrees=0.
    for s in spans:
        u,v=tangent(s)[:2],tangent(s,True)[:2]
        degrees+=math.degrees(math.atan2(abs(u[0]*v[1]-u[1]*v[0]),u@v))
    return degrees


def checked(folder):
    path=folder/'routes_ramp.json'
    report=json.loads((folder/'validation.json').read_text(encoding='utf-8-sig'))
    if not report['experimental_geometry_pass'] or hashlib.sha256(path.read_bytes()).hexdigest()!=report['board_sha256']:
        raise ValueError(f'Board not verified in {folder}')
    return read(path),report


def choose(folder,target=None,route=None):
    control,base=checked(folder/'control')
    opened,report=checked(target or folder)
    if base['source_sha256']!=report['source_sha256']:
        raise ValueError('Control and selected board must share the same input geometry')
    selected=set(report['selected'])
    catalogue=folder/'catalogue.json'
    bank=None
    if catalogue.is_file():
        manifest=json.loads(catalogue.read_text(encoding='utf-8-sig'))
        if manifest['source_sha256']!=report['source_sha256']:raise ValueError('Wrong candidate set')
        bank={x['id']:x for x in manifest['options']}
    windows=read(folder/'windows.csv')
    options=read(folder/'options.csv')
    def key(row):
        return tuple(int(row[k]) for k in ('route_id','first','last'))
    eligible={key(w):w for w in windows if w['control']=='0' and w['open_turn']=='1'}
    choices=[]
    for o in options:
        oid=int(o['id'])
        if oid not in selected or key(o) not in eligible or float(o['turning_height_um'])<=0:continue
        w=eligible[key(o)]
        rid=key(o)[0]
        if route is not None and route!=rid:continue
        if bank is not None and key(bank[oid])!=key(o):raise ValueError('Option mismatch')
        ref=list(expand(control[rid]))
        for part in opened[rid]['parts']:
            if part['kind'] not in ('through_ramp','skew_turn'):continue
            if bank is not None and bank[oid]['parts']!=[part]:continue
            new=list(expand(dict(route_id=rid,parts=[part])))
            turning=[s for s in new if s.tag[-1] in ARC]
            height=sum(abs(s.arc.q[2]-s.arc.p[2]) for s in turning)*1000
            if not turning or abs(height-float(o['turning_height_um']))>1e-5:continue
            if abs(sum(map(length,new))-float(o['span_length_mm']))>1e-6:continue
            start,end=new[0].arc.p,new[-1].arc.q
            if abs((end[2]-start[2])*1000-int(w['signed_dz_um']))>1e-4:continue
            # Indexing the control by original part number is unsafe after
            # other substitutions. Recover its window from the two 3D poses.
            left=[i for i,s in enumerate(ref) if math.dist(s.arc.p,start)<1e-7
                  and math.dist(tangent(s),tangent(new[0]))<1e-7]
            right=[i for i,s in enumerate(ref) if math.dist(s.arc.q,end)<1e-7
                   and math.dist(tangent(s,True),tangent(new[-1],True))<1e-7]
            if len(left)!=1 or len(right)!=1 or right[0]<left[0]:continue
            old=ref[left[0]:right[0]+1]
            if lifts(old)!=int(w['original_lifts']) or lifts(old)-lifts(new)!=int(o['lifts_saved']):continue
            if abs(sum(map(length,old))-sum(map(length,new))-float(o['length_saved_mm']))>1e-6:continue
            angle=direction_change(turning)
            score=height*angle
            choices.append((score,rid,old,new,turning,angle,height,o))
    if not choices:
        raise ValueError('No selected turn-only option with matching control poses and measured costs')
    return max(choices,key=lambda row:row[0])


def samples(spans):
    # s is the cumulative true length of each 3D curve. Both origins are at
    # the same physical point. Do not rescale to unit progress or a chord.
    ss=[];xyz=[];ranges=[];start=0.
    for s in spans:
        a=s.arc
        ell=length(s)
        t=np.linspace(0.,1.,1+max(12,math.ceil(ell/.04)))
        if a.center:
            x=np.outer(np.cos(t*a.angle),np.subtract(a.p,a.center))
            x+=np.outer(np.sin(t*a.angle)*a.radius,tangent(s))
            x+=np.asarray(a.center)
        else:x=np.asarray(a.p)+np.outer(t,np.subtract(a.q,a.p))
        x[0],x[-1]=a.p,a.q
        if s.tag[-1] in ARC:
            if ranges and abs(ranges[-1][1]-start)<1e-9:ranges[-1][1]=start+ell
            else:ranges.append([start,start+ell])
        ss.append(start+t*ell)
        xyz.append(x)
        start+=ell
    return np.concatenate(ss),np.vstack(xyz),ranges


def style():
    for f in ('msyh.ttc','msyhbd.ttc'):
        p=Path('C:/Windows/Fonts')/f
        if p.exists():fontManager.addfont(str(p))
    names={f.name for f in fontManager.ttflist}
    family=next((f for f in ('Microsoft YaHei','Noto Sans CJK SC','Source Han Sans SC','SimHei') if f in names),None)
    if not family:raise RuntimeError('Install Microsoft YaHei or Noto Sans CJK SC')
    plt.rcParams.update({'font.family':family,'axes.unicode_minus':False,'text.color':INK,
                         'axes.labelcolor':MUTED,'xtick.color':MUTED,'ytick.color':MUTED,
                         'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#B7C7CE',
                         'font.size':12,'axes.labelsize':12,'axes.labelpad':9,'lines.solid_capstyle':'round'})


def draw(folder,out,target=None,route=None):
    _,rid,old,new,turning,angle,height,o=choose(folder,target,route)
    s0,p0,_=samples(old)
    s1,p1,intervals=samples(new)
    rise='上升' if p1[-1,2]>p1[0,2] else '下降'
    drop=abs(p1[-1,2]-p1[0,2])*1000
    style()
    fig=plt.figure(figsize=(15.6,8.6),facecolor='white')
    def text(x,y,msg,size,weight='normal',color=INK,**kw):
        fig.text(x,y,msg,fontsize=size,fontweight=weight,color=color,va='center',**kw)
    def rule(y):
        fig.add_artist(Line2D([.046,.955],[y,y],color=GRID,lw=1.2,transform=fig.transFigure))
    text(.046,.94,f'第 {rid} 路     /     两种方案的起止位置与切向相同',14,'bold',TEAL)
    text(.955,.94,f'局部升降    {lifts(old)} 次   →   {lifts(new)} 次',16,'bold',INK,ha='right')
    text(.044,.845,f'转弯 {angle:.1f}°，同时{rise} {height:.1f} μm',31,'bold')
    text(.955,.845,f'斜弧承担总高差的 {height/drop:.1%}',16,'bold',AMBER,ha='right')
    rule(.778)
    text(.046,.722,'俯视投影',16,'bold')
    text(.152,.722,'转角按水平投影的切向变化计算',11,color=MUTED)
    text(.454,.722,'沿线高度',16,'bold')
    label_new='目标方案' if target is not None else '允许弯中升降'
    for x,label,c,ls in ((.615,'仅直段升降',COOL,'--'),(.758,label_new,TEAL,'-'),(.905,'斜弧',AMBER,'-')):
        fig.add_artist(Line2D([x-.031,x-.008],[.722,.722],lw=3,color=c,ls=ls,transform=fig.transFigure))
        text(x,.722,label,12,color=c,weight='bold')
    top=fig.add_axes([.092,.24,.282,.416])
    elev=fig.add_axes([.502,.24,.445,.416])
    for ax in (top,elev):
        ax.grid(True,linewidth=.8,color=GRID)
        ax.set_axisbelow(True)
        ax.tick_params(length=0,pad=7,labelsize=11)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(5))
    top.set_aspect('equal',adjustable='datalim')
    top.set_xlabel('X  (mm)')
    top.set_ylabel('Y  (mm)')
    elev.set_xlabel('距起点的三维弧长  (mm)')
    elev.set_ylabel('高度 Z  (μm)')
    elev.set_xlim(-.022*max(s0[-1],s1[-1]),1.028*max(s0[-1],s1[-1]))
    elev.margins(y=.18)
    top.margins(.15)
    for a,b in intervals:
        elev.axvspan(a,b,facecolor='#FFF0E6',zorder=-2)
        for x in (a,b):elev.axvline(x,color='#DEB69E',lw=1,zorder=-1)
    for ax,x0,y0,x1,y1 in [(top,p0[:,0],p0[:,1],p1[:,0],p1[:,1]),(elev,s0,p0[:,2]*1000,s1,p1[:,2]*1000)]:
        ax.plot(x1,y1,color=TEAL,lw=4.2,zorder=3)
        for a,b in intervals:
            f=(s1>=a-1e-9)&(s1<=b+1e-9)
            ax.plot(x1[f],y1[f],color=AMBER,lw=5.1,zorder=4)
            ax.scatter(x1[f][[0,-1]],y1[f][[0,-1]],s=68,color=AMBER,edgecolors='white',lw=1.5,zorder=8)
        ax.plot(x0,y0,color=COOL,lw=2.1,ls=(0,(4,3.2)),zorder=5)
        ax.scatter(x1[[0,-1]],y1[[0,-1]],s=83,color=INK,edgecolors='white',linewidths=1.6,zorder=7)
    for n,label in [(0,'起点'),(-1,'终点')]:
        dy=17 if p1[n,1]>(p1[0,1]+p1[-1,1])/2 else -17
        top.annotate(label,p1[n,:2],xytext=(0,dy),textcoords='offset points',fontsize=11,
                     weight='bold',va='center',ha='center',bbox=dict(fc='white',ec='none',pad=.4))
    rule(.128)
    text(.046,.081,f'总高差  {drop:.0f} μm',14,'bold')
    text(.224,.081,f'斜弧长  {sum(map(length,turning)):.2f} mm',14,'bold',AMBER)
    text(.432,.081,f'路段全长  {s0[-1]:.3f}  →  {s1[-1]:.3f} mm',14,'bold')
    baseline=json.loads((folder/'control/validation.json').read_text(encoding='utf-8-sig'))
    selected=json.loads(((target or folder)/'validation.json').read_text(encoding='utf-8-sig'))
    text(.955,.081,f"全板升降  {baseline['lifts']}  →  {selected['lifts']} 次",14,'bold',TEAL,ha='right')
    out.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(out,dpi=180)
    plt.close(fig)
    print(f'{out}: route={rid}, option={o["id"]}, XY turn={angle:.5f}deg, arc Z={height:.4f}um, total Z={drop:.4f}um')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('folder',type=Path)
    cli.add_argument('--out',type=Path)
    cli.add_argument('--target',type=Path,help='Validated budget-constrained board directory')
    cli.add_argument('--route',type=int,help='Restrict selection to this route ID')
    args=cli.parse_args()
    draw(args.folder,args.out or (args.target or args.folder)/'figure.png',args.target,args.route)
