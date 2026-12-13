"""Figures 01-03. Analytic arc parametrisation sampled for rendering only."""
from figstyle import *
from spatial import G
from scipy.spatial.transform import Rotation
centers=jread(G/'centerlines.json')
pair=next(r for r in cread(G/'matched_endpoints.csv') if r['route_id']=='637')
D=pair['control_id']; E=pair['new_id']; F='0693711f4af8acc4113c'
def path(key):
    rec=centers[key];st=rec['stats']
    u=np.subtract(st['end_mm'][:2],st['start_mm'][:2]);u=u/np.linalg.norm(u)
    perp=np.array([-u[1],u[0]])
    t0=np.array(st['t_in'][:2]);ort=np.array([-t0[1],t0[0]])
    parts=[];rows=[]
    for j,a in enumerate(rec['analytic']):
        n=int(max(21,math.ceil((a['s1_mm']-a['s0_mm'])*22)))
        s=np.linspace(a['s0_mm'],a['s1_mm'],n)
        p=np.array(a['p']);t=np.array(a['t'])
        if a['normal'] is None:
            xyz=p+np.outer(s-s[0],t);tan=np.tile(t,(n,1))
        else:
            mat=Rotation.from_rotvec(np.outer((s-s[0])/a['radius_mm'],a['normal']))
            xyz=mat.apply(p-np.array(a['center']))+a['center'];tan=mat.apply(t)
        assert math.dist(xyz[-1],a['q'])<1e-8
        xy=xyz[:,:2]-st['start_mm'][:2]
        slope=tan[:,2]/np.linalg.norm(tan[:,:2],axis=1)*100
        heading=-np.degrees(np.arctan2(tan[:,:2]@ort,tan[:,:2]@t0))
        group=dict(j=j,s=s,kind=a['kind'],x=xy@u,y=xy@perp,z=1000*xyz[:,2],angle=heading,slope=slope,
            kx=a['kx_mm_inv'],ky=a['ky_mm_inv'])
        parts.append(group)
        for i in range(n):
            rows.append(dict(id=key,i=j,kind=a['kind'],s_mm=s[i],x_mm=xyz[i,0],y_mm=xyz[i,1],z_um=xyz[i,2]*1000,
                chord_mm=group['x'][i],lateral_mm=group['y'][i],gradient_pct=slope[i],clockwise_deg=heading[i],
                kx_invmm=group['kx'],ky_invmm=group['ky']))
    return parts,rows
def view(ax,data,scale,phi,colors):
    th=.68
    def project(x,y,h):
        return (x*math.cos(phi)-y*math.sin(phi),
            (y*math.cos(phi)+x*math.sin(phi))*math.sin(th)+h*math.cos(th))
    z0=min(p['z'].min() for p in data)-1500/scale
    X=data[-1]['x'][-1]
    xlim=[-1.,X+1.];ylim=[-1.5,max(v['y'].max() for v in data)+1.5]
    def line(x,y,h,**kw):ax.plot(*np.broadcast_arrays(*project(x,y,h)),**kw)
    pts=[project(x,y,0) for x,y in [(xlim[0],ylim[0]),(xlim[1],ylim[0]),(xlim[1],ylim[1]),(xlim[0],ylim[1])]]
    ax.add_collection(PolyCollection([pts],facecolor=PALE,edgecolor=LITE,lw=.85,zorder=0))
    for x in np.arange(0,X+.3,5.):
        line(x,np.array(ylim),0,c=LITE,lw=.75)
        x0,y0=project(x,ylim[0],0)
        ax.text(x0,y0-.55,str(int(x)),va='top',ha='center',color=MUTED,fontsize=8.4)
    for y in np.arange(0,ylim[1],2):
        line(np.array(xlim),y,0,c=LITE,lw=.75)
    for p,c in zip(data,colors):
        x=p['x'];y=p['y'];z=(p['z']-z0)*.001*scale
        line(x,y,0,color='#879BA7',lw=1.6,ls=(0,(3,2)),zorder=1)
        base=np.column_stack(project(x,y,0));top=np.column_stack(project(x,y,z))
        quads=[np.vstack([base,top[::-1]])]
        ax.add_collection(PolyCollection(quads,facecolor=c,alpha=.085,edgecolors='none',antialiaseds=False,zorder=2))
        line(x,y,z,color=c,lw=4.1,zorder=4)
    for i,p in enumerate(data+[data[-1]]):
        k=-1 if i==len(data) else 0
        x=p['x'][k];y=p['y'][k];z=(p['z'][k]-z0)*.001*scale
        line(x,y,np.array([0,z]),color=SUB,lw=.85,ls=(0,(3,2)),zorder=3)
        a,b=project(x,y,z);ax.plot(a,b,'o',mec=INK,mfc='white',mew=1.15,ms=6.2 if k==-1 or i==0 else 4.3,zorder=5)
        if i in (0,len(data)):
            offset=(0,20 if phi>0 else 11) if i==0 else ((0,15) if phi>0 else (17,28))
            halo(ax.annotate(('入口' if i==0 else '出口')+f"  {p['z'][k]:.0f} μm",(a,b),xytext=offset,
                    textcoords='offset points',ha='left' if phi<0 and i>0 else 'center',color=INK,fontsize=9.8,weight='bold',va='bottom'))
    ax.autoscale_view();ax.set_aspect('equal','datalim');ax.margins(x=.105,y=.175);plain(ax)
def shape(cls):
    skew=cls=='E';key=E if skew else F
    parts,rows=path(key);st=centers[key]['stats']
    ident=1 if skew else 2
    colors=[INK,TEAL,ORANGE,INK] if skew else [BLUE,BLUE,TEAL,ORANGE,TEAL,BLUE,BLUE]
    title='第 637 路在两段倾斜圆弧内升高 450 μm' if skew else '第 741 路沿长坡连续下降 150 μm'
    desc=('2177 次方案    ·    倾斜双圆弧 E' if skew else '1778 次方案    ·    穿弯长坡 F')
    desc+=f"    /    弧长 {st['length_mm']:.3f} mm    /    水平转向 {st['theta_xy_abs_deg']:.2f}°    /    最大坡度 {100*st['max_abs_slope']:.2f}%"
    fig=head(ident,'空间几何',title,desc)
    fig.text(.047,.737,'a    空间中心线与水平投影',size=11.8,weight='bold')
    ax=fig.add_axes([.040,.209,.490,.497])
    scale,phi=(20,.29) if skew else (60,-.29)
    view(ax,parts,scale,phi,colors)
    legend=[('水平直段',INK),('第 1 圆弧',TEAL),('第 2 圆弧',ORANGE)] if skew else [('端部圆弧',BLUE),('坡直段',TEAL),('倾斜转弯',ORANGE)]
    fig.legend(handles=[Line2D([],[],lw=3,c=c,label=s) for s,c in legend],loc='center',bbox_to_anchor=(.288,.160),ncol=3,columnspacing=1.6)
    for a,y,field,name,yticks in [(0,.509,'z','b    板内高度  /  μm',[75,225,375,525] if skew else [375,425,475,525]),
             (1,.183,'angle','c    累计顺时针转向  /  °',[0,15,30,45,60])]:
        ax=fig.add_axes([.59,y,.36,.183])
        label(ax,name,y=1.12)
        for p,c in zip(parts,colors):
            if p['kind'] in ('inclined_arc','tilted_arc'):
                ax.axvspan(p['s'][0],p['s'][-1],fc=c,alpha=.073,lw=0,zorder=0)
            ax.plot(p['s'],p[field],c=c,lw=2.6)
        ax.set_xlim(0,36 if skew else 32)
        ax.set_xticks(np.arange(0,36 if skew else 31,5));ax.set_yticks(yticks)
        if a:ax.set_xlabel('沿中心线的弧长  /  mm',labelpad=5)
        else:
            ax.tick_params(labelbottom=False)
            if skew:
                ax.annotate('圆弧交接点  300 μm',(parts[1]['s'][-1],300),xytext=(5,373),textcoords='data',
                   arrowprops=dict(arrowstyle='-',color=MUTED),fontsize=9.5,color=INK)
            else:
                halo(ax.text(9.8,495,f"转弯段下降 {st['turn_rise_um']:.2f} μm",color=ORANGE,fontsize=9.7,ha='center'))
    suffix='每段倾斜圆弧升高 225 μm，半径均为 15 mm。' if skew else '浅色区域标出发生水平转向的弧长范围。'
    save(fig,'01_skew_turn' if skew else '02_through_ramp',
        f'空间图将高度放大 {scale} 倍，虚线为水平投影，底面刻度沿首末点投影连线，单位为 mm。'+suffix,rows)
def contrast():
    fig=head(3,'同端点替换','第 637 路的两种走法如何分配升高量',
        '2188 次直段对照与 2177 次弯中升降共用起止位置和切向，累计升高均为 450 μm。')
    d,rd=path(D);e,re=path(E)
    for k,(field,y,title) in enumerate([('z',.493,'a    高度  /  μm'),('slope',.177,'b    纵向坡度  /  %')]):
        ax=fig.add_axes([.088,y,.535,.20]);label(ax,title,y=1.09)
        for seq,c,ls in [(d,ORANGE,'--'),(e,TEAL,'-')]:
            ax.plot(np.concatenate([p['s'] for p in seq]),np.concatenate([p[field] for p in seq]),lw=2.4,c=c,ls=ls)
        ax.axvspan(e[1]['s'][0],e[-2]['s'][-1],fc=TEAL,alpha=.065,lw=0,zorder=0)
        ax.set_xlim(0,35.4);ax.set_xticks(range(0,36,5))
        if k:ax.set_xlabel('各自沿程弧长  /  mm',labelpad=5);ax.set_yticks([0,5,10,15])
        else:
            ax.set_yticks([75,175,300,425,525]);ax.tick_params(labelbottom=False)
            halo(ax.text(9,458,'先升高 350 μm',fontsize=9.8,color=ORANGE,ha='center'))
            halo(ax.text(31,308,'再升高 100 μm',fontsize=9.4,color=ORANGE,ha='center'))
    fig.legend(handles=[Line2D([],[],c=ORANGE,ls='--',label='D  传统分段',lw=2.4),Line2D([],[],c=TEAL,label='E  倾斜双圆弧',lw=2.4)],
        loc='center right',bbox_to_anchor=(.632,.737),ncol=2)
    ax=fig.add_axes([.678,.15,.274,.60]);plain(ax)
    rows=[('三维弧长  /  mm','length_mm','%.3f'),('最大坡度  /  %','max_abs_slope','%.2f'),
       ('圆弧数量','n_arcs','%.0f'),('直线数量','n_lines','%.0f'),('转弯内升高  /  μm','turn_rise_um','%.0f')]
    for j,(a,b,c) in enumerate(rows):
        yt=.72-.145*j
        ax.text(0,yt,a,transform=ax.transAxes,color=MUTED,va='center')
        ax.plot([0,1],[yt-.07]*2,transform=ax.transAxes,c=GRID,lw=.9)
        for k,(x,cl) in enumerate([(D,ORANGE),(E,TEAL)]):
            val=centers[x]['stats'][b]*(100 if b=='max_abs_slope' else 1)
            if not j:ax.text(.73+.27*k,.875,['D','E'][k],transform=ax.transAxes,ha='right',va='center',color=cl,weight='bold',fontsize=11.6)
            ax.text(.73+.27*k,yt,c%val,transform=ax.transAxes,ha='right',va='center',color=cl,weight='bold')
    label(ax,'c    几何量对照',y=.976)
    save(fig,'03_matched_pair','浅色区域为 E 的两段倾斜圆弧。坡度按垂直位移与水平投影弧长之比计算。此处仅比较被替换的局部结构。',rd+re)
if __name__=='__main__':
    for k in ['E','F']:shape(k)
    contrast()

