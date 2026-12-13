"""Actual geometry, three-guide controls and the curvature experiment."""
from figstyle import *
from event_positions import read_positions,HERE
from event_trace import D,BOARDS,SCOPES
from matplotlib.patches import Polygon
from matplotlib.ticker import ScalarFormatter
OO=HERE/'clusters'
def arc(x,y,phi,k,t,n=0.):
    a=t*k;h=a+phi
    d=t*np.sinc(a/(2*math.pi))
    return np.column_stack([x+np.cos(phi+a*.5)*d-n*np.sin(h),y+np.sin(phi+a*.5)*d+n*np.cos(h)])
def physical(ax):
    rows=[r for r in read_positions() if r['board']=='G7' and r['event'] in ('329','328','393')]
    def hit(i,n):
        return next(r for r in rows if r['event']==str(i) and r['source']==str(n))
    def step(i,j,n):
        return 1000*(float(hit(j,n)['primary_station_mm'])-float(hit(i,n)['primary_station_mm']))
    u=hit(329,72);v=hit(328,72)
    def geom(n,r,t):
        k=float(r['k1_before'])*.001
        if n==72:return (0.,0.,0.,k)
        assert int(r['alignment'])==1
        pt=arc(0.,0.,0.,k,t)[0]
        return (*pt,k*t+math.radians(float(r['folded_deg'])),float(r['k2_before'])*.001)
    d=step(329,328,72)
    g={72:geom(72,u,0.),106:geom(106,u,0.),101:geom(101,v,d)}
    edge=arc(*g[106],step(329,393,106))[0]
    test=arc(*g[101],step(328,393,101))[0]
    assert np.linalg.norm(edge-test)<1e-5
    colors={72:BLUE,106:ORANGE,101:TEAL}
    source=[]
    ax.set_aspect('equal');ax.set_xlim(-25,50);ax.set_ylim(-24,46);ax.set_axisbelow(True)
    ax.set_xticks([-20,0,20,40]);ax.set_yticks([-20,0,20,40])
    ax.set_xlabel('局部纵向 / μm');ax.set_ylabel('局部横向 / μm')
    t=np.linspace(-85,85,341)
    for rid,z in g.items():
        a=arc(*z,t);P=np.vstack([arc(*z,t,-3.5),arc(*z,t[::-1],3.5)])
        ax.add_patch(Polygon(P,closed=True,lw=0,facecolor=colors[rid],alpha=.24,zorder=1))
        ax.plot(*a.T,c=colors[rid],lw=1.6,zorder=2)
        for k,(x,y) in zip(t,a):source.append(dict(layer='geometry',board='G7',route=rid,arc_um=k,x_um=x,y_um=y,width_um=7))
    for rid,x,y in [(72,40,5.8),(101,-10,39),(106,27,39)]:
        halo(ax.text(x,y,'#'+str(rid),weight='bold',color=colors[rid],ha='center',fontsize=11))
    for name,q,dx,dy in [('329',(0,0),-9.,4.3),('328',g[101][:2],2.,-6.8),('393',edge,.5,5.5)]:
        ax.scatter(*q,s=37,c=INK,edgecolors='white',lw=.9,zorder=4)
        halo(ax.text(q[0]+dx,q[1]+dy,name,fontsize=9.3,ha='center',color=SUB))
    ax.annotate('',xy=(d,-12),xytext=(0,-12),arrowprops=dict(arrowstyle='<->',color=MUTED,lw=1.05))
    ax.vlines([0,d],-14,-1,color=MUTED,linestyle='dotted',lw=.9)
    halo(ax.text(.5*d,-17.8,f'{d:.2f} μm',color=INK,ha='center',fontsize=10.3,weight='bold'))
    return source
def preview_data():
    rows=cread(OO/'summary.csv')
    control=[r for r in rows if r['scope']=='fund']
    for p in sorted((S/'junction4/neighbor_tail').glob('M_*.json')):
        v=jread(p)['result']
        if v['board']=='G4' and v['source']=='117' and v['first']=='72':continue
        control.append(dict(board=v['board'],source=v['source'],first=v['first'],second=v['second'],adopted_db=v['fund_nonadditive_db'],finest='M',
                          signed_min_db=v['fund_nonadditive_db'],signed_max_db=v['fund_nonadditive_db'],separation_um=v['separation_um']))
    return control
def clusters(preview=False):
    q=preview_data() if preview else [r for r in cread(OO/'summary.csv') if r['scope']=='fund']
    if not preview:assert len(q)==181
    y=np.array([float(r['adopted_db']) for r in q])
    n=sum(abs(y)>.005)
    fig=head(27,'相邻交叉  /  联合传播','连续两个交叉的基模损耗可以高于或低于逐项之和',
        f'同一主臂、同一输入输出端口的四次传播。抽查 {len(q)} 对相邻交叉，{n} 对的联合损耗与相加结果相差超过 0.005 dB。')
    a=fig.add_axes([.084,.217,.297,.495]);data=physical(a)
    label(a,'A   G7 局部实形与交点编号',y=1.064)
    b=fig.add_axes([.465,.217,.482,.495])
    label(b,'B   同一条路径上的联合损耗减去两次独立损耗',y=1.064)
    b.set_xscale('log');b.set_xlim(17,2240)
    b.set_xticks([20,50,100,200,500,1000,2000],['20','50','100','200','500','1,000','2,000'])
    b.set_xlabel('相邻交点沿主臂的弧长间隔 / μm')
    b.set_ylabel('基模损耗差 / dB')
    b.axhspan(-.005,.005,color=PALE,lw=0,zorder=0)
    b.axhline(0,c=MUTED,lw=.85)
    for t in (-.005,.005):b.axhline(t,c=SUB,ls=(0,(4,3)),lw=.75,zorder=1)
    pos=[]
    for t in ['M','F','U']:
        for r in q:
            if r['finest']!=t:continue
            x=float(r['separation_um']);z=float(r['adopted_db'])
            lo,hi=[float(r[v]) for v in ['signed_min_db','signed_max_db']]
            pos.extend([lo,hi]);c=TEAL if z<-.005 else ORANGE if z>.005 else BLUE
            if lo!=hi:b.vlines(x,lo,hi,color=c,lw=1.25)
            b.scatter(x,z,c=c,s={'M':14,'F':25,'U':38}[t],alpha=.76 if t=='M' else .97,
                      marker={'M':'o','F':'s','U':'D'}[t],lw=.45,edgecolors='white',zorder=3)
            data.append(dict(layer='comparison',**r))
            name=r['board'],int(r['source'])
            specs={('G7',101):('G7 三个方向',33.,.0205),('variable_radius',744):('可变半径 #744',142.,-.0235),
                   ('G4',417):('G4 #417',175.,.029),
                   ('variable_radius',699):('可变半径 #699',578.,.0262),
                   ('G4',699):('G4 #699',1440.,-.0415),('G4',432):('G4、G5 #432',331.,-.047)}
            if name in specs:
                title,tx,ty=specs[name]
                b.annotate(title,xy=(x,z),xytext=(tx,ty),color=c,ha='center',weight='bold',fontsize=9.25,
                           arrowprops=dict(arrowstyle='-',color=c,lw=.9),zorder=4)
    b.set_ylim(min(-.028,min(pos)-.004),max(.034,max(pos)+.004))
    artists=[Line2D([],[],ls='',marker=v,color=SUB,ms=5.0,label=k) for k,v in [('M','o'),('F','s'),('U','D')]]
    b.legend(handles=artists,loc='upper left',ncol=3,handlelength=.7,columnspacing=.8,handletextpad=.35)
    footer='点形为采用的最细网格，竖线为已有网格与端口对照范围。蓝点在 ±0.005 dB 内。独立单向标量抽样，未测组合保留未知。'
    if preview:
        note(fig,footer);fig.savefig(S/'previews/27_adjacent.png',dpi=91);plt.close(fig)
    else:save(fig,'27_adjacent',footer,data)
if __name__=='__main__':clusters('--layout' in sys.argv)

