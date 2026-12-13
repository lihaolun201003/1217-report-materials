"""Constructive tolerance stress. Every plotted site is a stored matched pair."""
from figstyle import *
D=ROB/'registration'/'local'
def render():
    q=cread(D/'summary.csv')
    rows=[a for a in cread(D/'Z1778_disjoint.csv') if float(a['support_mm'])==2.]
    x=[float(r['x_mm']) for r in rows];y=[float(r['y_mm']) for r in rows]
    levels=np.rint(1+(np.array([float(r['z_lo_mm']) for r in rows])+.325)/.05)
    assert levels.min()>=1 and levels.max()<=19 and len(rows)==428
    for r in rows:assert abs(float(r['z_lo_mm'])-float(r['z_hi_mm'])+.05)<1.e-10
    fig=head(29,'制造余量','端口固定时，局部高度偏差仍可使层间距低于限值',
        '1778 次方案  ·  每条受扰路线只改变一处直段，端口及两端切向保持不变。所选的 428 对路线互不重用，可同时施加偏差。',size=(13.1,7.25))
    A=fig.add_axes([.095,.265,.228,.403])
    B=fig.add_axes([.391,.255,.238,.423])
    C=fig.add_axes([.703,.265,.231,.403])
    for ax,t,cap in [(A,'A   单条直段的高度误差','上下两条波导各向对方偏移 0.25 µm'),
              (B,'B   同时受扰的 428 个位置','标记位于不同层直段的投影交点'),
              (C,'C   偏差延伸长度的影响','每个长度单独选取不重复的路线对')]:
        label(ax,t,y=1.195)
        ax.text(0,1.072,cap,ha='left',fontsize=9.3,color=SUB,transform=ax.transAxes)
    s=np.linspace(-1.35,1.35,541)
    h=np.where(abs(s)<1.,np.cos(.5*np.pi*s)**4,0.)*.25
    A.axhline(0,color=MUTED,lw=.7)
    A.axvspan(-1,1,facecolor=PALE,zorder=-3)
    for sign,col,name in [(1,TEAL,'下层'),(-1,ORANGE,'上层')]:
        A.plot(s,sign*h,color=col,lw=2.1)
        A.scatter([0],[sign*.25],color=col,s=26,zorder=5,edgecolor='white',lw=.7)
        A.text(-1.21,sign*.208,name,fontsize=9.6,color=col,va='center',weight='bold')
    A.set(xlim=(-1.36,1.36),ylim=(-.318,.318),xticks=[-1,-.5,0,.5,1],yticks=[-.25,-.125,0,.125,.25],xlabel='相对各自偏差中心的弧长 / mm',ylabel='相对各自设计高度 / µm')
    A.yaxis.set_major_formatter(FuncFormatter(lambda a,_:f'{a:g}'))
    A.text(.44,.089,'最小半径\n405 mm',color=INK,fontsize=9.5,ha='left',linespacing=1.3)
    A.text(.44,-.176,'中心间距\n49.5 µm',color=INK,fontsize=9.5,ha='left',linespacing=1.3)
    sc=B.scatter(x,y,c=levels,cmap=mpl.colormaps['viridis'],s=13.,vmin=1,vmax=19,edgecolor='white',lw=.21,alpha=.95)
    B.set(xlim=(0,150),ylim=(0,150),xticks=[0,50,100,150],yticks=[0,50,100,150],xlabel='板面 X / mm',ylabel='板面 Y / mm',aspect='equal')
    B.spines[['top','right']].set_visible(True)
    cb=fig.colorbar(sc,cax=fig.add_axes([.404,.134,.095,.009]),orientation='horizontal',ticks=[1,10,19])
    cb.ax.tick_params(labelsize=8.0,pad=1,length=2)
    cb.outline.set_visible(False)
    fig.text(.509,.137,'下层序号（由低到高）',va='center',color=MUTED,fontsize=8.5)
    export=[]
    for tag,col,marker in [('Z1778',BLUE,'o'),('Z2177',ORANGE,'s')]:
        g=[r for r in q if r['tag']==tag and float(r['bump_um'])==.25]
        W=[float(r['support_mm']) for r in g];N=[int(r['simultaneous_shortfalls_at_least']) for r in g]
        C.plot(W,N,lw=1.5,marker=marker,ms=5.2,color=col,markeredgecolor='white',markeredgewidth=.65,label=lab(tag)+' 次')
        C.text(23,N[-1],str(N[-1]),ha='left',va='center',color=col,fontsize=9.2,weight='bold')
        export.extend(dict(panel='C',**r) for r in g)
    C.set_xscale('log')
    C.set(xlim=(1,32),ylim=(298,452),xticks=W,yticks=[300,330,360,390,420,450],xlabel='一处偏差的延伸长度 / mm',ylabel='已构造的同时违规对数')
    C.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    C.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
    C.legend(loc='lower left',fontsize=9.2)
    export.extend(dict(panel='B',**r) for r in rows)
    export.extend(dict(panel='A',s_mm=t,upper_error_um=-v,lower_error_um=v) for t,v in zip(s,h))
    save(fig,'29_local_tolerance','假设局部误差呈正弦四次方。每个标记均可回查两条路线、基元和交点坐标。违规对数给出一种可实现的下限，不能换算成良率或失效概率。',export)
if __name__=='__main__':render()

