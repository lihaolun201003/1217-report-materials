"""Frozen local through-charge comparison and actual curvature sensitivity."""
from figstyle import *
from event_trace import BUCKETS,D
P=D/'curvature_panel'
def angle():
    nodes=cread(D/'file_mode/node_validation.csv')
    groups=cread(D/'event_groups.csv')
    v=sorted([r for r in groups if r['board']=='variable_radius' and r['dimension']=='bin'],key=lambda r:BUCKETS.index(r['level']))
    totals=[r for r in groups if r['dimension']=='total']
    f=lambda k:np.array([float(r[k]) for r in v])
    N=f('physical_events');y=f('fund_share')
    assert len(nodes)==150 and N.sum()==1266 and abs(y.sum()-1)<1e-10
    fig=head(26,'同层交叉    /    直通端',
      f'可变半径方案中，{sum(N[:2]):.0f} 个浅角交叉贡献了 {sum(y[:2]):.1%} 的基模交叉损耗',
      '按两条入射路线分别计费。角度取两条切线所成的锐角或直角，浅角指 5° 至 20°。')
    ax=fig.add_axes([.108,.213,.368,.473]);label(ax,'A    直线交叉的局部附加损耗',-.155,1.09)
    for s,title,c,m in [('fund','基模',DEEP,'o'),('guided','三导模',ORANGE,'s')]:
        a=[r for r in nodes if r['scope']==s];t=np.array([float(r['angle_deg']) for r in a])
        val=np.array([float(r['through_db']) for r in a])
        ax.plot(t,val,color=c,lw=1.9 if s=='fund' else 1.25,marker=m,ls='-' if s=='fund' else '--',
             mfc='white' if s=='guided' else c,mew=.8,ms=3.6 if s=='fund' else 2.8,label=title)
        if s=='fund':
            ax.text(5.1,val[0]*1.12,f'{val[0]:.3f}',ha='left',va='bottom',color=c,fontsize=9.5)
            ax.annotate(f'{val[-1]:.4f}',xy=(90,val[-1]),xytext=(65,.021),
                   ha='center',color=INK,fontsize=9.5,arrowprops=dict(arrowstyle='-',lw=.8,color=MUTED))
    ax.set(xscale='log',yscale='log',xlim=(4.65,98),ylim=(.0085,.82),xlabel='局部交叉角 (°)',ylabel='直通端附加损耗 (dB)')
    ax.axvspan(4.65,20,color=TEAL,alpha=.055,zorder=-2)
    for axis,where in [(ax.xaxis,[5,7.5,10,15,20,30,45,60,90]),(ax.yaxis,[.01,.02,.05,.1,.2,.5])]:
        axis.set_major_locator(FixedLocator(where));axis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}'))
        axis.set_minor_locator(mpl.ticker.NullLocator())
    ax.legend(loc='upper right',ncol=1)
    ax.text(.043,.055,'75 个 BeamPROP 角度节点',transform=ax.transAxes,color=TEAL,fontsize=9.2)
    bx=fig.add_axes([.622,.52,.327,.154]);label(bx,'B    可变半径方案的事件数与损耗占比',-.265,1.34)
    colors=[DEEP,TEAL,GOLD,'#C2D3DF']
    for yi,values in zip([1.,0.],[N/N.sum(),y]):
        l=0.
        for j,(color,p) in enumerate(zip(colors,values)):
            bx.barh(yi,p,left=l,color=color,edgecolor='white',height=.56,lw=.8)
            if p>.09:
                bx.text(l+p/2,yi,f'{p:.1%}',ha='center',va='center',fontsize=9.4,weight='bold',color='white' if j<3 else INK)
            l+=p
        pct=sum(values[:2])
        if yi:
            bx.text(pct*.5,yi+.48,f'{pct:.1%}',ha='center',va='center',color=DEEP,fontsize=9.5,weight='bold')
            bx.plot([.0,0,pct,pct],[yi+.28,yi+.37,yi+.37,yi+.28],lw=1,c=DEEP)
    bx.set(xlim=(0,1.),ylim=(-.39,1.73));bx.set_yticks([1,0],['交叉数量','基模损耗'])
    bx.tick_params(length=0,pad=6);bx.set_xticks([]);bx.spines[['left','bottom']].set_visible(False);bx.grid(False)
    labels=['[5°, 10°]','(10°, 20°]','(20°, 40°)','[40°, 90°]']
    for q,t,c in zip([.541,.634,.733,.852],labels,colors):
        fig.add_artist(Rectangle((q,.463),.009,.015,transform=fig.transFigure,facecolor=c,edgecolor='none'))
        fig.text(q+.014,.471,t,color=MUTED,fontsize=9.,va='center')
    cx=fig.add_axes([.536,.179,.414,.2]);plain(cx);label(cx,'C    每路平均交叉损耗',0,1.105)
    for x,t in zip([.0,.321,.665,.989],['方案','交叉次数','基模 (dB)','三导模 (dB)']):
        cx.text(x,.89,t,va='center',ha='right' if x else 'left',color=MUTED,fontsize=9.4,transform=cx.transAxes)
    for j,r in enumerate(totals):
        ypos=.72-.18*j;c=TEAL if r['board']=='variable_radius' else INK
        cx.plot([0,1],[ypos+.09]*2,lw=.65,color=GRID,transform=cx.transAxes)
        for x,t in zip([.0,.321,.665,.989],[lab(r['board']),f"{int(r['physical_events']):,}",
                f"{float(r['fund_db_per_channel']):.4f}",f"{float(r['guided_db_per_channel']):.4f}"]):
            cx.text(x,ypos,t,va='center',ha='right' if x else 'left',color=c,fontsize=9.8,weight='bold' if c==TEAL else 'normal',transform=cx.transAxes)
    save(fig,'26_crossing_angle','局部直通端采用三维标量 BeamPROP 与同长度直波导参考。离散点间在 dB 域线性插值。曲率、相邻交叉和入射模式历史另作压力检验。',
           [dict(record='node',**r) for r in nodes]+[dict(record='group',**r) for r in groups])
if __name__=='__main__':angle()
