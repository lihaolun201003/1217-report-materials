"""Conditional pair comparison, including the empty-receiver reference."""
from figstyle import *
from branch_audit import OUT,db
from collections import defaultdict
import argparse
NAME='25_departure_boundary'
COLOR={'BC_STBC':BLUE,'CAP21':TEAL,'BC_FTBC':GOLD,'BC_PML':PURPLE,'edgePML40':ORANGE,'edgePML80':RED}
CODES=['BC_STBC','BC_FTBC','BC_PML','edgePML40','edgePML80','CAP21']
SIDE=['简单 TBC','完整 TBC','默认 PML','单侧 40 点','单侧 80 点','扩窗 21 μm']
def extract(strict=True):
    series=defaultdict(dict)
    merged=cread(OUT/'boundary.csv')
    for r in merged:
        if r['tier']!='C' or float(r['length_um'])!=6000.:continue
        t,k=r['board'],r['bc']
        if k not in CODES:continue
        x,y=[np.load(OUT/t/(r[n]+'.npz')) for n in ['on_key','off_key']]
        assert np.array_equal(x['dz'],y['dz']) or (len(x['dz'])>=601 and len(y['dz'])>=601)
        # The exported records include an extra true extremum on each trace.
        s,ix,iy=np.intersect1d(x['dz'],y['dz'],return_indices=True)
        assert len(s)>=601
        series[t][k]=(s*.001,db(x['relative_power'][ix]),db(y['relative_power'][iy]))
    for r in cread(OUT/'independent/results.csv'):
        if r['tier']!='C' or (float(r['stretch']),float(r['ds']),float(r['damping']))!=(21.,1.,.12):continue
        a,b=[np.load(OUT/'independent'/(r[k]+'.npz')) for k in ['key','blank_key']]
        assert np.array_equal(a['time_um'],b['time_um'])
        series[r['board']]['CAP21']=(.001*a['time_um'],db(a['three']),db(b['three']))
    for t in ['Z2177','Z1778']:
        assert {'BC_STBC','CAP21'}<=series[t].keys()
        if strict:assert set(CODES)-series[t].keys()==({'edgePML80'} if t=='Z1778' else set())
    return series
def compare(strict=True):
    groups=extract(strict)
    fig=head(25,'微弱信号  /  离窗效应','发射波导离开计算窗后，空白对照也出现脉冲',
        '使用 BeamPROP 在并行段末端输出的完整复场续算 6 mm，改变计算边界。接收点保留同一组三模监视器，虚线移除了接收波导。',size=(12.75,7.72))
    records=[]
    for n,tag in enumerate(['Z2177','Z1778']):
        y0=[.482,.151][n];height=.225
        ax=fig.add_axes([.092,y0,.461,height])
        title='A    2177 次方案    367 → 196' if n==0 else 'B    1778 次方案    323 → 197'
        label(ax,title,y=1.055)
        ax.set_xlim(0,6);ax.set_xticks(np.arange(7))
        ax.set_ylim(-146,-29);ax.set_yticks([-140,-120,-100,-80,-60,-40])
        ax.set_ylabel('三模功率 / dB')
        if n:ax.set_xlabel('自交接面起算的弧长 / mm')
        for k in ('BC_STBC','CAP21'):
            s,a,b=groups[tag][k]
            ax.plot(s,a,color=COLOR[k],lw=1.8,zorder=3)
            ax.plot(s,b,color=COLOR[k],lw=1.3,ls=(0,(4,2)),zorder=2)
            if k=='BC_STBC':
                ix=(s>.8)&(s<5.6)
                p=np.flatnonzero(ix)[np.argmax(b[ix])]
                ax.scatter(s[p],b[p],color=BLUE,s=21,zorder=5)
                halo(ax.annotate(f'{b[p]:.1f} dB',xy=(s[p],b[p]),xytext=(7,6),textcoords='offset points',fontsize=9.3,color=DEEP))
        rr=fig.add_axes([.699,y0,.24,height])
        rr.spines['left'].set_visible(False);rr.grid(axis='y',visible=False)
        rr.set_xlim(-150,-25);rr.set_xticks([-140,-120,-100,-80,-60,-40])
        rr.set_yticks(range(6),SIDE);rr.tick_params(axis='y',length=0,pad=7)
        rr.set_ylim(5.65,-.7)
        if n==0:label(rr,'C    6 mm 处的边界对照',x=-.36,y=1.055)
        else:
            label(rr,'D    6 mm 处的边界对照',x=-.36,y=1.055)
            rr.set_xlabel('三模功率 / dB')
        for i,k in enumerate(CODES):
            if k not in groups[tag]:
                rr.text(-145,i,'缺配对数据',color=MUTED,va='center',fontsize=9.1)
                continue
            s,a,b=groups[tag][k];c=COLOR[k]
            if strict:assert min(a[-1],b[-1])>=-150 and max(a[-1],b[-1])<=-25
            rr.plot([a[-1],b[-1]],[i,i],lw=1.6,color=c,alpha=.65)
            rr.scatter([b[-1]],[i],s=42,facecolors='white',edgecolors=c,zorder=3,lw=1.5)
            rr.scatter([a[-1]],[i],s=35,facecolors=c,edgecolors=c,zorder=4,lw=1.5)
            records.extend(dict(board=tag,boundary=k,s_mm=v,active_db=v0,blank_db=v1,
                         tier='C',native=k!='CAP21',end_to_end_valid=False) for v,v0,v1 in zip(s,a,b))
    fig.legend(handles=[Line2D([],[],color=BLUE,lw=2,label='BeamPROP 简单 TBC'),
        Line2D([],[],color=TEAL,lw=2,label='独立分步法，扩窗吸收'),
        Line2D([],[],color=INK,lw=1.5,marker='o',markersize=5,label='接收芯存在'),
        Line2D([],[],color=INK,lw=1.3,ls='--',marker='o',mfc='white',markersize=5,label='空白对照')],
        loc='center',bbox_to_anchor=(.498,.78),ncol=4,columnspacing=2.4,fontsize=10.2)
    footer='粗网格 Δx = 0.35 μm，Δs = 1 μm。右图为局部取样面，未到接收端。功率相对发射端归一，不做相干背景扣除。'
    if strict:save(fig,NAME,footer,records)
    else:
        note(fig,footer);fig.savefig(S/'previews'/(NAME+'.png'),dpi=91);plt.close(fig)
if __name__=='__main__':compare('--layout' not in sys.argv)

