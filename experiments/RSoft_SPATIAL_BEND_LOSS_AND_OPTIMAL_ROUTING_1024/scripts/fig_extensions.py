"""Supplementary mechanism and assembly plots. Exact sources archived per figure."""
from figstyle import *
import argparse

def registration():
    data=cread(ROB/'registration/facet_overlap.csv')
    obs=cread(ROB/'registration/native_offset.csv')
    assert len(data)==289 and len(obs)==14
    axis=np.linspace(-2.,2.,17)
    P={(float(z['ax_um']),float(z['ay_um'])):z for z in data}
    vals=lambda x,y,s:float(P[x,y][s+'_db'])
    M=np.array([[vals(x,y,'fund') for x in axis] for y in axis])
    ok=[r for r in obs if r['case'].startswith('F_') and float(r['ay_um'])==0.]
    x=np.array([float(r['ax_um']) for r in ok])
    u=next(r for r in ok if float(r['ax_um'])==1.)
    err=max(abs(float(q['error0_db'])) for q in obs)
    fig=head(23,'工程敏感性   /   端面横向错位','单个端面横向偏移 1 μm，基模耦合损耗约为 %.3f dB'%float(u['input_fund_db']),
       '固定入射模场，只平移 7 × 7 μm 的接收芯区。比较模场重叠积分与 BeamPROP 三维直波导的原生投影。')
    ax=fig.add_axes([.081,.211,.309,.492])
    ax.set_xlabel('横向错位 Δx（μm）');ax.set_ylabel('横向错位 Δy（μm）')
    ax.grid(False)
    label(ax,'a    两轴偏移下的基模耦合损耗',x=-.01,y=1.072)
    q=ax.imshow(M,extent=[-2.125,2.125,-2.125,2.125],origin='lower',interpolation='nearest',cmap=SEQ,vmin=0,vmax=2.1)
    ax.set_xticks(np.arange(-2,3));ax.set_yticks(np.arange(-2,3))
    levels=[.1,.5,1.,1.5]
    co=ax.contour(axis,axis,M,levels=levels,colors=[INK,INK,'w','w'],linewidths=.9,alpha=.84)
    ax.clabel(co,fmt='%.1f',fontsize=8.2)
    ax.plot([0,2],[0,0],c=ORANGE,lw=2.3)
    ax.scatter(x,np.zeros_like(x),s=26,marker='o',c=ORANGE,edgecolors='w',lw=1,zorder=6)
    cax=fig.add_axes([.407,.211,.012,.492])
    cb=fig.colorbar(q,cax=cax,ticks=[0,.5,1,1.5,2])
    cb.outline.set_visible(False);cb.ax.tick_params(length=0,pad=4)
    cb.ax.set_title('dB',fontsize=9.4,loc='center',fontweight='normal',pad=6)
    ax=fig.add_axes([.53,.211,.419,.492]);label(ax,'b    沿橙色截线的两种接收口径',y=1.072)
    for scope,color,txt in [('fund',BLUE,'基模'),('guided',TEAL,'三导模合计')]:
        ax.plot(axis[8:], [vals(a,0.,scope) for a in axis[8:]],lw=2.2,c=color,label=txt+' · 重叠积分')
        ax.scatter(x,[float(r['input_'+scope+'_db']) for r in ok],s=38,linewidths=1.5,
             marker='o' if scope=='fund' else 's',facecolors='white',edgecolors=color,zorder=6)
    ax.plot([],[],marker='o',mec=INK,mfc='white',lw=0,label='BeamPROP 入射面')
    ax.set_xlim(-.04,2.08);ax.set_ylim(-.027,1.16)
    ax.set_xticks([0,.25,.5,.75,1.,1.25,1.5,1.75,2]);ax.xaxis.set_major_formatter(FuncFormatter(lambda x,i:f'{x:g}'))
    ax.set_xlabel('横向错位 Δx（μm），Δy = 0')
    ax.set_ylabel('附加损耗（dB）')
    ax.legend(loc='upper left',labelspacing=.62)
    for t,offset in [(1.,(-32,21)),(2.,(-67,1))]:
        z=next(r for r in ok if float(r['ax_um'])==t)
        value=float(z['input_fund_db'])
        halo(ax.annotate(f'{value:.3f} dB',(t,value),xytext=offset,textcoords='offset points',
               ha='center',va='center',fontsize=10.1,weight='bold',color=DEEP,
               arrowprops=dict(arrowstyle='-',color=BLUE,lw=.8,shrinkB=6)))
    ax.text(.99,.018,'空心点取自独立的原生求解',transform=ax.transAxes,fontsize=9.4,color=MUTED,ha='right',va='bottom')
    save(fig,'23_facet_offset',f'错位范围为假设。14 次原生求解与重叠积分的基模最大差为 {err:.4f} dB。仅计单个接口，未加入板内名义损耗，也未假设加工良率。',
       [dict(series='overlap',**r) for r in data]+[dict(series='BeamPROP',**r) for r in obs])

def modes():
    path=ME/'turn_modes'
    v=cread(path/'h28w.csv')
    p=SCANS/'refinement_2'
    native=cread(p/'native_checks.csv') if (p/'native_checks.csv').exists() else []
    fig=head(22,'模式干涉   /   角度加密','穿弯长坡的损耗随转角起伏，周期接近 1.5°',
             '半径固定为 15 mm。保留全场连续传播的结果，并在输出功率表达式中单独消去弯曲面外奇模与其余分量的交叉项。')
    data=[]
    for i,(group,heading,height) in enumerate([('theta50','a    升降 50 μm，121 个角度',50),('theta100','b    升降 100 μm，81 个角度',100)]):
        rows=sorted((q for q in v if group in q['groups'].split('|')),key=lambda r:float(r['theta_deg']))
        data+=[dict(series='h28w',**r) for r in rows]
        assert len(rows)==[121,81][i]
        arr=lambda k:np.array([float(z[k]) for z in rows])
        x=arr('theta_deg')
        b=arr('fund_db')
        y=arr('phase_scrambled_db')
        xx=.082+.467*i
        ax=fig.add_axes([xx,.274,.398,.393])
        label(ax,heading,y=1.191)
        ax.set_xlabel('水平转角（°）')
        ax.set_ylabel('基模附加损耗（dB）')
        ax.set_xlim(min(x)-.18,max(x)+.18)
        ax.set_xticks([22.5,25,27.5,30,32.5,35,37.5] if i==0 else [55,57,59,61,63,65])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,i:f'{x:g}'))
        ax.plot(x,b,color=BLUE,lw=2.,label='连续传播')
        ax.plot(x,y,color=TEAL,lw=2.,ls='--',label='消去该干涉项')
        ids={r['id'] for r in rows}
        covered=[r for r in native if r['id'] in ids and r['scope']=='fund' and r['tier']=='M']
        data+=[dict(series='BeamPROP M',**r) for r in covered]
        if covered:
            ax.scatter([float(q['theta_deg']) for q in covered],[float(q['bp_db']) for q in covered],
              s=40,marker='o',lw=.9,edgecolors='w',facecolors=ORANGE,label='BeamPROP M',zorder=4)
        ax.margins(y=.09)
        ax.legend(loc='lower left',bbox_to_anchor=(-.015,1.005),ncol=3,fontsize=9.3,columnspacing=1.5,borderaxespad=0.)
        phi=np.unwrap(arr('even_phase_rad')-arr('transverse_phase_rad'))
        rate=np.polyfit(x,phi,1)[0]
        fac=np.std(np.diff(y))/np.std(np.diff(b))
        fig.text(xx,.139,'相位周期',fontsize=9.8,color=MUTED)
        fig.text(xx+.073,.139,f'{2*math.pi/abs(rate):.2f}°',fontsize=11,weight='bold',color=BLUE)
        fig.text(xx+.161,.139,'相邻差分的标准差缩至',fontsize=9.8,color=MUTED)
        fig.text(xx+.336,.139,f'{100*fac:.1f}%',fontsize=11,weight='bold',color=TEAL)
    save(fig,'22_turn_interference','曲线用独立标量单向模型，步长 0.125°。消去干涉项仅用于归因。50 μm 扫描含不满足现有布线规则的试验几何。',data)
if __name__=='__main__':
    if '--registration' in sys.argv:registration()
    if '--modes' in sys.argv:modes()

