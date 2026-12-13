"""Midpoint parity diagnostic. All data are observations at discrete stations."""
from figstyle import *
D=ME/'vertical/extrema'

def render():
    # The quantity here is an error with the identical output-plane reference
    # on both sides, so that the normalization cancels exactly.
    raw=cread(D/'midpoint_test.csv')
    sel=sorted((v for v in raw if v['tier']=='U'),key=lambda v:int(v['half_arc_um']))
    assert len(sel)==15
    summary=[v for v in cread(D/'midpoint_summary.csv') if v['tier']=='U']
    all_=next(r for r in summary if r['group']=='both')
    correct=float(all_['reflected_mae_db'])
    drop=float(all_['dephase_mae_db'])
    wrong=float(all_['no_reflection_mae_db'])
    fig=head(36,'双圆弧   /   原生相位检验','双圆弧中点的模式奇偶性决定出口干涉项的符号',
        f"在预选的 8 个峰和 7 个谷，按反射奇偶性重构的平均绝对误差为 {correct:.4f} dB。抹去相干项后增至 {drop:.4f} dB，误取同号后增至 {wrong:.4f} dB。",size=(13.05,7.48))
    ax=fig.add_axes([.098,.204,.448,.43]); bx=fig.add_axes([.668,.204,.264,.43])
    label(ax,'A   每个位置都与连续传播的出口基模对照',y=1.217)
    label(bx,'B   误差在损耗峰附近更大',y=1.217,x=-.142)
    col=lambda t:np.array([float(v[t]) for v in sel])
    lengths=col('half_arc_um')/1000
    positions=np.array([j for j,s in enumerate(sel) if s['feature']=='maximum'])
    assert len(positions)==8
    ax.axhline(0,color=MUTED,lw=.8,zorder=1)
    for i in positions:
        ax.axvspan(lengths[i]-.065,lengths[i]+.065,color=PALE,zorder=0)
    groups=['maximum','minimum','both']
    locate={v['group']:v for v in summary}
    y=np.arange(3)[::-1]
    # Plot the three counterfactuals at the same stations without joining
    # alternating extrema with an interpolated "response curve".
    for word,method,color,marker,off in [('按奇偶性','reflected',TEAL,'o',.21),('抹去相干项','dephase',BLUE,'D',0),('误取同号','no_reflection',ORANGE,'^',-.21)]:
        err=col(method+'_error_db')
        ax.scatter(lengths,err,c=color,s=39,marker=marker,label=word,edgecolor='white',linewidth=.56,zorder=4)
        means=[float(locate[g][method+'_mae_db']) for g in groups]
        assert abs(means[-1]-np.mean(abs(err)))<1e-12
        bx.scatter(means,y+off,c=color,s=40,marker=marker,zorder=3)
        for yy,mae in zip(y+off,means):
            bx.annotate(f'{mae:.4f}',(mae,yy),xytext=(7,-.3),textcoords='offset points',va='center',fontsize=9.5,color=color,weight='bold')
    ax.set(xlim=(.015,3.15),ylim=(-.258,.017),xticks=[.2,.6,1,1.4,1.8,2.2,2.6,3.0],yticks=np.arange(-.25,.001,.05),
           xlabel='单段圆弧弧长 / mm',ylabel='重构值减原生值 / dB')
    ax.grid(axis='x',visible=False)
    ax.legend(ncol=3,bbox_to_anchor=(-.039,1.049),loc='lower left',columnspacing=1.2,handletextpad=.22,borderaxespad=0)
    bx.text(-.142,1.09,'每组均取绝对值后求平均，横轴为对数刻度',transform=bx.transAxes,fontsize=9.9,color=SUB)
    bx.set(xscale='log',xlim=(.00026,.72),ylim=(-.5,2.5),yticks=y,yticklabels=['峰 · 8','谷 · 7','合并 · 15'],xlabel='平均绝对误差 / dB')
    bx.set_xticks([.001,.01,.1],['0.001','0.01','0.1'])
    bx.grid(axis='y',visible=False)
    bx.minorticks_off()
    for h in [.5,1.5]:bx.axhline(h,c=GRID,lw=.85,zorder=0)
    save(fig,'36_midpoint_sign','浅色带标出预测峰位。BeamPROP U 档，半径 15 mm。中点三模只用于读数重构，原生传播未重启。误差在同一参考面计算。',sel)
if __name__=='__main__':render()

