"""Finite-library efficiency, peak trade-offs and stress scenarios. Table reads only."""
from figstyle import *
CERT=jread(ROOT/'optimality_certificate.json')
A=cread(ROOT/'milp_comparison.csv')
P=cread(ROOT/'pareto_front.csv')
D=MILP/'ceilings'
C=cread(D/'results.csv')
R=cread(D/'evaluation.csv')
assert len(P)==38 and len(A)==8 and len(C)==12 and len(R)==264
assert all(float(v['gap'])==0 and v['lower']==v['upper'] for v in [*A,*P])
assert CERT['verified_baseline_sha256'].startswith('2085cb25')
def num(rows,key):return np.array([float(v[key]) for v in rows])
def txt(ax,x,y,text,color,**kw):
    return halo(ax.text(x,y,text,color=color,fontsize=10.1,weight='bold',va='center',**kw))
def curve():
    x=num(P,'lifts');y=num(P,'mean_db')
    assert list(x)==list(range(1778,1816)) and np.all(np.diff(y)<0)
    z=float(A[0]['mean_db'])
    fig=head(18,'全局优化   /   有限候选库','固定 1778 次也能降低损耗。再增加 1 次，均值继续下降',
       '38 个点对应逐个放宽的整数升降上限。每个点都通过几何和整数上下界复核。上图纵轴为每通道基模损耗的算术平均。',size=(13.1,7.5))
    a=fig.add_axes([.105,.195,.278,.486])
    label(a,'A    同次数换路的贡献')
    a.axhspan(y[-1]-.00018,y[0]+.00016,color='#E0F2EE',alpha=.90)
    ticks=[1778,1790,1802,1815]
    a.set(xlim=(1774,1819),ylim=(.7924,.8058),xticks=ticks,yticks=np.arange(.794,.805,.002),
          xlabel='整板升降次数',ylabel='平均损耗  /  dB')
    a.plot(x,y,lw=2.2,color=TEAL);a.scatter(x,y,s=8,c=TEAL,zorder=3)
    a.annotate('',(1778,y[0]+.0003),(1778,z-.0003),arrowprops=dict(arrowstyle='-|>',lw=1.5,color=BLUE))
    for xx,yy,col in [(1778,z,ORANGE),(1778,y[0],DEEP),(1815,y[-1],TEAL)]:
        a.scatter(xx,yy,s=74,c=col,edgecolor='white',zorder=6)
    txt(a,1781,z,f'O0   {z:.6f}',ORANGE)
    txt(a,1781,.8004,f'−{z-y[0]:.6f} dB',BLUE)
    txt(a,1781,.79623,f'O1   {y[0]:.6f}',DEEP)
    txt(a,1815,.79451,'前沿见右图',TEAL,ha='right')
    a.yaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{v:.3f}'))
    b=fig.add_axes([.508,.441,.438,.24])
    label(b,'B    放大前沿       /       各上限下的最低平均损耗',y=1.085)
    b.plot(x,y,color=TEAL,lw=1.55,marker='o',ms=4.,mec='white',mew=.42)
    b.set(xlim=(1776.8,1816),ylim=(.79293,.79576),yticks=[.793,.794,.795],ylabel='均值  /  dB')
    b.yaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{v:.3f}'))
    ticks=[1778,1784,1790,1796,1802,1808,1815]
    b.set_xticks(ticks);b.tick_params(labelbottom=False)
    for idx,col in [(0,DEEP),(1,ORANGE),(-1,TEAL)]:
        b.scatter(x[idx],y[idx],s=56,c=col,edgecolors='white',zorder=4)
    b.annotate('1779 次    0.795212 dB',(1779,y[1]),(1783,.79531),ha='left',va='center',color=ORANGE,weight='bold',
          arrowprops=dict(arrowstyle='-',shrinkA=4,shrinkB=5,color=ORANGE))
    txt(b,1815,.79376,'O3    1815 次    0.793116 dB',TEAL,ha='right')
    c=fig.add_axes([.508,.195,.438,.146])
    label(c,'C    每多允许 1 次升降带来的均值降幅',y=1.08)
    gains=-np.diff(y)*1e3
    c.bar(x[1:],gains,width=.75,color=[ORANGE]+[BLUE]*36)
    c.set(xlim=b.get_xlim(),xticks=ticks,ylim=(0,.288),yticks=[0,.1,.2],xlabel='整板升降次数上限',ylabel='降幅  /  mdB')
    txt(c,1780.15,.249,f'{gains[0]:.3f}',ORANGE)
    txt(c,1815,.088,f'末次 {gains[-1]:.4f}',BLUE,ha='right')
    out=[dict(kind='reference',**A[0]),*[dict(kind='Pareto',**r) for r in P]]
    save(fig,'18_pareto_front','1 mdB = 0.001 dB。线仅连接相邻整数解。逐路取整至 10⁻⁹ dB 用于整数证明，图中差值均为冻结 v3.0 的预测。',out)
def core():
    rows=[*A]
    y=np.arange(8)
    fig=head(19,'目标对照   /   零同层交叉','同为 1778 次，优化均值与压低单路峰值的选择不同',
       'O2 相对 O1 只增加 0.000060 dB 的均值，最坏通道降低 0.028382 dB。O3、O4 和 O5 在这三项名义指标上相同。',size=(13.25,7.6))
    cols=[ORANGE,BLUE,TEAL,TEAL,TEAL,TEAL,PURPLE,DEEP]
    tags=[r['board'] for r in rows]
    desc=['原板','定次均值','定次峰值','不限均值','不限峰值','联合目标','多目标','稳健均值']
    scales=[(.792,.805), (1.169,1.184), (1.388,1.431)]
    ticks=[[.793,.798,.803],[1.170,1.176,1.182],[1.39,1.41,1.43]]
    bases=[.232,.494,.753]
    x=fig.add_axes([.049,.193,.15,.505])
    x.set(ylim=(7.62,-.62),xlim=(0,1));plain(x)
    label(x,'方案',x=0);label(x,'升降次数',x=.604)
    for i,r in enumerate(rows):
        x.text(0,i,tags[i],color=cols[i],fontsize=11.5,weight='bold',va='center')
        x.text(.20,i,desc[i],fontsize=10.1,va='center')
        x.text(.988,i,r['lifts'],ha='right',va='center',fontsize=10.3)
    for c,(k,title) in enumerate(zip(['mean_db','p95_db','max_db'],['均值','P95','最大值'])):
        ax=fig.add_axes([bases[c],.193,.148,.505])
        ax.set(ylim=x.get_ylim(),xlim=scales[c],yticks=y,yticklabels=[],xticks=ticks[c],xlabel='基模损耗  /  dB')
        ax.tick_params(axis='y',length=0)
        label(ax,title)
        vals=num(rows,k)
        ax.axvline(vals[0],color=ORANGE,lw=.95,ls=(0,(3,3)),alpha=.64)
        for i,(v,col) in enumerate(zip(vals,cols)):
            ax.plot([v,vals[0]],[i,i],color=col,lw=2.5,alpha=.33)
            ax.scatter(v,i,s=72,color=col,ec='white',lw=1.1,zorder=4)
            ax.text(1.08,i,f'{v:.5f}',transform=ax.get_yaxis_transform(),ha='left',va='center',color=col,weight='bold',fontsize=10.15)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v,p,c=c:f'{v:.3f}' if c<2 else f'{v:.2f}'))
        ax.spines['left'].set_visible(False)
    save(fig,'19_loss_aware_comparison','越靠左损耗越低。虚线为原板各指标。O6 另含条件性耦合筛选与几何压力项，O7 优化区间上端。各方案的名义最坏通道均为第 610 路。',rows)
if __name__=='__main__':
    curve();core()
