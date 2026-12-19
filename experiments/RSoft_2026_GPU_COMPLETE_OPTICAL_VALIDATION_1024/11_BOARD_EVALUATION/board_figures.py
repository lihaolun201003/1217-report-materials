"""Figures B1–B4. Run in a fresh dispatched postprocessing directory."""
from plot_style import *
from reprice import stream
import matplotlib.patches as pt
from matplotlib import colors
from matplotlib.ticker import FixedLocator
from matplotlib.gridspec import GridSpec
from collections import defaultdict
from history_xt import table
def matrix(t):return JOB/f'matrix_{t}'/f'{t}_directed.npz'
def rx(t):return JOB/f'matrix_{t}/receivers.csv'
def square(ax):
    ticks=[1,256,512,768,1024]
    ax.set(xlim=(.5,1024.5),ylim=(1024.5,.5),xticks=ticks,yticks=ticks,
        xlabel='Receiving channel',ylabel='Launched channel')
    ax.set_aspect('equal');ax.spines[['top','right']].set_visible(True)
def image_pair(records,ledger,files):
    f=matrix('O2');files.append(f)
    with np.load(f) as q:
        P=dbmat(q['stress_1pct_power']);A=dbmat(q['co_sem_guided_power']);M=q['co_theory_mask']
        assert np.all(np.isfinite(A)==M)
        assert int(q['absolute_native_valid'].sum())==0
    fig=plt.figure(figsize=(7.15,4.18))
    a=fig.add_axes([.078,.235,.39,.667]);b=fig.add_axes([.575,.235,.39,.667])
    c1=fig.add_axes([.1,.104,.345,.023]);c2=fig.add_axes([.599,.104,.345,.023])
    cmap=LinearSegmentedColormap.from_list('density',['#f0f5f9','#abcad9','#417ca4','#184b85','#48205c','#b13241','#e28517'])
    cmap.set_bad('#68747c')
    im=a.imshow(np.ma.masked_invalid(P),interpolation='none',origin='upper',extent=(.5,1024.5,1024.5,.5),
           cmap=cmap,vmin=-117,vmax=-65,aspect='equal')
    y,x=np.nonzero(M)
    b.set_facecolor('#eef1f4');cm=plt.colormaps['viridis'].copy()
    points=b.scatter(x+1,y+1,c=A[M],cmap=cm,vmin=-178,vmax=-110,s=6.2,linewidths=.2,edgecolors=INK,zorder=3)
    square(a);square(b)
    for ax,i,title in [(a,'a','O2 directed stress matrix'),(b,'b','O2 parallel-section contribution')]:mark(ax,i,title)
    for obj,ax,ticks,lab in [(im,c1,[-115,-105,-95,-85,-75,-65],'Fixed 1% higher-mode fraction (dB)'),
          (points,c2,[-170,-155,-140,-125,-110],'Guided output over launched power (dB)')]:
        cb=fig.colorbar(obj,cax=ax,orientation='horizontal',ticks=ticks,extend='both')
        cb.outline.set_linewidth(.4);cb.set_label(lab,labelpad=2.5)
    for ax,r,c,n,at in [(a,178,391,'178 → 391',(510,125)),(b,323,197,'323 → 197',(345,240))]:
        ax.scatter(c,r,s=27,facecolors='none',edgecolors=RED,linewidths=.9,zorder=5)
        ax.annotate(n,xy=(c,r),xytext=at,color=INK,fontsize=6.9,va='center',fontweight='bold',
          arrowprops=dict(arrowstyle='-',lw=.7,color=RED,shrinkA=1,shrinkB=3),zorder=7,
          bbox=dict(boxstyle='round,pad=.22',fc='white',ec='none',alpha=.98))
    fig.text(.079,.962,'1,047,552 non-diagonal scenarios',**keyfig())
    fig.text(.576,.962,f'{len(y)} modeled pairs  ·  gray space is unresolved',**keyfig())
    save(fig,'B1_O2_directed','O2 的有向压力情景与严格同向平行直段的条件估算。填色为输入归一化线性功率转 dB。右图放大显示有数据的点，灰底不代表零。全部原生端到端绝对值均未分辨。',ledger,[f])
def compare(records,ledger,files):
    idx=np.arange(len(records));tags=list(records);q=lambda k:np.array([float(records[t][k]) for t in tags])
    old=q('v4_engineering_fund_mean_db');peak=q('v4_engineering_fund_max_db')
    stress=q('stress_1pct_inbound_max_db');avg=q('stress_1pct_inbound_mean_db');p99=q('stress_1pct_inbound_p99_db')
    co=q('co_sem_h28w_partial_max_inbound_db')
    fig=plt.figure(figsize=(7.16,3.95))
    axes=[fig.add_axes(x) for x in [[.142,.188,.228,.682],[.438,.188,.292,.682],[.798,.188,.171,.682]]]
    for k,ax in enumerate(axes):
        ax.set_yticks(idx)
        ax.set_ylim(len(idx)-.5,-.5)
        colors=[COLORS.get(t,INK) for t in tags]
        labels=[display(t) + ('*' if t in ('G4','variable_radius') else '') for t in tags]
        ax.set_yticklabels(labels if k==0 else [])
        ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
        ax.axhspan(6.5,7.5,color='#faecec',lw=0,zorder=-2)
        ax.axhline(1.5,lw=.6,color=MUTE,ls='--',zorder=-1)
        for y in idx:ax.axhline(y,lw=.35,c=GRID,zorder=-1)
        grid(ax,'x')
    for t,tx in zip(tags,axes[0].get_yticklabels()):
        if t=='O2':tx.set_color(RED);tx.set_fontweight('bold')
    a,b,c=axes
    for k,y in enumerate(idx):
        a.plot([old[k],peak[k]],[y,y],lw=1.1,color='#9eb4c9',zorder=1)
        b.plot([avg[k],stress[k]],[y,y],lw=1.1,color='#a7bcb9',zorder=1)
    a.scatter(old,idx,s=15,color=BLUE,linewidths=.3,label='Mean',zorder=3)
    a.scatter(peak,idx,s=16,marker='D',color=INK,linewidths=.3,label='Peak',zorder=3)
    b.scatter(avg,idx,marker='o',s=14,color=TEAL,linewidths=.3,label='Mean',zorder=3)
    b.scatter(p99,idx,marker='|',s=34,color=INK,linewidths=1.1,label='P99',zorder=3)
    b.scatter(stress,idx,marker='D',s=15,color=RED,linewidths=.3,label='Peak',zorder=3)
    c.scatter(co,idx,marker='o',s=17,color=BLUE,lw=.2,zorder=3,label='Peak')
    a.set(xlim=(.6,3.25),xticks=[.75,1.5,2.25,3.],xlabel='Insertion loss (dB)')
    b.set(xlim=(-84,-35),xticks=[-80,-70,-60,-50,-40],xlabel='Receiver power ratio (dB)')
    c.set(xlim=(-120,-40),xticks=[-110,-80,-50],xlabel='Power ratio (dB)')
    for ax,x,label in [(a,'a','Fundamental loss'),(b,'b','Fixed 1% stress'),(c,'c','Co-directional')]:
        ax.text(0,1.12,f'({x})  '+label,fontweight='bold',color=INK,transform=ax.transAxes,fontsize=8.)
        ax.legend(loc='lower left',bbox_to_anchor=(0,1.01),ncol=3,borderaxespad=0,columnspacing=.72,handlelength=1.1)
    fig.text(.053,.029,'* Crossing pairs omitted from the stress calculation.  (c) includes only receivers with matched parallel sections.',**keyfig())
    save(fig,'B2_layout_comparison','11 份版图同一计价口径的基模损耗、1% 固定高阶压力和已覆盖同向直段的局部贡献。G4 和变量半径版的真实交叉对在压力统计中缺失，三栏均不代表整板原生测量。',ledger,[files[0]])
def tradeoff(d,records,ledger,files):
    f=[d/'BOARD_COMPARISON.csv',d/'TRADEOFF.csv']
    tags=['Z1778','O1','O2','O3','O6','R4']
    rr=cread(d/'TRADEOFF.csv');peak={r['board'] for r in rr if r['criterion']=='inbound_max_db' and r['nondominated']=='True'}
    fig=plt.figure(figsize=(7.13,3.32))
    a=fig.add_axes([.095,.212,.372,.64]);b=fig.add_axes([.595,.212,.381,.64])
    mark(a,'a','Low-loss designs');mark(b,'b','Tail of the receiver distribution')
    grid(a);grid(b)
    x=lambda t:float(records[t]['v4_engineering_fund_mean_db'])
    y=lambda t:float(records[t]['stress_1pct_inbound_max_db'])
    a.set(xlim=(.7923,.8053),ylim=(-65.96,-64.40),xlabel='Mean fundamental loss (dB)',ylabel='Peak 1% stress (dB)',
        xticks=[.793,.796,.799,.802,.805],yticks=[-65.8,-65.5,-65.2,-64.9,-64.6])
    marks={'Z1778':'o','O2':'o','O1':'s','O3':'D','O6':'D','R4':'^'}
    offsets={'O1':(-19,7),'O2':(-7,-15),'O3':(6,1),'O6':(6,3),'R4':(-7,-15),'Z1778':(-19,8)}
    for t in tags:
        col=COLORS[t]
        a.plot(x(t),y(t),marker=marks[t],mec=col,mfc=col if t in peak else 'white',ms=5 if t!='O1' else 7,ls='none',mew=1)
        a.annotate(t,(x(t),y(t)),xytext=offsets[t],textcoords='offset points',fontsize=7,color=col,fontweight='bold',
          arrowprops=dict(arrowstyle='-',color=col,lw=.45,shrinkA=1,shrinkB=2.8))
    a.text(.965,.08,'Lower is better\non both axes',transform=a.transAxes,ha='right',va='bottom',color=MUTE,fontsize=6.9)
    b.set(xlim=(-78,-60),ylim=(0,75),xlabel='Receiver threshold (dB)',ylabel='Receivers at or above threshold',
          xticks=[-78,-74,-70,-66,-62],yticks=[0,15,30,45,60,75])
    styles={'Z1778':'-','Z2177':(0,(4,1.35)),'O2':'-','O3':(0,(1,1)),'O6':(0,(4,1,1,1))}
    b.axvline(-70,c='#839196',ls=':',lw=.8)
    for t,sty in styles.items():
        f.append(rx(t))
        y0=np.sort(np.array([float(r['stress_1pct_rx_db']) for r in cread(rx(t))]))
        x0=np.r_[-100.,y0,-55.];vals=np.r_[1024.,np.arange(1023,-1,-1),0.]
        b.step(x0,vals,where='post',label=t,c=COLORS[t],ls=sty,lw=1.15)
        n=int((y0>=-70.).sum())
        assert n==int(records[t]['stress_1pct_inbound_ge_minus70'])
        b.scatter(-70,n,c=COLORS[t],s=8,lw=0,zorder=5)
    b.legend(loc='upper right',ncol=1,columnspacing=.6,borderaxespad=.5)
    fig.text(.071,.022,'Filled diamonds are nondominated among the nine crossing-free designs for the two metrics in (a).',**keyfig())
    save(fig,'B3_tradeoff','六份低损耗版图的名义损耗与 1% 固定高阶压力。实心菱形只按左图两项指标在全部九份无交叉设计上筛选。右图为 1024 个输入等功率、接收端按线性功率累计后的条件分布上尾。',ledger,f)
    files.extend(f)
def worst(d,records,ledger,files):
    f=[rx('O2'),rx('Z1778'),matrix('O2'),d/'BOARD_DELTAS.csv']
    top=sorted(cread(f[0]),key=lambda r:-float(r['stress_1pct_rx_db']))[:10]
    vals=np.array([float(r['stress_1pct_rx_db']) for r in top])
    lead=np.array([float(r['stress_1pct_main_db']) for r in top])
    fig=plt.figure(figsize=(7.15,3.56))
    a=fig.add_axes([.121,.182,.393,.675]);b=fig.add_axes([.641,.182,.327,.675])
    mark(a,'a','O2 highest stress receivers');mark(b,'b','Per-channel change from Z1778')
    idx=np.arange(10);a.set_yticks(idx)
    a.set_yticklabels([r['stress_1pct_main_source']+' → '+r['receiver'] for r in top])
    a.set(ylim=(9.6,-.6),xlim=(-72,-63.8),xticks=[-72,-70,-68,-66,-64],xlabel='Fixed 1% stress (dB)')
    grid(a,'x')
    a.hlines(idx,lead,vals,color='#96aaba',lw=1.6)
    a.scatter(lead,idx,s=16,edgecolors=BLUE,facecolors='white',linewidths=.95,zorder=4,label='Largest input')
    a.scatter(vals,idx,s=15,c=RED,linewidths=.2,zorder=5,label='Receiver sum')
    a.legend(loc='upper left',ncol=1)
    old,new=[cread(x) for x in (f[1],f[0])]
    x=np.array([float(r['v3_fund_loss_db']) for r in new])-np.array([float(r['v3_fund_loss_db']) for r in old])
    y=np.array([float(r['stress_1pct_rx_db']) for r in new])-np.array([float(r['stress_1pct_rx_db']) for r in old])
    s=np.where((x<-1.e-7)&(y>1.e-7),RED,np.where((x<-1.e-7)&(y<-1.e-7),TEAL,MUTE))
    same=(abs(x)<=1.e-7)&(abs(y)<=1.e-7)
    b.axhline(0,c=INK,lw=.65);b.axvline(0,c=INK,lw=.65);grid(b)
    b.scatter(x[~same],y[~same],color=s[~same],s=7,alpha=.72,lw=.1)
    b.scatter(0.,0.,color=INK,s=9,zorder=8)
    b.set(xlabel='Change in v3 loss (dB)',ylabel='Change in 1% stress (dB)',xticks=[-.2,-.1,0.,.1])
    l=int(((x<-1.e-7)&(y>1.e-7)).sum());q=int(((x<-1.e-7)&(y<-1.e-7)).sum())
    assert l==141 and q==195
    b.text(.04,.945,f'{l} channels',color=RED,ha='left',va='top',transform=b.transAxes,fontsize=6.7,fontweight='bold')
    b.text(.04,.04,f'{q} channels',color=TEAL,ha='left',va='bottom',transform=b.transAxes,fontsize=6.7,fontweight='bold')
    fig.text(.06,.026,'In (b), the left half has lower loss. Red marks higher receiver stress, and green marks lower receiver stress.',**keyfig())
    save(fig,'B4_O2_receivers','O2 最坏压力接收端及主贡献源。蓝色空心点和红点分别表示该对和累计接收压力。右图同编号代表相同固定端口，比较独立重算后的整路损耗与压力变化。',ledger,f)
    files.extend(f)
def run(release):
    d=JOB/release
    records={r['board']:r for r in cread(d/'BOARD_COMPARISON.csv')};assert len(records)==11
    files=[d/'BOARD_COMPARISON.csv',Path(__file__),HERE/'plot_style.py',HERE/'board_base.py']
    ledger=[]
    image_pair(records,ledger,files);compare(records,ledger,files);tradeoff(d,records,ledger,files);worst(d,records,ledger,files)
    cwrite('figures.csv',ledger);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(source_release=release,figures=len(ledger),png_dpi=600,absolute_native=False,
                boundary_warnings=sum(len(r['label_boundary_check']) for r in ledger)))
if __name__=='__main__':run(sys.argv[1])
