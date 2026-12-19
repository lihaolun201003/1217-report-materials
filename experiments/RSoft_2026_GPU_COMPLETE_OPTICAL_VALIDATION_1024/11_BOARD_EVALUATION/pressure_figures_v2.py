"""Measured route geometry and sensitivity of the stress metric. No absolute endpoint inference."""
from plot_style import *
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
from matplotlib.colors import LinearSegmentedColormap
S=JOB/'radial_sensitivity_1';C=JOB/'sem_press_compare'
def phases(index):
    f=S/'random_phase.csv';p=S/'phase_draws.npz'
    raw=cread(f);rows={r['board']:r for r in raw if r['is_peak']=='True'}
    tags=['Z8204','Z2188','Z2177','Z1778','O1','O2','O3','O6','R4']
    fig=plt.figure(figsize=(7.16,3.43));a=fig.add_axes([.143,.222,.412,.635]);b=fig.add_axes([.65,.222,.32,.635])
    mark(a,'a','Phase spread at a selected receiver')
    mark(b,'b','Upper tail at the selected receiver')
    coords=[];grid(a,'x')
    for k,tag in enumerate(tags):
        row=rows[tag];coords.append(tag+'  ·  '+row['receiver'])
        F=lambda name:float(row[name+'_db'])
        p05,p95,mid,avg,align=[F(n)for n in ('p05','p95','median','incoherent','aligned_stress')]
        if tag in ('O2','Z1778'):a.axhspan(k-.44,k+.44,lw=0,color='#faeeee' if tag=='O2' else '#ebf1f6',zorder=-2)
        a.plot([p05,p95],[k,k],color=TEAL,lw=2.8,solid_capstyle='butt')
        a.scatter(avg,k,s=17,edgecolors='white',lw=.38,fc=INK,zorder=4)
        a.plot([p95,align],[k,k],c='#9bb0bf',lw=.67,ls=':')
        a.scatter(align,k,marker='D',s=13,lw=.3,fc=GOLD,zorder=3)
    a.set(yticks=np.arange(len(tags)),yticklabels=coords,xlim=(-74,-47.5),ylim=(len(tags)-.4,-.6),xticks=[-72,-66,-60,-54,-48],xlabel='Receiver stress (dB)')
    a.tick_params(axis='y',length=0,pad=4.5);a.spines['left'].set_visible(False)
    for i,t in enumerate(a.get_yticklabels()):
        if tags[i] in ('Z1778','O2'):t.set_fontweight('bold');t.set_color(COLORS[tags[i]])
    handles=[Line2D([],[],color=TEAL,lw=2.8,label='5–95%'),Line2D([],[],marker='o',lw=0,color=INK,label='Power sum',ms=4.1),
             Line2D([],[],marker='D',lw=0,color=GOLD,label='Aligned',ms=3.6)]
    a.legend(handles=handles,loc='upper center',bbox_to_anchor=(.50,1.196),ncol=3,borderaxespad=0,columnspacing=.80,fontsize=6.35)
    with np.load(p)as data:
        for tag,ls in [('Z2177','-.'),('Z1778','-'),('O2','-'),('O6','--')]:
            row=rows[tag];P=np.sort(dbmat(data[row['field_key']]))
            y=np.arange(len(P),0,-1)/len(P)
            b.plot(P,y,c=COLORS[tag],ls=ls,lw=1.35 if tag in ('O2','Z1778')else 1.0,label=tag,rasterized=False)
            b.scatter(float(row['p99_db']),.01,s=15,c=COLORS[tag],lw=.4,edgecolor='white',zorder=3)
    grid(b);b.axhline(.01,color='#718a9d',lw=.6,ls=':',zorder=0)
    b.set(xlim=(-72,-57),xticks=[-72,-69,-66,-63,-60,-57],yscale='log',ylim=(1.e-3,1.),yticks=[.001,.01,.1,1.],
        yticklabels=['0.1%','1%','10%','100%'],xlabel='Threshold (dB)',ylabel='Fraction above threshold')
    b.minorticks_off();b.legend(loc='lower left',ncol=1,handlelength=1.9,borderaxespad=.6,labelspacing=.45)
    fig.text(.142,.056,'Each layout uses the receiver with the largest incoherent sum.  All draws use 1% odd power and one scalar output mode.',**keyfig())
    fig.text(.142,.017,'16,384 independent source-phase draws per receiver.  Points on the 1% line show the 99th percentiles.',**keyfig())
    save(fig,'B7_phase_sensitivity','每板先按非相干压力挑选单个受扰端，再对该端做独立随机源相位抽样。左图为无交叉的九份版图。右图显示四个固定受扰端的超越概率。不是对每次随机相位下全板最大值的分布估计。',index,[f,p,S/'checks.json'])
def atlas(index):
    summary={x['board']:x for x in cread(C/'SEM_PRESSURE.csv')}
    names=['G4','variable_radius','Z8204','Z2188','Z2177','Z1778','O1','O2','O3','O6','R4']
    fig=plt.figure(figsize=(7.16,6.27))
    w=1.427;dx=1.697;dy=1.916;left=.463;top=5.822
    shade=LinearSegmentedColormap.from_list('pressure',['#f3f6f9','#cae6e5','#6ab8b1','#1c8a89','#255a85','#243865','#9e4154','#e47c3b','#f1b54b'],N=256)
    shade.set_bad('#828b95')
    allfiles=[C/'SEM_PRESSURE.csv'];data_rows=[]
    for j,t in enumerate(names):
        i,k=divmod(j,4);xx=left+dx*k;yy=top-dy*i
        a=fig.add_axes([xx/7.16,(yy-w)/6.27,w/7.16,w/6.27]);plotfile=JOB/f'sem_press_{t}/stress.npz'
        allfiles.append(plotfile)
        with np.load(plotfile)as z:
            raw=.99*z['fund_upper']+.01*z['odd_upper']
            ok=z['stress_mask'];assert np.array_equal(ok,np.isfinite(raw))
        value=dbmat(raw);r=summary[t]
        item=int(r['sem_peak_rx'])
        assert item==int(np.argmax(np.nansum(raw,axis=0)))+1
        image=a.imshow(value,cmap=shade,interpolation='none',vmin=-112.,vmax=-77.,origin='upper',extent=(.5,1024.5,1024.5,.5),rasterized=True)
        pi,pj=np.unravel_index(np.nanargmax(raw),raw.shape)
        assert (int(r['sem_source']),int(r['sem_receiver']))==(pi+1,pj+1)
        a.scatter([pj+1],[pi+1],s=38,facecolor='none',edgecolor=RED,linewidth=.85,zorder=3,clip_on=False)
        ticks=[1,512,1024]
        a.set(xticks=ticks,yticks=ticks)
        if i!=2:a.set_xticklabels([])
        if k:a.set_yticklabels([])
        a.tick_params(axis='both',labelsize=6.1,pad=2.2,length=2.2)
        a.spines['left'].set_color(MUTE);a.spines['bottom'].set_color(MUTE)
        title=display(t)+('*'if j<2 else '')
        a.set_title(title,fontsize=7.4,loc='left',fontweight='bold',color=INK,pad=5.)
        a.text(.993,1.044,'Rx '+str(item),ha='right',va='bottom',color=MUTE,transform=a.transAxes,fontsize=6.25)
        data_rows.append(dict(board=t,pair_src=int(pi+1),pair_dst=int(pj+1),receiver=item,peak_db=float(r['sem_inbound_max_db']),covered=int(ok.sum()),excluded_pairs=int(r['excluded_cross_pairs'])))
    fig.text(.0125,.5,'Source channel',rotation=90,ha='center',va='center',color=INK,fontsize=7.15)
    fig.text(.396,.034,'Receiver channel',ha='center',va='center',color=INK,fontsize=7.15)
    box=fig.add_axes([.788,.103,.182,.224]);box.axis('off')
    box.text(0,.98,'Pair stress (dB)',fontsize=7.35,color=INK,fontweight='bold',va='top')
    cbax=fig.add_axes([.788,.264,.175,.015]);cb=fig.colorbar(image,cax=cbax,orientation='horizontal',ticks=[-110,-95,-80],extend='both')
    cb.outline.set_linewidth(.42);cb.ax.tick_params(labelsize=6.3,pad=1.8,length=2.)
    box.text(0,.49,'1% odd power',fontsize=7.05,color=INK,fontweight='bold')
    box.text(0,.37,'Gray marks missing pairs.',fontsize=6.4,color=MUTE)
    box.text(0,.26,'Circle marks the peak pair.',fontsize=6.4,color=RED)
    box.text(0,.11,'* Crossings excluded',fontsize=6.4,color=MUTE)
    box.text(0,.0,'Rx marks the peak sum.',fontsize=6.4,color=MUTE)
    cwrite('atlas_keys.csv',data_rows)
    save(fig,'B8_pressure_atlas','11 份版图的 1024 × 1024 有向单对压力情景图。行表示源，列表示受扰端。每张图的 Rx 编号按线性功率列和选出。灰色为对角线及缺失的交叉对。红圈标出单对峰值。色阶在两端饱和，原始矩阵保留精确数值。',index,allfiles)
if __name__=='__main__':
    ledger=[];phases(ledger);atlas(ledger)
    jwrite('figures.json',ledger);cwrite('sources.csv',manifest([Path(__file__),HERE/'plot_style.py',HERE/'board_base.py',S/'random_phase.csv',
        S/'phase_draws.npz',S/'checks.json',C/'SEM_PRESSURE.csv',*[JOB/f'sem_press_{t}/stress.npz'for t in BOARDS]]))
    jwrite('checks.json',dict(figures=len(ledger),outside=sum(len(x['label_boundary_check'])for x in ledger),physical_valid=False))
