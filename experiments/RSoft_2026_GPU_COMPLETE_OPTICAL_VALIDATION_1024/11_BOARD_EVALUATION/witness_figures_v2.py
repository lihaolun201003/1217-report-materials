"""Near-history spectra and phase sensitivity in real O2 oblique windows."""
from plot_style import *
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FixedLocator
CH=JOB/'near28_complete';C=JOB/'witness_compare_v1';G=JOB/'witness_geometry'
def spectrum(index):
    f=CH/'frozen_scenarios.csv';files=[f,CH/'sources.csv']
    sections={v['board']:v for v in cread(CH/'checks_by_board.csv')}
    paths={r['path'].split('/')[-2]:PROJ/r['path'][5:]for r in cread(CH/'sources.csv')if r['path'].endswith('/complex_states.npz')}
    paths['O2']=paths['near28_O2']
    tags=['Z2188','Z2177','Z1778','O1','O2','O3','O6','R4']
    fig=plt.figure(figsize=(7.16,4.025))
    a=fig.add_axes([.094,.231,.347,.607]);b=fig.add_axes([.604,.231,.353,.607])
    mark(a,'a','Odd power at the nearest contact')
    mark(b,'b','Peak receiver relative to Z1778')
    counts=[]
    for i,(tag,ls)in enumerate([('Z2177','-.'),('O6','--'),('Z1778','-'),('O2','-')]):
        p=paths[tag];files.append(p)
        with np.load(p,allow_pickle=False)as data:
            y=100.*data['frozen_fraction']
            check=100.*np.sum(abs(data['launch'][:,1:])**2,axis=1)/np.sum(abs(data['launch'])**2,axis=1)
            assert np.max(abs(y-check))<1.e-9
        n=len(y);assert n==int(sections[tag]['directed_samples'])
        x=np.linspace(0.,3.,601)
        v=100.*(n-np.searchsorted(np.sort(y),x))/n
        a.step(x,np.where(v>0,v,np.nan),where='post',lw=1.25 if i>1 else 1.,ls=ls,color=COLORS[tag],label=tag)
        share=(y>=1.).sum()*100./n
        a.scatter(1.,share,s=17,c=COLORS[tag],edgecolor='white',lw=.38,zorder=3)
        counts.append(dict(board=tag,near=n,median_pct=np.median(y),p95_pct=np.quantile(y,.95),p99_pct=np.quantile(y,.99),
            above1_count=int(np.count_nonzero(y>=1.)),above1_pct=share))
    a.set(yscale='log',xlim=(-.025,3.05),xticks=[0,.5,1.,1.5,2.,2.5,3.],ylim=(.01,130.),yticks=[.01,.1,1.,10.,100.],
       yticklabels=['0.01','0.1','1','10','100'],xlabel='Odd-mode fraction threshold (%)',ylabel='Contacts at or above threshold (%)')
    a.axvline(1.,color=MUTE,ls=':',lw=.7,zorder=0);a.minorticks_off();grid(a)
    a.legend(loc='upper right',handlelength=2.3,ncol=1,borderaxespad=.6)
    a.text(.061,.12,'O2     3,739 / 85,782',transform=a.transAxes,fontsize=6.35,color=RED,fontweight='bold',bbox=dict(fc='white',ec='none',pad=.45))
    a.text(.061,.053,'Z1778     5,126 / 85,900',transform=a.transAxes,fontsize=6.35,color=INK,bbox=dict(fc='white',ec='none',pad=.45))
    scen=['fixed_one_percent_near','frozen_odd_fraction','frozen_launch_plus_tail']
    tab={(x['board'],x['scenario']):x for x in cread(f)if x['level']=='h28w'and x['scope']=='nearest_non_crossing'}
    values=np.array([[float(tab[t,k]['peak_rx_db'])-float(tab['Z1778',k]['peak_rx_db'])for k in scen]for t in tags])
    cmap=LinearSegmentedColormap.from_list('delta',['#205a82','#71a3c0','#edf3f7','#f2c0a8','#a72c36'],N=256)
    b.imshow(values,aspect='auto',vmin=-3.4,vmax=3.4,cmap=cmap)
    d=[]
    for i,t in enumerate(tags):
        for j,k in enumerate(scen):
            r=tab[t,k];u=values[i,j];text='0.000' if u==0 else ('+'if u>0 else '−')+format(abs(u),'.3f')
            color='white'if abs(u)>2.45 else INK
            b.text(j,i-.175,text,fontsize=6.9,color=color,fontweight='bold',ha='center',va='center')
            b.text(j,i+.211,r['peak_main']+' → '+r['peak_receiver'],fontsize=5.86,ha='center',va='center',color=color)
            d.append(dict(board=t,scenario=k,delta_db=u,peak_receiver=r['peak_receiver'],main_source=r['peak_main'],peak_db=r['peak_rx_db']))
    b.set(yticks=range(len(tags)),yticklabels=tags,xticks=np.arange(3),xticklabels=['Fixed 1%','Local fraction','Launch + tail'])
    b.tick_params(length=0);b.set_xticks(np.arange(.5,2.5),minor=True);b.set_yticks(np.arange(.5,len(tags)-.5),minor=True)
    b.tick_params(which='minor',length=0);b.grid(True,which='minor',color='white',lw=.75)
    for sp in b.spines.values():sp.set_visible(False)
    for y,t in zip(b.get_yticklabels(),tags):
        if t in ('Z1778','O2'):y.set_fontweight('bold');y.set_color(COLORS[t])
    fig.text(.093,.922,'Isolated scalar route histories',fontsize=6.6,color=MUTE)
    fig.text(.604,.922,'Change in dB  ·  main source → receiver',fontsize=6.6,color=MUTE)
    fig.text(.091,.068,'One station per directed near pair.  Each column uses the same contacts and its own Z1778 reference.',**keyfig())
    fig.text(.091,.025,'Red indicates greater receiver stress.  Launch + tail applies isolated launch power and favorable receive-mode weights.',**keyfig())
    cwrite('odd_counts.csv',counts);cwrite('receiver_differences.csv',d)
    save(fig,'B9_near_histories','近邻处源路的奇模功率占比与受扰端压力的相对变化。左图每个有向近邻只取一个代表站。右图在同一批近邻中切换权重，数值均减去该列 Z1778 的峰值，箭头从累计峰值端的主贡献源指向该接收端。红色为压力增加。只表征孤立模态历史与读出假设的敏感性。',index,files)
    return files
def coherent(index):
    files=[C/'zone_phases.csv',C/'selected.csv',G/'geometry.csv'];t=cread(files[0]);g={int(x['source']):x for x in cread(files[2])}
    rows={(int(r['source']),r['core'],r['observable']):r for r in t if r['model']=='h28w' and float(r['division_offset_um'])==0.}
    fig=plt.figure(figsize=(7.16,5.47))
    for j,src in enumerate([329,406]):
        y=g[src];r=rows[src,'receiver','section']
        rx=y['receiver'];length=float(y['active_length_um'])/1.e3;start=float(y['source_start_um'])
        mm=lambda x:(np.asarray(x,float)-start)/1.e3
        nodes=mm([r['first_um'],r['second_um']]);split=mm(r['division_um'])
        X=.105+j*.479
        axes=[fig.add_axes([X,h,.377,.194]) for h in (.69,.412,.134)]
        traj=G/f'profile{src}.csv';f=C/f'O2_{src}_coherent.npz';files+= [traj,f]
        trace=cread(traj);s=mm([p['source_s_um']for p in trace])
        dx=np.array([float(p['dx_um'])for p in trace]);dy=np.array([float(p['dy_um'])for p in trace]);distance=np.hypot(dx,dy)
        a,b,c=axes
        mark(a,'ab'[j],f'O2   {src} → {rx}    ·    real center spacing')
        mark(b,'cd'[j],'Coherent local sum')
        mark(c,'ef'[j],'Conditional sum after receiver path')
        for key,ax in enumerate(axes):
            grid(ax,'y');ax.set_xlim(0.,length)
            for x in nodes:ax.axvline(x,c=GOLD,lw=.85,ls='--')
            ax.axvline(split,c=MUTE,lw=.60,ls=':')
            ax.axvspan(split,length,lw=0,color=LIGHT,alpha=.63,zorder=-4)
            ax.set_xticks(np.arange(0.,length,2.))
            if key<2:ax.tick_params(labelbottom=False)
        a.plot(s,distance,color=INK,lw=1.3)
        for i,x in enumerate(nodes):
            a.scatter(x,50.,s=15,color=GOLD,edgecolors='white',lw=.3,zorder=4)
            a.text(x+(.1 if i==0 else -.1),60. if j==0 else 69.,fmt(float(r[['first_angle_deg','second_angle_deg'][i]]),2)+'°',
                color='#93551a',ha='left'if i==0 else 'right',fontsize=6.6,bbox=dict(fc='white',ec='none',alpha=.76,pad=.55))
        a.set_ylim(42.,118. if j==0 else 185.);a.set_yticks([50,70,90,110] if j==0 else [50,90,130,170])
        for ax in (b,c):
            ax.set_ylim((-124.,-70.) if j==0 else (-164.,-74.))
            ax.set_yticks([-120,-105,-90,-75] if j==0 else [-160,-140,-120,-100,-80])
        with np.load(f,allow_pickle=False)as z:
            for key,ax in [('section',b),('readout',c)]:
                for core,color,ls in [('source',BLUE,'--'),('receiver',TEAL,'-')]:
                    name='h28w_'+core+'_';x=mm(z[name+'source_um']);v=z[name+key]
                    p=dbmat(np.sum(abs(v)**2,axis=1));ref=float(rows[src,core,key]['final_db'])
                    assert abs(p[-1]-ref)<1.e-8
                    ax.plot(x,p,ls=ls,c=color,lw=1.05)
                    ax.scatter(x[-1],p[-1],s=13,c=color,edgecolor='white',lw=.32,zorder=5,clip_on=False)
                annotation='Model gap   '+fmt(abs(float(rows[src,'receiver',key]['final_db'])-float(rows[src,'source',key]['final_db'])))+' dB'
                ax.text(.545,.077 if j==0 else .823,annotation,transform=ax.transAxes,fontsize=6.3,color=INK,ha='left',
                    bbox=dict(fc='white',ec='none',pad=.7,alpha=.86))
        a.set_ylabel('Spacing (µm)');b.set_ylabel('Local power (dB)');c.set_ylabel('Readout (dB)')
        c.set_xlabel('Distance along active window (mm)')
    handles=[Line2D([],[],color=TEAL,label='Receiver-core integral'),Line2D([],[],color=BLUE,ls='--',label='Source-core integral'),
      Line2D([],[],color=GOLD,ls='--',lw=.9,label='Projected crossing'),Line2D([],[],color=MUTE,ls=':',lw=.75,label='Zone split')]
    fig.legend(handles=handles,ncol=4,loc='upper center',bbox_to_anchor=(.527,.987),fontsize=6.7,columnspacing=1.5)
    fig.text(.105,.02,'Partial sums use the original launch phase.  Model gaps compare end-plane predictions.  No absolute port calibration.',**keyfig())
    save(fig,'B10_two_contacts','O2 两组各含两处投影相交的真实近邻。横轴为源波导作用区内的弧长，顶部曲线为中心距，中下图分别为带相位的局部累积与含后程的读出累积。各点表示截至该处的复振幅相干和，不能理解为在该处观测的原生沿程场。端点差为两种积分模型的差异。',index,files)
    return files
if __name__=='__main__':
    ledger=[];files=spectrum(ledger)+coherent(ledger)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'plot_style.py',HERE/'board_base.py',CH/'checks_by_board.csv',*files]))
    jwrite('figures.json',ledger);jwrite('checks.json',dict(figures=len(ledger),outside=sum(len(i['label_boundary_check'])for i in ledger),absolute_valid=False))
