"""Publication plots with data behind each image. Native reads and figure output only."""
from phase_figures import *
from verify_migration import pb
from matplotlib.ticker import MultipleLocator,MaxNLocator
from matplotlib.patches import Patch
D7=B/'figures';D7.mkdir(exist_ok=True)
def paired_boundary():
    key='Fig_P5_boundary_response'
    n={u['tier']:u for u in native() if u['name']=='V450' and u['group']=='device'}
    tiers=['pml','pml5','pml75','ftbc']
    labels=['PML 2.5 µm','PML 5 µm','PML 7.5 µm','FTBC']
    colors=[C0,C2,C1,INK]
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.4),gridspec_kw={'height_ratios':[1.07,1]})
    fig.subplots_adjust(left=.093,right=.942,top=.937,bottom=.098,hspace=.495,wspace=.34)
    a,b,c,d=axs.ravel()
    fields=[];paired=[]
    for t in ('M','pml75'):
        row=n[t];path=R/row['path']/'out.fld'
        assert sha(path)==row['field_sha256']
        x,y,u,z=pb.read_field(path);fields.append(u)
        paired.append((x,y,z))
    assert all(np.array_equal(i,j) for i,j in zip(*paired))
    base,test=fields;z0=abs(base).max()
    adjust=np.exp(-1j*np.angle(np.vdot(base,test)));resid=test*adjust-base
    values=[20*np.log10(np.maximum(abs(v)/z0,1e-10)) for v in (base,resid)]
    np.savez_compressed(D/(key+'_fields.npz'),x_um=x,y_um=y,z_um=z,STBC=base,PML75=test,phase_alignment=adjust,
       stbc_db=values[0],aligned_difference_db=values[1],source_sha256=np.array([n[t]['field_sha256'] for t in ('M','pml75')]))
    for ax,title,arr,upper in [(a,'(a)  V450 exit field, STBC',values[0],0),(b,'(b)  PML 7.5 µm minus STBC',values[1],-20)]:
        ax.set_title(title,loc='left',fontweight='bold',fontsize=8.7,pad=6)
        m=ax.imshow(arr,extent=[x[0]-.125,x[-1]+.125,y[0]-.125,y[-1]+.125],origin='lower',
            interpolation='nearest',cmap='inferno',vmin=-80,vmax=upper,aspect='equal',rasterized=True)
        ax.set(xlabel='x (µm)',ylabel='y (µm)',xticks=[-20,-10,0,10,20],yticks=[-20,-10,0,10,20])
        ax.tick_params(top=True,right=True,color='white')
        ax.add_patch(mpl.patches.Rectangle((-3.5,-3.5),7,7,linewidth=.65,edgecolor='white',facecolor='none',linestyle='--'))
        cb=fig.colorbar(m,ax=ax,fraction=.055,pad=.04)
        cb.set_ticks(np.arange(-80,upper+1,20))
        if ax is a:cb.set_label('Relative field level (dB)')
    annotate(c,'(c)  Fundamental loss relative to STBC')
    annotate(d,'(d)  Exit loss relative to STBC')
    def load_curve(t):
        q=n[t];f=R/q['trace_path']
        assert sha(f)==q['trace_sha256']
        with np.load(f) as data:
            m,s=[data[z] for z in ('monitor','straight')]
        assert np.array_equal(m[:,0],s[:,0])
        return m[:,0],-10*np.log10((m[:,1]/m[0,1])/(s[:,1]/s[0,1]))
    s,L=load_curve('M');src=[];terms=[]
    for ax in (c,d):
        ax.axhspan(-.005,.005,facecolor='#DCE9E1',edgecolor='none',alpha=.80,zorder=0)
        ax.axhline(0,color=INK,lw=.48,alpha=.7)
        ax.yaxis.set_major_locator(MultipleLocator(.01))
        ax.set_ylim(-.0285,.029);ax.set_ylabel('Loss difference (dB)')
    c.axvline(2.701334816434,color='#747C87',lw=.8,ls=':',zorder=1)
    for tag,label,col,ls in zip(tiers,labels,colors,['-','-.','-','--']):
        x,h=load_curve(tag);assert np.array_equal(x,s)
        c.plot(x*.001,h-L,color=col,ls=ls,lw=1.1,label=label)
        src.extend(dict(tier=tag,z_um=i,loss_db=y,STBC_db=z,delta_db=y-z) for i,y,z in zip(x,h,L))
    for i,(sc,label,col,marker) in enumerate([('fund','Fundamental',C0,'o'),('guided','Three modes',C1,'s'),('window','Window',C2,'^')]):
        yy=[val(n[tag],sc+'_db')-val(n['M'],sc+'_db') for tag in tiers]
        terms.extend(dict(scope=sc,tier=tag,delta_db=v) for tag,v in zip(tiers,yy))
        d.scatter(np.arange(4)+.205*(i-1),yy,color=col,marker=marker,s=21,zorder=3,label=label)
    c.set(xlabel='Propagation coordinate (mm)',xlim=(0,5.41),xticks=range(6))
    c.legend(frameon=False,loc='upper left',borderaxespad=.3,handlelength=2.,fontsize=7.0)
    d.set_xticks(range(4),['2.5','5','7.5','FTBC'])
    d.set(xlim=(-.52,3.53),xlabel='PML width (µm) or boundary type')
    d.legend(frameon=False,loc='upper left',borderaxespad=.27,handletextpad=.36,fontsize=7.0)
    table(D/(key+'_traces.csv'),src)
    table(D/(key+'_terminal.csv'),terms)
    export(fig,D,key)
def native_grid():
    key='Fig_P5_grid_convergence'
    dataset=read(P/'convergence.csv')
    by={(u['id'],u['scope']):u for u in dataset}
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.45))
    fig.subplots_adjust(left=.103,right=.982,top=.922,bottom=.145,hspace=.50,wspace=.32)
    a,b,c,d=axs.ravel()
    src=[];population=[]
    for ax,tag,title in [(a,'V450','(a)  Ordinary lift, 450 µm'),(b,H209,'(b)  Spatial assembly 209'),(c,H421,'(c)  Spatial assembly 421')]:
        annotate(ax,title)
        limits=[]
        for sc,col,marker in [('fund',C0,'o'),('guided',C1,'s')]:
            row=by[tag,sc]
            z=np.arange(6);v=np.array([val(row,'bpm_'+t+'_db') if row['bpm_'+t+'_db'] else np.nan for t in GRID])
            present=np.isfinite(v)
            fft=val(row,'fft_F_db');limits.extend(v[present].tolist()+[fft])
            ax.plot(z,v,color=col,lw=1.1)
            for side,solid in [('2026',True),('2020.03',False)]:
                good=np.array([row['source_'+t]==side for t in GRID])&present
                ax.scatter(z[good],v[good],s=19,marker=marker,edgecolors=col,linewidth=.95,
                    facecolor=col if solid else 'white',zorder=4)
            ax.scatter([6.45],[fft],marker='x',s=28,color=col,lw=1.25,zorder=3)
            for ix,t in enumerate(GRID):
                src.append(dict(id=tag,scope=sc,solver='BPM',tier=t,measured=bool(present[ix]),
                   value_db=val(row,'bpm_'+t+'_db'),version=row['source_'+t],monitor_sha256=row['monitor_sha256_'+t]))
            src.append(dict(id=tag,scope=sc,solver='FFT',tier='F',measured=True,value_db=fft,version='legacy'))
        ax.axvline(5.73,color='#8292A4',lw=.7,ls='--')
        ax.set_xticks([0,1,2,3,4,5,6.45],list(GRID)+['FFT F'])
        span=max(limits)-min(limits)
        ax.set(xlim=(-.46,7.18),ylabel='Excess loss (dB)',ylim=(min(limits)-.12*span,max(limits)+.12*span),xlabel='Grid level')
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5,min_n_ticks=4))
    annotate(d,'(d)  Priority structures on measured grids')
    for sc,col,marker in [('fund',C0,'o'),('guided',C1,'s')]:
        rows=[r for r in dataset if flag(r['priority']) and r['scope']==sc]
        assert len(rows)==49
        points=[]
        for r in rows:
            observed=[(t,val(r,'bpm_'+t+'_db')) for t in GRID if r['bpm_'+t+'_db']]
            assert set('MFU')<={q[0] for q in observed}
            v=max(abs(j[1]-i[1]) for i,j in zip(observed,observed[1:]) if i[0]!='C')
            assert abs(v-val(r,'max_adjacent_post_C_db'))<1e-9
            points.append(v)
            population.append(dict(id=r['id'],scope=sc,max_abs_post_C_grid_step_db=v,max_same_grid_control_db=r['max_same_grid_control_db'],
               status=r['status'],grids=r['observed_grids']))
        steps=np.array(sorted(points));ym=100*np.arange(1,len(steps)+1)/len(steps)
        d.step(steps,ym,color=col,lw=1.3,where='post')
        d.scatter(steps[::4],ym[::4],s=10,marker=marker,color=col,zorder=4)
    d.axvline(EPS,color=INK,ls='--',lw=.85)
    d.set(xscale='log',xlabel='Largest post-C grid change (dB)',ylabel='Empirical CDF (%)',ylim=(-1,104),yticks=[0,25,50,75,100])
    d.text(EPS*1.19,6,'0.005 dB',fontsize=7,ha='left')
    handles=[Line2D([],[],color=C0,marker='o',lw=1.2,ms=4,label='Fundamental'),
       Line2D([],[],color=C1,marker='s',lw=1.2,ms=4,label='Three modes'),
       Line2D([],[],color=INK,marker='o',lw=0,ms=4,mfc='white',label='BPM 2020.03'),
       Line2D([],[],color=INK,marker='o',lw=0,ms=4,label='BPM 2026'),
       Line2D([],[],color=INK,marker='x',lw=0,ms=5,label='FFT F')]
    fig.legend(handles=handles,frameon=False,ncol=5,loc='lower center',bbox_to_anchor=(.52,.011),handletextpad=.45,columnspacing=1.45)
    table(D/(key+'_points.csv'),src);table(D/(key+'_population.csv'),population)
    export(fig,D,key)
if __name__=='__main__':
    paired_boundary();native_grid()
