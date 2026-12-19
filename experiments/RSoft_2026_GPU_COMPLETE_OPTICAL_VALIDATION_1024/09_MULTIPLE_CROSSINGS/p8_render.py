"""Publish data-backed two-column P8 plots. No solver and no fitted curves.
Use --tier F28 for the smaller step and finer transverse mesh after both runs finish.
"""
from p8_common import *
for env in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[env]='1'
os.environ['MPLCONFIGDIR']=str(ROOT/'_mpl_cache')
os.environ['SOURCE_DATE_EPOCH']='1797681600'
import numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter,MultipleLocator
import argparse
DEST=ROOT/'figures'
INK='#122438';TONE='#40516a';BLUE='#15549c';GOLD='#c4550b';TEAL='#007868';VIOLET='#8357ab';ZERO='#c4ccd4'
boards={'G':'G4','V':'variable_radius'}
display={'G':'G4','V':'Variable radius'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.,'axes.labelsize':8.3,'axes.titlesize':9.,
    'axes.labelcolor':INK,'axes.edgecolor':TONE,'axes.linewidth':.65,'axes.titlecolor':INK,'axes.titleweight':'bold',
    'text.color':INK,'xtick.color':TONE,'ytick.color':TONE,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
    'axes.spines.top':False,'axes.spines.right':False,'axes.grid':False,'axes.axisbelow':True,
    'legend.frameon':False,'legend.fontsize':7.5,'legend.handlelength':1.8,'legend.handletextpad':.5,
    'xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.6,'ytick.major.width':.6,
    'mathtext.fontset':'dejavusans','pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
    'svg.hashsalt':'P8-699','path.simplify':False})
def note(ax,letter,caption):
    ax.set_title('('+letter+')   '+caption,loc='left',pad=7)
def axis(ax,band=False):
    ax.grid(axis='y',lw=.38,c='#dfe6ed')
    if band:ax.axhspan(-.005,.005,ec='none',fc='#e7eef3',zorder=-4)
    ax.axhline(0,c=ZERO,lw=.6,zorder=-1)
def col(rows,k):return np.asarray([float(x[k])for x in rows])
def snapshot(paths):return {rooted(p):sha(p) for p in paths}
def export(fig,name,sources,caption,details):
    products={}
    fig.canvas.draw()
    x0,y0,x1,y1=fig.get_tightbbox(fig.canvas.get_renderer()).extents
    w,h=fig.get_size_inches()
    assert min(x0,y0,w-x1,h-y1)>.018,(name,x0,y0,x1,y1,w,h)
    preview=io.BytesIO()
    fig.savefig(preview,format='png',dpi=120,facecolor='white')
    store(DEST/('review_'+name+'.png'),preview.getvalue())
    for ext in ['png','pdf','svg']:
        path=DEST/(name+'.'+ext);stream=io.BytesIO()
        fig.savefig(stream,format=ext,dpi=400 if ext=='png'else 300,facecolor='white')
        store(path,stream.getvalue());products[rooted(path)]=sha(path)
    plt.close(fig)
    assert all(sha(ROOT/p)==v for p,v in sources.items()),'Input changed during rendering'
    frozen={}
    for rel,v in sources.items():
        if rel.startswith('jobs/'):continue
        live=ROOT/rel
        dest=DEST/'data'/(v[:16]+'_'+live.name)
        if not dest.is_file():put(dest,live.read_bytes())
        assert sha(dest)==v
        frozen[rel]=rooted(dest)
    j=dict(name=name,caption=caption,sources=sources,products=products,details=details,
        frozen_tables=frozen,plot_script_sha=sha(Path(__file__)),matplotlib=matplotlib.__version__,numpy=np.__version__)
    save(DEST/(name+'.json'),j)
    print(name,len(sources),'sources',len(products),'formats')
def spacing():
    paths=[ROOT/'fft_spacing_samples.csv.gz',ROOT/'midpoint_phase_diagnostics.csv.gz',ROOT/'midpoint_interference.csv']
    init=snapshot(paths)
    data=[r for r in rows(paths[0])if r['group']in boards and r['tier']=='U'and r['parity']=='even']
    phase=[r for r in rows(paths[1])if r['tier']=='U'and r['scope']=='fund']
    obs=[r for r in rows(paths[2])if r['tier']=='U'and r['scope']=='fund']
    fig,axes=plt.subplots(2,2,figsize=(7.05,5.22),sharey=True)
    fig.subplots_adjust(left=.105,right=.975,bottom=.16,top=.91,hspace=.66,wspace=.16)
    details={}
    for i,b in enumerate(boards):
        series=sorted((r for r in data if r['group']==b),key=lambda r:float(r['shift_um']))
        exact=next(r for r in obs if r['group']==b)
        p=sorted((r for r in phase if r['group']==b),key=lambda r:float(r['relative_odd_phase_increment_deg']))
        gap=float(exact['physical_separation_um'])
        x=col(series,'shift_um');ii=np.argmin(abs(x));assert abs(x[ii])<1e-9
        y=col(series,'fund_interaction_db');g=col(series,'guided_interaction_db')
        assert abs(y[ii]-float(exact['stored_full_interaction_db']))<2.e-11
        upper=axes[0,i];axis(upper,True);upper.axvline(0,c=TONE,lw=.6,ls=':',zorder=1)
        for a,c,label,ls in ((y,BLUE,'Fundamental','-'),(g,GOLD,'Three-mode sum','--')):
            upper.plot(x,a,lw=1.15,c=c,ls=ls,label=label)
            upper.plot(0,a[ii],'o',ms=4,mfc='white',mec=c,mew=1.05,zorder=6)
        ev=' / '.join(map(str,json.loads(exact['events'])))
        note(upper,'ab'[i],display[b]+'   '+ev)
        upper.set(xlabel='Spacing shift (μm)',xlim=(-840,840),xticks=[-800,-400,0,400,800],ylim=(-.105,.111))
        upper.text(.98,.96,'Nominal %.3f mm'%(gap/1000),ha='right',va='top',fontsize=7.3,transform=upper.transAxes,color=TONE)
        lower=axes[1,i];axis(lower,True)
        t=col(p,'relative_odd_phase_increment_deg')
        assert np.all(np.diff(t)>0)and t[0]==0
        for field,c,label,ls in (('all_other_fields_unchanged_db',BLUE,'Stored field','-'),('omit_complement_db',VIOLET,'Mode projection','--'),
                                 ('mode_only_phase_averaged_power_db',TEAL,'Incoherent sum',':')):
            q=col(p,field)
            lower.plot(t,q,lw=1.15,c=c,label=label,ls=ls)
        lower.set(xlim=(0,360),xticks=(0,90,180,270,360),xlabel=r'Added odd-$x$ phase (deg)')
        note(lower,'cd'[i],display[b]+'   Fixed geometry')
        for current in (upper,lower):
            if i==0:current.set_ylabel('Interaction ΔL (dB)')
            current.yaxis.set_major_locator(MultipleLocator(.05))
        details[b]=dict(job=exact['job'],event_pair=ev,nominal_um=gap,n_spacing_samples=len(x),phase_samples=len(t),
            nominal_fund_db=y[ii].item(),guided_db=g[ii].item(),minimum_fund_db=y.min().item(),maximum_fund_db=y.max().item())
    axes[0,0].legend(loc='upper center',bbox_to_anchor=(1.07,-.29),ncol=2,columnspacing=2)
    axes[1,0].legend(loc='upper center',bbox_to_anchor=(1.07,-.29),ncol=3,columnspacing=2)
    export(fig,'P8_01_spacing_and_phase',init,
      '正向标量 U 档，基模入射。上排给出两处相邻交叉的间距扫描，空心标记为实际间距。下排仅在切面改变奇 x 模相位，其余场量保留或投影。ΔL 为联合插损减去两项独立插损，灰带为 ±0.005 dB。相位处理是数值诊断。',details)
def continuous(tier):
    paths=[ROOT/'route699_local_and_continuous.csv',ROOT/'route699_additivity.csv']
    paths+= [JOBS/f'route699_{b}_{tier}/history.csv.gz'for b in boards]
    init=snapshot(paths);ev=cread(paths[0]);totals=cread(paths[1])
    fig,axes=plt.subplots(2,2,figsize=(7.05,4.65),sharex='col',sharey='row',height_ratios=[1.2,1])
    fig.subplots_adjust(left=.105,right=.978,bottom=.19,top=.91,hspace=.32,wspace=.16)
    details={}
    for i,b in enumerate(boards):
        local=sorted([v for v in ev if v['board']==boards[b] and v['tier']==tier],key=lambda r:float(r['center_um']))
        check=next(r for r in totals if r['board']==boards[b] and r['tier']==tier and r['scope']=='fund')
        h=cread(paths[2+i]);x=col(h,'station_um')/1000
        intervals=col(local,'center_um')/1000
        val=col(h,'joint_vs_blank_fund_db')
        direct=col(local,'fund_local_db')
        assert len(direct)==int(check['events'])and abs(direct.sum()-float(check['isolated_sum_db']))<1e-10
        assert abs(val[-1]-float(check['relative_joint_db']))<1.e-10
        upper=axes[0,i];lower=axes[1,i]
        for a in (upper,lower):
            a.grid(axis='y',lw=.38,c='#dfe6ed')
            for event in intervals:a.axvline(event,color='#b1bdc9',lw=.55,ls=':',zorder=1)
        upper.step([x[0],*intervals,x[-1]],[0,*np.cumsum(direct),direct.sum()],where='post',color=GOLD,ls='--',lw=1.25,label='Sum of isolated losses',zorder=3)
        upper.plot(x,val,lw=1.07,c=BLUE,label='Continuous propagation',zorder=4)
        upper.scatter(intervals,np.full(len(intervals),.78),marker='v',s=10,c=TONE,zorder=5,lw=0)
        upper.set(xlim=(0,math.ceil(x[-1]/10)*10),ylim=(-.025,.817))
        upper.xaxis.set_major_locator(MultipleLocator(50));upper.yaxis.set_major_locator(MultipleLocator(.2))
        note(upper,'ab'[i],display[b]+'   '+str(len(local))+' crossings')
        delta=val[-1]-direct.sum()
        upper.text(.97,.095,'ΔL = %+.4f dB'%delta,ha='right',color=TONE,transform=upper.transAxes)
        for k,c,lab in [('odd_x',VIOLET,r'Odd-$x$ mode'),('odd_y',TEAL,r'Odd-$y$ mode')]:
            y=100*col(h,'joint_'+k)
            lower.plot(x,y,color=c,lw=.8,label=lab)
        note(lower,'cd'[i],display[b]+'   Guided modes')
        lower.set(xlabel='Route station (mm)',ylim=(-.1,max(3.,100*max(col(h,'joint_odd_x').max(),col(h,'joint_odd_y').max())*1.05)))
        if i==0:
            upper.set_ylabel('Excess loss (dB)');lower.set_ylabel('Launched power (%)')
        details[b]=dict(job=check['job'],event_ids=[r['event']for r in local],event_stations_mm=intervals.tolist(),
            joint_db=val[-1].item(),local_sum_db=direct.sum().item(),interaction_db=delta.item(),stations=len(h))
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.54,.044),ncol=2,columnspacing=2.)
    fig.legend(*axes[1,0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.54,.001),ncol=2,columnspacing=2.)
    export(fig,'P8_02_continuous_699_'+tier,init,
      '第 699 路正向标量 '+tier+' 档。上排比较相对于同路径去交叉臂空白的基模联合插损与独立交叉插损阶梯和，三角符号标出事件位置。下排为连续传播沿线两支奇模占入射功率的比例。',details)
def outputs(tier):
    paths=[JOBS/f'route699_{b}_{tier}/end_fields.npz'for b in boards]
    init=snapshot(paths)
    details={};images=[]
    for b,path in zip(boards,paths):
        with np.load(path)as d:
            a=d['axis_um'];dx=float(np.diff(a)[0])
            assert np.allclose(np.diff(a),dx)
            p0,p1=[np.abs(d[k])**2/dx**2 for k in ('blank','joint')]
            power=[v.sum().item()*dx*dx for v in (p0,p1)]
            assert min(power)>0 and max(power)<=1+1e-7
            clip=(abs(a)<11.5);ix=a[clip];bbox=[ix[0]-dx/2,ix[-1]+dx/2]*2
            images.append(([p[np.ix_(clip,clip)] for p in (p0,p1,p1-p0)],bbox))
            details[b]=dict(tier=tier,dx_um=dx,entire_window_power_blank=power[0],entire_window_power_joint=power[1],
                         quantity='abs(cell-weighted field)**2 / dx**2; difference = joint minus blank; no renormalization')
    fig,axes=plt.subplots(2,3,figsize=(7.05,4.96),sharex=True,sharey=True)
    fig.subplots_adjust(left=.091,right=.978,bottom=.24,top=.925,hspace=.22,wspace=.16)
    vmax=math.ceil(max(p.max()for v,_ in images for p in v[:2])*1e3)/1e3
    dv=math.ceil(max(abs(v[2]).max()for v,_ in images)*1e3)/1e3
    for i,b in enumerate(boards):
        data,extent=images[i]
        for j,p in enumerate(data):
            ax=axes[i,j]
            if j<2:im=ax.imshow(p,origin='lower',extent=extent,interpolation='nearest',cmap='viridis',vmin=0,vmax=vmax)
            else:diff=ax.imshow(p,origin='lower',extent=extent,interpolation='nearest',cmap='RdBu_r',norm=TwoSlopeNorm(vcenter=0,vmin=-dv,vmax=dv))
            ax.add_patch(Rectangle((-3.5,-3.5),7,7,fill=False,lw=.65,ls='--',ec='white'if j<2 else INK))
            ax.set(xticks=[-10,-5,0,5,10],yticks=[-10,-5,0,5,10])
            if i==1:ax.set_xlabel('x (μm)')
            if j==0:ax.set_ylabel('y (μm)')
            note(ax,'abcdef'[i*3+j],(display[b]+' blank',display[b]+' joint','Joint − blank')[j])
    for j,(imv,rect,label)in enumerate([(im,[.125,.088,.49,.021],r'Power density per unit input (μm$^{-2}$)'),
                    (diff,[.706,.088,.249,.021],r'Difference (μm$^{-2}$)')]):
        cb=fig.colorbar(imv,cax=fig.add_axes(rect),orientation='horizontal')
        cb.set_label(label,labelpad=1.8);cb.ax.tick_params(labelsize=7.1,pad=1.7)
        if j:cb.set_ticks([-dv,0,dv])
    export(fig,'P8_03_exit_fields_699_'+tier,init,
      '第 699 路正向标量 '+tier+' 档末端场。左列为同路径空白，中列保留全部交叉臂，右列为二者的功率密度差。虚线为 7 μm × 7 μm 端面芯区。全图以同一入射功率归一，保留原网格采样。',details)
def main():
    args=argparse.ArgumentParser();args.add_argument('--tier',default='M',choices=['C','M','D','MW','F28'])
    args.add_argument('--route-only',action='store_true')
    a=args.parse_args();DEST.mkdir(exist_ok=True)
    if not a.route_only:spacing()
    continuous(a.tier);outputs(a.tier)
    listings=[]
    for p in sorted(DEST.glob('P8*.json')):
        f=jread(p);listings.append(dict(name=f['name'],caption=f['caption'],plot_script_sha=f['plot_script_sha'],
             source_hashes=f['sources'],products=f['products'],frozen_tables=f.get('frozen_tables',{}),metadata=rooted(p)))
    table(DEST/'figure_index.csv',listings)
if __name__=='__main__':main()
