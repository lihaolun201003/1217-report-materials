"""Figure P5a. All line data from actual monitors or a linear phase intervention validated by direct replay."""
from pathlib import Path
import sys,os,json
P=Path(__file__).resolve().parent
os.environ.update(MPLCONFIGDIR=str(P/'analysis_cache'/'mpl'),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
sys.dont_write_bytecode=True
sys.path.insert(0,str(P))
from aggregate import *
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from verify_migration import readmon
C0='#0072B2';C1='#C74719';C2='#008965';C3='#B04C86';INK='#1B2939'
D=P/'figures';D.mkdir(exist_ok=True)
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':8.5,
    'axes.labelsize':8.3,'legend.fontsize':7.5,'axes.linewidth':.7,'pdf.fonttype':42,'ps.fonttype':42,
    'xtick.labelsize':7.7,'ytick.labelsize':7.7,'lines.linewidth':1.4,'svg.fonttype':'none','xtick.major.width':.65,
    'ytick.major.width':.65,'xtick.direction':'in','ytick.direction':'in','axes.labelcolor':INK,
    'xtick.color':INK,'ytick.color':INK,'text.color':INK,'axes.edgecolor':INK})
def annotate(ax,t):
    ax.set_title(t,loc='left',fontweight='bold',fontsize=8.7,pad=6)
    ax.tick_params(top=True,right=True)
    ax.grid(axis='y',lw=.4,c='#DCE3E9')
    ax.set_axisbelow(True)
def export(fig,d,name):
    for ext in ['pdf','svg','png']:
        fig.savefig(d/(name+'.'+ext),dpi=600,facecolor='white')
    fig.savefig(d/(name+'_preview.png'),dpi=155,facecolor='white')
    plt.close(fig)
def core_traces(q,u,f):
    assert sha(Path(q['path']))==q['sha256']
    raw=readmon(Path(q['path']));s=raw[:,0];t=f[:,0]
    z0=u['s0_um'];z1=u['s1_um']
    j0,j1=np.searchsorted(s,[z0,z1])
    idx=(t>=z0-1.e-7)&(t<=z1+1.e-7)
    st=t[idx];angf=np.rad2deg(np.unwrap(np.angle((f[idx,8]+1j*f[idx,11])*np.conj(f[idx,6]+1j*f[idx,9]))))
    bm=np.rad2deg(np.unwrap(np.deg2rad(raw[j0:j1+1,7]-raw[j0:j1+1,5])))
    slope=float(q['slope_deg_per_um'])
    def linear(j,v):return v+slope*(st[j]-s[j0 if j==0 else j1])
    phi=np.interp(st,s[j0:j1+1],bm)
    phi[0]=linear(0,bm[0]);phi[-1]=linear(-1,bm[-1])
    diff=(phi-phi[0])-(angf-angf[0])
    return (st-z0)*.001,diff,raw
def make():
    x=load(P/'phase/421/results.json')
    fft=next(v for v in read(P/'phase_accumulation.csv') if v['source']=='FFT_legacy' and v['tier']=='F' and v['id']==H421)
    assert sha(Path(fft['path']))==fft['sha256']
    f=np.load(fft['path'])['trace']
    data=[r for r in read(P/'phase_accumulation.csv') if r['id']==H421 and r['source']=='BeamPROP_2020.03']
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.25))
    fig.subplots_adjust(left=.093,right=.987,bottom=.095,top=.94,wspace=.28,hspace=.49)
    a,b,c,d=axs.ravel()
    annotate(a,'(a)  Relative phase drift in the straight section')
    src=[]
    for tier,color,style in [('C','#8592A7',':'),('M',C1,'--'),('U',C2,'-.'),('X',C0,'-')]:
        q=next(r for r in data if r['tier']==tier)
        mm,diff,m=core_traces(q,x,f)
        a.plot(mm,diff,style,c=color,label='BPM '+tier,lw=(1.4 if tier=='X' else 1.1))
        if tier=='X':assert abs(diff[-1]-x['phase_change_applied_deg'])<1.e-6
        src.extend(dict(tier=tier,distance_mm=v,phase_drift_deg=w) for v,w in zip(mm,diff))
    table(D/'P5a_drift.csv',src)
    a.set(xlim=(0,30),ylim=(-4,122),xlabel='Distance from first bend group (mm)',ylabel='BPM − FFT F phase drift (°)')
    a.legend(frameon=False,ncol=2,handlelength=2,columnspacing=1.1,loc='upper left',borderaxespad=.3)
    a.annotate('64.90°',xy=(mm[-1],diff[-1]),xytext=(20.4,30),color=C0,arrowprops=dict(arrowstyle='->',color=C0,lw=.7))
    annotate(b,'(b)  Odd-mode power through the last bends')
    s1=x['s1_um'];s2=s1+512.6492133983409;s3=s2+548.9551466601254
    for u,v,col in [(s1,s2,'#EAF2FA'),(s2,s3,'#FCEFE7')]:
        b.axvspan((u-s1)*.001,(v-s1)*.001,color=col,alpha=.85,zorder=-2)
    src=[]
    for obs,title,col,style in [(m,'BPM X',C0,'-'),(f,'FFT F',C1,'--')]:
        station=(obs[:,0]-s1)*.001
        idx=station>=-.2
        xx=station[idx];yy=obs[idx,4]*100
        src.extend(dict(model=title,s_mm=v,odd_percent=w) for v,w in zip(xx,yy))
        b.plot(xx,yy,style,label=title,c=col,lw=1.25)
    b.set(xlim=(-.18,1.18),xlabel='Distance from second bend group (mm)',ylabel='Y-odd power (% of input)')
    b.set_ylim(0,b.get_ylim()[1]*1.17)
    b.legend(frameon=False,ncol=2,loc='upper left',handlelength=2,columnspacing=1.3)
    table(D/'P5b_odd.csv',src)
    annotate(c,'(c)  Mixed-field phase intervention')
    scanfile=P/'phase/421/phase_response.csv';assert sha(scanfile)==x['response_sha256']
    raw=read(scanfile);angles=np.array([float(r['phase_shift_deg']) for r in raw])
    for k,col,label in [('fund_db',C1,'Fundamental'),('guided_db',C0,'Three modes')]:
        values=np.array([float(r[k]) for r in raw])
        m0=x['nominal'][k];m1=x['corrected_hypothesis'][k]
        c.plot(angles,values,color=col,label=label)
        c.plot([0],[m0],'o',c=col,markersize=4.5,mec='white',mew=.5)
        c.plot([x['phase_change_applied_deg']],[m1],'s',c=col,markersize=4.4,mec='white',mew=.6)
    c.axvline(0,ls=':',lw=.8,color=INK,zorder=0)
    c.axvline(x['phase_change_applied_deg'],ls='--',lw=.7,color=INK,zorder=0)
    c.set(xlim=(-180,180),ylim=(.065,.59),xticks=[-180,-90,0,90,180],xlabel='Y-odd phase shift at last bends (°)',ylabel='FFT excess loss (dB)')
    c.legend(frameon=False,ncol=2,loc='upper center',columnspacing=.9,handlelength=1.5)
    c.annotate('+64.90°',xy=(x['phase_change_applied_deg'],x['corrected_hypothesis']['fund_db']),xytext=(74,.31),fontsize=7.5,
            arrowprops=dict(arrowstyle='->',color=INK,lw=.7))
    annotate(d,'(d)  Cross-method difference')
    rows=[r for r in read(P/'phase_interventions.csv') if r['scope'] in SC]
    assert len(rows)==4
    d.set_yscale('log')
    x0=np.arange(4)
    for i,(field,color,label) in enumerate([('original_gap',C1,'Original'),('rotated_gap',C0,'After shift')]):
        yy=[abs(float(q[field])) for q in rows]
        d.scatter(x0+(-.11 if not i else .11),yy,c=color,label=label,s=27,marker='o' if not i else 's',edgecolor='white',lw=.5,zorder=3)
    for j,q in enumerate(rows):
        d.plot([j-.11,j+.11],[abs(float(q[k])) for k in ['original_gap','rotated_gap']],c='#72859A',lw=1,zorder=1)
    d.axhline(.005,c=C2,lw=.9,ls='--')
    d.text(1.1,.00565,'0.005 dB',fontsize=7,c=C2)
    d.set(xlim=(-.47,3.47),ylim=(1.e-4,1.),ylabel='Absolute difference (dB)',xticks=x0)
    d.set_xticklabels(['209\nFund.','209\nThree','421\nFund.','421\nThree'])
    d.legend(frameon=False,loc='upper left',borderaxespad=.35,ncol=2,columnspacing=.9,handlelength=1.)
    export(fig,D,'Fig_P5_phase_memory')
    save(D/'P5_phase_sources.json',dict(fig='Fig_P5_phase_memory',source_script=sha(Path(__file__)),
       source_a=sha(D/'P5a_drift.csv'),source_b=sha(D/'P5b_odd.csv'),source_c=sha(scanfile),source_d=sha(P/'phase_interventions.csv'),
       original_native='RSoft BeamPROP 2020.03 archive',FFT_F='Independent scalar archive plus 2026 recomputation',profile='Signed phase accumulation from native monitors and FFT amplitudes'))
if __name__=='__main__':make()
