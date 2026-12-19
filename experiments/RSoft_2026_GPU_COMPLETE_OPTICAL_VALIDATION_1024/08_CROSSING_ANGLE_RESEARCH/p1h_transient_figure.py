"""Create a data-backed source transient figure. Run from 08 with python -B."""
from p1h_waveform import *
import os,gzip,io,sys
DEST=TIME/'figures'
for env in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[env]='1'
os.environ['MPLCONFIGDIR']=str(TIME/'mpl_cache')
os.environ['SOURCE_DATE_EPOCH']='1797681600'
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
INK='#122438';TONE='#40516a';BLUE='#15549c';GOLD='#c4550b';TEAL='#007868';VIOLET='#8357ab';ZERO='#c4ccd4'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.,'axes.labelsize':8.3,'axes.titlesize':9.,
    'axes.labelcolor':INK,'axes.edgecolor':TONE,'axes.linewidth':.65,'axes.titlecolor':INK,'axes.titleweight':'bold',
    'text.color':INK,'xtick.color':TONE,'ytick.color':TONE,'xtick.labelsize':7.5,'ytick.labelsize':7.5,
    'axes.spines.top':False,'axes.spines.right':False,'axes.grid':False,'axes.axisbelow':True,
    'legend.frameon':False,'legend.fontsize':7.5,'legend.handlelength':1.8,'legend.handletextpad':.5,
    'xtick.major.size':3,'ytick.major.size':3,'xtick.major.width':.6,'ytick.major.width':.6,
    'mathtext.fontset':'dejavusans','pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
    'svg.hashsalt':'P7-Transient','path.simplify':False})
def note(ax,tag,title):
    ax.set_title('('+tag+')   '+title,loc='left',pad=7)
    ax.grid(axis='y',lw=.4,c='#dfe6ed')
def export(fig,folder,name,caption,data,refs):
    folder.mkdir(parents=True,exist_ok=True);source=folder/(name+'_data.csv.gz')
    ss=io.StringIO();w=csv.DictWriter(ss,list(dict.fromkeys(k for row in data for k in row)),lineterminator='\n')
    w.writeheader();w.writerows(data)
    commit(source,gzip.compress(ss.getvalue().encode('utf-8-sig'),compresslevel=6,mtime=0))
    outputs={}
    for fmt,dpi in [('pdf',600),('svg',300),('png',600),('review.png',165)]:
        buf=io.BytesIO();stem=name+'.'+fmt
        fig.savefig(buf,format=fmt.split('.')[-1],dpi=dpi,facecolor='white')
        commit(folder/stem,buf.getvalue());outputs[stem]=sha(folder/stem)
    plt.close(fig)
    record=dict(script=Path(__file__).name,driver_sha=sha(Path(__file__)),data=source.name,source_sha=sha(source),samples=len(data),caption=caption,inputs=refs,outputs=outputs)
    save(folder/(name+'.json'),record)
    print(name,len(data),source)
def blank(make_extended=False):
    jobs=load_jobs();records=[];refs={}
    fig,axs=plt.subplots(2,2,figsize=(7.1,4.5))
    fig.subplots_adjust(left=.112,right=.975,bottom=.213,top=.91,wspace=.29,hspace=.66)
    legends=[Line2D([],[],color=GOLD,lw=1.,label='Default ramp'),Line2D([],[],color=BLUE,lw=1.25,label='157.2 μm ramp'),
        Line2D([],[],color=TONE,lw=.9,ls='--',label='Original stop')]
    if make_extended:legends.append(Line2D([],[],color=TEAL,lw=1.,label='Same ramp, later stop'))
    for col,(angle,h,short)in enumerate([(5,240,705),(10,200,420)]):
        a,b=axs[:,col]
        note(a,'ab'[col],f'{angle}° blank,  h = {h/1000:.2f} μm')
        note(b,'cd'[col],f'{angle}° blank, last 96 periods')
        a.axhline(1,lw=.65,color=ZERO);a.axvline(short,ls='--',lw=.8,color=TONE)
        b.axhspan(-.005,.005,fc='#e8eff4',lw=0);b.axhline(0,lw=.55,color=ZERO)
        groups=[('front',GOLD,.87),('smooth',BLUE,1.25)]
        if make_extended and angle==10:groups.append(('finish',TEAL,1.))
        max_t=0
        for series,c,lw in groups:
            k=f'port_{series}_{angle}_{h}_P1_off';assert jobs[k][0]=='COMPLETED'
            d=ROOT/jobs[k][1]['cwd'];m=jread(d/'meta.json')
            p={item['port']:item for item in m['probes']if item['ordinal']==1}
            t,get,q,flags=scalar(d,k);max_t=max(max_t,float(t[-1]))
            assert flags[p['P1']['net']]==flags[p['P2']['net']]==128
            pin=-get(p['P1']['net']);p2=get(p['P2']['net'])
            own=float(np.nanmedian(pin[t>t[-1]-8*PER]));u=p2/own
            loss=decibels(p2,pin);pos=(t-t[-1])/PER
            valid=np.isfinite(pin)&np.isfinite(p2);tail=pos>=-96
            refs[k]=dict(source=(d/'out.tmn').relative_to(ROOT).as_posix(),sha=q['outputs']['out.tmn'],
                design_sha=q['inputs']['design.ind'],z_pair=[p['P1']['xyz'][2],p['P2']['xyz'][2]],stop=m['ct'],
                mean_span_db=float(np.ptp(loss[tail])),p1_denominator=own,ct_last=float(t[-1]))
            for x0,v0,v1,v2,v3,v4,take in zip(t[valid],pin[valid],p2[valid],u[valid],pos[valid],loss[valid],tail[valid]):
                records.append(dict(id=k,ct=x0,Pin=v0,Pout=v1,normalized_output=v2,periods_from_end=v3,through_dB=v4 if np.isfinite(v4)else None,tail96=bool(take)))
            if series!='finish':
                a.plot(t[valid],u[valid],lw=lw,color=c)
                a.plot(t[-1],u[-1],ls='',marker='o',ms=3.1,c=c)
            b.plot(pos[tail],loss[tail],lw=lw,color=c)
        a.set_xlabel('Time, ct (μm)')
        a.set_ylim(-.045,1.46);a.set_yticks([0,.4,.8,1.2])
        a.set_xlim(0,max_t*1.028)
        a.text(short+.022*max_t,.54,f'{short} μm',color=TONE,fontsize=7.4,ha='left',va='bottom')
        b.set_xlim(-96,0);b.set_xticks([-96,-72,-48,-24,0])
        b.set_xlabel('Periods relative to last sample')
        if angle==5:b.set_ylim(-.41,.35);b.set_yticks([-.4,-.2,0,.2])
        else:b.set_ylim(-.066,.066);b.set_yticks([-.06,-.03,0,.03,.06])
        if not col:
            a.set_ylabel('Normalized output power')
            b.set_ylabel('10 log₁₀ (P₂ / P₁)  (dB)')
    fig.legend(handles=legends,ncol=len(legends),loc='lower center',bbox_to_anchor=(.53,.044))
    fig.text(.54,.024,'Straight guides only. Every trace uses the central plane and an eight-period rolling power average.',
             ha='center',fontsize=7.35,color=TONE)
    export(fig,DEST,'P7_source_transient'+('_extended'if make_extended else ''),
           'P1 and P2 are signed net powers oriented toward +z. Top traces use the median of the last eight averaged input periods. Bottom traces use simultaneous input and output. Absolute power and crosstalk are not inferred.',records,refs)
if __name__=='__main__':blank('--extended'in sys.argv)

