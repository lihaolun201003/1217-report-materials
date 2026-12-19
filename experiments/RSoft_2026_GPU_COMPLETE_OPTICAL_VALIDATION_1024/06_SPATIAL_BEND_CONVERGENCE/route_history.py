"""Phase, power and local excess changes over actual sequential path sections."""
import os,sys,math
for name in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[name]='1'
from aggregate import *
from functools import lru_cache
def wrap(q):return (q+180)%360-180
def matrix(obs,seq,cfg,key):
    import numpy as np
    length=np.cumsum([cfg.get('lead',100)]+[v[0] for v in seq])
    idx=np.searchsorted(obs[:,0],length-1.e-9)
    fw=obs[:,1];g=fw+obs[:,3]+obs[:,4];window=obs[:,2]
    result=[]
    assert len(idx)==len(seq)+1 and idx[-1]<len(obs)
    for j,(L,kx,ky) in enumerate(seq):
        s0,s1=length[j:j+2]
        i,n=idx[j:j+2]
        if i>=n:continue
        dist=math.hypot(kx,ky)
        q=dict(**key,segment=j,begin_um=s0-cfg.get('lead',100),end_um=s1-cfg.get('lead',100),length_mm=L*.001,
           sample_start_error_um=obs[i,0]-s0,sample_end_error_um=obs[n,0]-s1,
           R_mm=1.e-3/dist if dist>1e-14 else None,kx_per_um=kx,ky_per_um=ky,
           input_fund=fw[i],output_fund=fw[n],input_oddX=obs[i,3],input_oddY=obs[i,4],
           output_oddX=obs[n,3],output_oddY=obs[n,4],input_guided=g[i],output_guided=g[n],
           input_window=window[i],output_window=window[n],odd_peak=float(np.max(g[i:n+1]-fw[i:n+1])))
        for label,v in [('fund',fw),('guided',g),('window',window)]:
            q[label+'_raw_change_db']=-10*math.log10(float(v[n]/v[i]))
        for axis,col in [('X',3),('Y',4)]:
            pkey='odd'+axis
            ph0=wrap(obs[i,col+3]-obs[i,5]) if obs[i,col]>=1.e-8 else None
            ph1=wrap(obs[n,col+3]-obs[n,5]) if obs[n,col]>=1.e-8 else None
            q[pkey+'_phase_in_deg']=ph0;q[pkey+'_phase_out_deg']=ph1
            if dist>1.e-14 or L<2000 or n-i<30 or np.min(obs[i:n+1,col])<1.e-5:continue
            x=obs[i:n+1,0]-s0
            phi=np.rad2deg(np.unwrap(np.deg2rad(obs[i:n+1,col+3]-obs[i:n+1,5])))
            slope,intercept=np.polyfit(x,phi,1)
            q[pkey+'_slope_deg_per_um']=slope
            q[pkey+'_beat_um']=360/abs(slope) if abs(slope)>1e-9 else None
            q[pkey+'_advance_deg']=slope*L
            q[pkey+'_phase_fit_max_residual_deg']=np.max(abs((slope*x+intercept)-phi))
            q[pkey+'_phase_fit_rms_deg']=np.sqrt(np.mean((slope*x+intercept-phi)**2))
            q[pkey+'_in_corrected_deg']=wrap(ph0-slope*x[0]);q[pkey+'_out_corrected_deg']=wrap(ph1-slope*(x[-1]-L))
        result.append({k:(v.item() if hasattr(v,'item') else v) for k,v in q.items()})
    return result
def profile_118(f,seq,cfg,t,tag):
    import numpy as np
    start=100+sum(v[0] for v in seq[:6]);cut=math.floor(start-100)
    mask=f[:,0]>=cut
    ids=np.flatnonzero(mask)
    assert f[ids[0],0]==cut
    return [dict(source=tag,grid=t,station_um=r[0],relative_to_bend_um=r[0]-start,
        fundamental=r[1],oddX=r[3],oddY=r[4],guided=r[1]+r[3]+r[4],window=r[2],odd_y_phase_deg=wrap(r[7]-r[5])) for r in f[ids]]
def archive():
    from verify_migration import readmon
    import numpy as np
    src=old();summary=[];tail=[];allrows=[]
    for (name,t),row in src.items():
        if not name.startswith('LZ'):continue
        d=S/row['path'];a=load(d.parent/'input.json')
        assert a['name']==name and a['tier']==t and sha(d/'out.mon')==row['monitor_sha256']
        assert sha(d/'design.ind')==load(d/'execution.json')['design_sha256']
        h=readmon(d/'out.mon');assert h.shape[1]==8
        assert abs(h[-1,1]-float(row['end_fund']))<1.e-10
        b,i=name[1:].split('_')
        item=dict(board=b,route_id=int(i),version='2020.03',tier=t[-1],monitor_sha256=row['monitor_sha256'])
        q=matrix(h,a['sequence'],a['settings'],item)
        summary.append(dict(**item,rows=len(h),segments=len(q),source=str(d)))
        allrows.extend(q)
        if name=='LZ1778_118':
            tail.extend(profile_118(h,a['sequence'],a['settings'],t[-1],'2020.03'))
        print(name,t,len(h),len(q),flush=True)
    assert len(summary)==15 and len(tail)>1000
    dest=Path.cwd();assert dest.is_relative_to(B)
    table(dest/'sections.csv',allrows)
    table(dest/'overview.csv',summary)
    table(dest/'tail118.csv',tail)
    save(dest/'verified.json',dict(n_routes=len(summary),sections=sha(dest/'sections.csv'),tail=sha(dest/'tail118.csv')))
def submit():
    from prepare_migration import queue
    folder=B/'historical_phase';folder.mkdir(exist_ok=True)
    item=dict(id='bfit_historical_routes',lane='post',cmd=['python','-B','../../06_SPATIAL_BEND_CONVERGENCE/route_history.py','--read'],
       cwd=folder.relative_to(R).as_posix(),priority=8.55,threads=1,ram=290,timeout=2400,
       expects=['sections.csv','overview.csv','tail118.csv','verified.json'],deps=[])
    queue(B/'53_history_phase.queue.jsonl',[item])
def tail_analysis(native):
    d=B/'phase118'
    direct={(q['mixed_trial'],q['tier']):q for q in native if q['group']=='tail' and q.get('fund_db')}
    if not direct:return
    profile={r['tier']:r for r in read(d/'historical_input_states.csv')}
    cmp=[];decomp=[]
    for (key,t),q in sorted(direct.items()):
        s=profile[key[0]];same=key[0]==key[1]==t
        for sc in ('fund','guided','window'):
            raw=-10*math.log10(float(q['end_'+sc])/float(q['input_'+sc]))
            start='window' if sc=='window' else sc
            actual=-10*math.log10(float(s['final_'+sc])/float(s[start]))
            cmp.append(dict(task=q['id'],trial=key,amplitudes=key[0],phase_y=key[1],grid=t,scope=sc,full_history=actual if same else None,
               raw_transfer_db=raw,isolated_reference_corrected_db=q[sc+'_db'],matches_original=same,
               same_case_error_db=raw-actual if same else None,readout_status=q['status'],
               launch_error_deg=q['mixed_phase_error_deg'],launch_power_error=q['mixed_power_error'],
               phase_y_in_deg=q['input_y_odd_phase_deg'],output_oddY=q['end_oddY'],evidence=evidence(q)))
    table(d/'native_mixed_tail.csv',cmp)
    for sc in ('fund','guided','window'):
        q={(r['trial'],r['grid']):r for r in cmp if r['scope']==sc}
        for axis,treatments in [('phase',[((a+'M',t),(a+'U',t)) for a in 'MU' for t in 'MU']),
              ('amplitude',[(('M'+p,t),('U'+p,t)) for p in 'MU' for t in 'MU']),
              ('mesh',[((a+p,'M'),(a+p,'U')) for a in 'MU' for p in 'MU'])]:
            for left,right in treatments:
                a=q.get(left);b=q.get(right)
                if not a or not b:continue
                decomp.append(dict(scope=sc,varied=axis,first=a['task'],second=b['task'],
                   change_U_minus_M_db=b['raw_transfer_db']-a['raw_transfer_db'],
                   both_launch_ok=all(float(v['launch_power_error'])<=.0005 and abs(float(v['launch_error_deg']))<=.5 for v in [a,b]),
                   both_readouts_ok=all(v['readout_status']=='PARTIALLY_VALIDATED' for v in [a,b])))
    table(d/'factorial_effects.csv',decomp)
def update(native,done):
    if 'bfit_historical_routes' in done:
        d,m=done['bfit_historical_routes']
        assert sha(d/'sections.csv')==m['outputs']['sections.csv']
        allrows=read(d/'sections.csv')
    else:allrows=[]
    for q in native:
        if q['group']!='whole':continue
        f=P/'analysis_cache'/(q['id']+'_sections.json')
        if f.exists():allrows.extend(load(f))
    table(B/'section_evolution.csv',allrows)
    tail_analysis(native)
if __name__=='__main__':
    if '--read' in sys.argv:archive()
    elif '--submit' in sys.argv:submit()
