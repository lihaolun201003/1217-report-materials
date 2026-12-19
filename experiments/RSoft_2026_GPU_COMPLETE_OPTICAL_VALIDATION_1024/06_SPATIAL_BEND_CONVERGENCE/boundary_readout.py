"""Pair equal-width native windows, and compare matched propagation histories within each window."""
from aggregate import *
import json
LAYERS={'M':(24,0),'ftbc':(24,0),'pml':(24,2.5),'pml24explicit':(24,2.5),'pml5':(24,5),'pml75':(24,7.5),
    'wide':(30,0),'ftbc30':(30,0),'pml30thin':(30,2.5),'pmlWide5':(30,5),'pmlWide':(30,7.5),
    'W36':(36,0),'ftbc36':(36,0),'pml36thin':(36,2.5),'pml36mid':(36,5),'pml36':(36,7.5),
    'W48':(48,0),'ftbc48':(48,0),'pml48thin':(48,2.5),'pml48mid':(48,5),'pml48':(48,7.5)}
STBC={24:'M',30:'wide',36:'W36',48:'W48'}
def info(q,r):
    assert val(q,'dx_um')==.25 and val(q,'dz_um')==1
    pad,L=LAYERS[q['tier']]
    assert val(q,'pad_um')==pad
    raw=json.loads(q['reported_transverse_meshes'])
    assert raw==json.loads(r['reported_transverse_meshes'])
    N=round(2*pad/.25)+1;Nfull=N+round(2*L/.25)
    assert list(map(int,raw[0]))==[N,N] and list(map(int,raw[-1]))==[Nfull,Nfull],(q['id'],N,Nfull,raw)
    if L>0:assert q['bc']=='BC_PML'
    if q['tier'].startswith('ftbc'):assert q['bc']=='BC_FTBC'
    if q['tier']==STBC[pad]:assert q['bc']=='BC_STBC'
    if L>0 and q['tier']!='pml':assert val(q,'pml_width_um')==L
    return dict(guide=q['name'],tier=q['tier'],half_window_um=pad,bc=q['bc'],nominal_pml_um=L,default_pml=q['tier']=='pml',
       inner_n=N,reported_n=Nfull,extra_cells_per_side=(Nfull-N)//2,ref_drift_db=r['reference_drift_db'],
       native_id=q['id'],native_status=q['status'],evidence=evidence(q),reference_evidence=evidence(r),
       solver_log_sha256=q['log_sha256'],monitor_sha256=q['monitor_sha256'])
def track(a,b):
    import numpy as np
    lines=[]
    for q in (a,b):
        f=R/q['trace_path'];assert sha(f)==q['trace_sha256']
        with np.load(f) as obs:
            x=obs['monitor'];y=obs['straight']
        assert np.array_equal(x[:,0],y[:,0])
        def power(w):return np.stack((w[:,1],w[:,1]+w[:,3]+w[:,4],w[:,2]),axis=1)
        xx,yy=power(x),power(y)
        z=-10*np.log10((xx/xx[0])/(yy/yy[0]))
        assert max(abs(z[-1,i]-val(q,k+'_db')) for i,k in enumerate(['fund','guided','window']))<1e-5
        lines.append((x[:,0],z,xx,yy))
    s,u,p0,r0=lines[0];t,v,p1,r1=lines[1]
    assert np.array_equal(s,t)
    data=[]
    for j,sc in enumerate(('fund','guided','window')):
        diff=u[:,j]-v[:,j]
        # Avoid declaring a one-sample crossing to be a sustained discrepancy.
        threshold=abs(diff)>EPS
        starts=np.flatnonzero(np.diff(np.r_[False,threshold].astype(int))==1)
        ends=np.flatnonzero(np.diff(np.r_[threshold,False].astype(int))==-1)
        sustained=[i for i,k in zip(starts,ends) if s[k]-s[i]>=40]
        h=int(np.argmax(abs(diff)))
        dp=p0[:,j]-p1[:,j];dr=r0[:,j]-r1[:,j]
        data.append(dict(guide=a['name'],scope=sc,tier=a['tier'],reference=b['tier'],
           first_40um_difference_over005_um=s[sustained[0]] if sustained else None,
           first_40um_location='first_bend' if sustained and s[sustained[0]]<2701.334816434069 else ('second_or_exit' if sustained else None),
           peak_abs_db=abs(diff[h]),peak_position_um=s[h],terminal_db=diff[-1],peak_device_power_gap=max(abs(dp)),
           peak_straight_power_gap=max(abs(dr)),duration_above_005_um=np.sum(np.diff(s)*threshold[:-1]),
           monitor_step_max_um=max(np.diff(s)),aligned_samples=len(s),trace_sha256=a['trace_sha256'],reference_trace_sha256=b['trace_sha256']))
    return [{k:(v.item() if hasattr(v,'item') else v) for k,v in r.items()} for r in data]
def update(n):
    refs={q['id']:q for q in n}
    data={(q['name'],q['tier']):q for q in n if q['group']=='device' and q.get('fund_db') and q['tier'] in LAYERS}
    output=[];tracks=[];available=[];spans=[]
    for t,(pad,w) in LAYERS.items():
        x=data.get(('V450',t));r=data.get(('V450',STBC[pad]))
        available.append(dict(guide='V450',tier=t,window_um=pad,pml_um=w,available=bool(x),reference_available=bool(r),
            complete_native_pair=bool(x and r),native_id=x['id'] if x else None))
    for (name,t),q in data.items():
        row=info(q,refs[q['reference']]);pad=row['half_window_um']
        baseline=data.get((name,STBC[pad]));primary=data.get((name,'M'))
        for sc in ('fund','guided','window'):
            c=sc+'_db';loss=val(q,c);d=sub(loss,val(baseline,c))
            output.append(dict(**row,scope=sc,loss_db=loss,base_STBC=STBC[pad],base_loss_db=val(baseline,c),
               minus_same_window_STBC_db=d,minus_STBC24_db=sub(loss,val(primary,c)),
               over005=abs(d)>EPS if d is not None else None,reference_id=baseline['id'] if baseline else None))
        if name=='V450' and baseline and q['tier']!=baseline['tier']:
            tracks.extend(track(q,baseline))
    for pad in STBC:
        for sc in ('fund','guided','window'):
            block=[q for q in output if q['guide']=='V450' and q['half_window_um']==pad and q['scope']==sc]
            pml=[r for r in block if r['bc']=='BC_PML']
            x=[q['loss_db'] for q in pml]
            offsets=[abs(q['minus_same_window_STBC_db']) for q in pml if q['minus_same_window_STBC_db'] is not None]
            if block:
                spans.append(dict(half_window_um=pad,scope=sc,pml_width_count=len(set(r['nominal_pml_um'] for r in pml)),
                     all_tested=len(set(r['nominal_pml_um'] for r in pml))==3 and bool(offsets),
                     pml_spread_db=max(x)-min(x) if len(x)>1 else None,
                     max_abs_pml_vs_STBC_db=max(offsets) if offsets else None,STBC_FTBC_difference_db=next(
                        (q['minus_same_window_STBC_db'] for q in block if q['bc']=='BC_FTBC'),None)))
    table(P/'boundary_measurements.csv',output)
    table(P/'boundary_trace_comparison.csv',tracks)
    table(P/'boundary_summary.csv',spans)
    table(P/'boundary_coverage.csv',available)
if __name__=='__main__':update(native())
