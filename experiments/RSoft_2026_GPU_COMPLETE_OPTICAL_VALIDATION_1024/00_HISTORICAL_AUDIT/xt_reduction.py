"""Through power and power in the monitored neighbor remain distinct observables."""
from audit_common import *
for env in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[env]='1'
import numpy as np
def db(p):return float(10.*np.log10(p)) if p is not None and p>0 and math.isfinite(p) else None
def diff(x,y):return float(x-y) if x is not None and y is not None else None
def read(p):
    header=[]
    with p.open('rt',encoding='ascii',errors='replace') as f:
        for i,line in enumerate(f):
            if re.match(r'^\s*[-+]?(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?\s',line):break
            header.append(line)
    assert sum('FILE_POWER' in l for l in header)==1
    v=np.loadtxt(p,skiprows=i)
    assert v.ndim==2 and v.shape[1]==11 and np.isfinite(v).all()
    assert v[0,0]==0 and (np.diff(v[:,0])>0).all() and v[:,[1,2,3,4,8,9,10]].min()>=0
    return v
def compare(control,live):
    assert np.array_equal(control[:,0],live[:,0])
    assert abs(live[0,1]-control[0,1])<1e-5
    denom=control[-1,[1,3,4]].sum()
    inbound=live[0,[1,3,4]].sum();launch=control[0,[1,3,4]].sum()
    assert min(denom,inbound,launch)>0
    tail=live[:,0]>=live[-1,0]-min(25.,live[-1,0]*.1)
    p=live[:,[1,3,4]].sum(1);q=control[:,[1,3,4]].sum(1)
    assert min(p[tail].min(),q[tail].min())>0
    il=-10*np.log10(p[tail]/q[tail])
    il0=-10*np.log10(live[tail,1]/control[tail,1])
    stats=dict(n_samples=len(live),z_end=float(live[-1,0]),input_guided=float(inbound),control_input_guided=float(launch),
        input_fund=float(live[0,1]),input_window=float(live[0,2]),through_guided_db=float(il[-1]),through_fund_db=float(il0[-1]),
        guided_span_db=float(np.ptp(il)),fund_span_db=float(np.ptp(il0)),window_peak=float(live[:,2].max()),
        output_power_residual=float(live[-1,2]-p[-1]-sum(live[-1,8:11])),maximum_primary_over_window=float(np.max(p-live[:,2])),
        legacy_guide_normalization_db=db(live[-1,8:11].sum()/denom))
    for label,s in (('fund',slice(8,9)),('guided',slice(8,11))):
        a=live[:,s].sum(1)/inbound;b=control[:,s].sum(1)/launch
        floor=max(np.max(b[tail]),np.ptp(a[tail]))
        margin=db(a[-1]/floor) if floor>0 else None
        valid=margin is not None and margin>=10 and inbound>.997 and live[0,1]>.997
        samp={'relative_monitor_db':db(a[-1]),'control_monitor_db':db(b[-1]),'control_floor_db':db(floor),
             'signal_over_control_db':margin,'tail_peak_to_peak':float(np.ptp(a[tail])),
             'screen':bool(valid),'through_normalized_fraction':float(a[-1]),'receiver_power':float(live[-1,s].sum())}
        stats.update({label+'_'+k:v for k,v in samp.items()})
    return stats
def measure(folder):
    assert folder.resolve().is_relative_to(D/'xt_recovery')
    spec=jread(folder/'pair.json')
    assert [e['active'] for e in spec]==[False,True]
    streams=[];archive=[];evidence=[]
    for r in spec:
        d=D.parent/r['cwd']
        receipt=jread(d/'task.json')
        assert receipt['state']=='COMPLETED' and receipt['rc']==0 and receipt['id']==r['id']
        assert sha(d/'design.ind')==r['deck_sha']
        for f,h in r['basis_sha'].items():assert sha(d/f)==h
        for f in ('out.mon','out.fld'):assert sha(d/f)==receipt['outputs'][f]
        streams.append(read(d/'out.mon'));evidence.append(dict(id=r['id'],sha256=receipt['outputs']['out.mon'],terminal=receipt['outputs']['out.fld']))
        if r['previous']:
            path=Path(r['previous']['path'])/'out.mon'
            assert sha(path)==r['previous']['monitor_sha']
            archive.append(read(path))
    stats=compare(*streams)
    assert abs(stats['z_end']-spec[0]['length_um'])<=spec[0]['dz']+.1
    regression={}
    if archive:
        assert len(archive)==2
        legacy=compare(*archive)
        for k in ('through_guided_db','through_fund_db','guided_relative_monitor_db','fund_relative_monitor_db','guided_control_monitor_db','input_guided'):
            regression[k]=diff(stats[k],legacy[k])
    jwrite(str((folder/'analysis.json').relative_to(D)),dict(utc=utc(),parameters=spec[0],evidence=evidence,values=stats,delta_2026_vs_archive=regression,definition='Receiver file-mode power over actual three-mode incident power, matched inactive neighbor. Local forward projection only.'))
    print(spec[0]['group'],stats['guided_relative_monitor_db'],stats['guided_control_floor_db'],regression)
def summarize():
    rows_out=[];groups={};regression=[];sci=[];sensitivity=[]
    for path in sorted((D/'xt_recovery').glob('compare_*/analysis.json')):
        if not (path.parent/'task.json').is_file():continue
        receipt=jread(path.parent/'task.json')
        if receipt['state']!='COMPLETED':continue
        assert sha(path)==receipt['outputs']['analysis.json']
        x=jread(path);q=x['parameters'];data=x['values']
        r={k:q[k] for k in ('group','case','description','dx','dz','pad','pade','mode','board','length_um','source','other','separation_um','reversed_arm','angle','role')}
        r.update(**data,evidence=path.relative_to(D.parent).as_posix())
        groups[q['case'],q['description']]=r
        rows_out.append(r)
        if x['delta_2026_vs_archive']:regression.append(dict(group=r['group'],**x['delta_2026_vs_archive']))
    for key,q in groups.items():
        for tag in {'norm_f':['norm_m'],'norm_m':['norm_c','old_m'],'norm_w':['norm_m','old_w'],'norm_p1':['norm_m','file_p1'],'file_p1':['old_p1'],'norm_p2':['norm_p1']}.get(q['description'],[]):
            other=groups.get((q['case'],tag))
            if other:
                z=dict(case=q['case'],prior=tag,after=q['description'])
                for scope in ('guided','fund'):
                    z[scope+'_delta_db']=diff(q[scope+'_relative_monitor_db'],other[scope+'_relative_monitor_db'])
                    z[scope+'_il_change_db']=diff(q['through_'+scope+'_db'],other['through_'+scope+'_db'])
                sensitivity.append(z)
        entries=[groups.get((q['case'],t)) for t in ('norm_c','norm_m','norm_f')]
        stable=all(r and r['guided_screen'] for r in entries)
        if stable:
            spread=float(np.ptp([r['guided_relative_monitor_db'] for r in entries]))
            stable=spread<=1.
        else:spread=None
        q['norm_mcf_spread_db']=spread
        admissible=(stable and q['description'] in ('norm_c','norm_m','norm_f') and not q['reversed_arm'] and q['guided_screen'])
        q['local_conditional_db']=q['guided_relative_monitor_db'] if admissible else None
        q['route_absolute_db']=None
        if not q['guided_screen'] or q['reversed_arm']:status='UNRESOLVED'
        elif q['description'] in ('norm_c','norm_m','norm_f') and spread is not None and not stable:status='UNCONVERGED'
        else:status='PARTIALLY_VALIDATED'
        q['status']=status
        for ident in [f'audit_xt_{q["group"]}0',f'audit_xt_{q["group"]}1',f'audit_xt_compare_{q["group"]}']:
            sci.append(dict(id=ident,status=status,evidence='00_HISTORICAL_AUDIT/xt_local_pairs.csv',
               reason='正向局部投影与空白对照，仅作诊断。反向传播、发射、端口或分辨率限制见逐项表。'))
    for name,data in [('xt_local_pairs.csv',rows_out),('xt_legacy_to_2026.csv',regression),('xt_sensitivity.csv',sensitivity),('xt.science.csv',sci)]:
        if data:cwrite(name,data)
    print('pairs',len(rows_out),Counter(q['status'] for q in rows_out))
if __name__=='__main__':
    if '--pair' in sys.argv:measure(Path.cwd())
    else:summarize()
