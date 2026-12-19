"""Audit only FullWAVE scalar .tmn timeseries. No DFT, phasor, or port power recovery.
The direct 150 um run and 300 um prefix must agree before the intermediate 225 um
sample series is usable. All traces at the 225 um stop remain labelled DERIVED.
"""
from angle_revision import *
from crossing_replay import fd_pair, np
import sys
BASE='a60_g0.24_baseline';LONG='a60_g0.24_time_2';ROLES=('control','pair')
WD=D/'time225';TARGETS={150:BASE,225:CASE,300:LONG}
def package():
    base={(r['case_id'],r['role']):r for r in rows(X/'P3_roles.csv') if r['case_id']in TARGETS.values()}
    rev={(r['case_id'],r['role']):r for r in rows(A/'launch_revision.csv')if r['source']=='P3'}
    states=active();deps=[];jobs={};checks=[];old={}
    for r in rows(D/'crossing_329_raw_pair_replay.csv'):
        if r['case_id']==CASE:old=r
    for role in ROLES:
        src={ct:(X/base[k,role]['relative_ind']).read_bytes()for ct,k in TARGETS.items()}
        for ct,b in src.items():
            assert sha(b)==base[TARGETS[ct],role]['sha256']
            assert b.replace(('fdtd_stop_time = %d.0\n'%ct).encode(),b'fdtd_stop_time = 225.0\n')==src[225]
        assert old[role+'_ind_sha256']==sha(src[225])
        f=CR['p3']/old[role+'_dir']/'out.tmn';assert sha(f)==old[role+'_monitor_sha256']
        jobs[225,role]=f
        for ct in (150,300):
            r=rev[TARGETS[ct],role];t=r['task'];st,j=states[t];folder=ROOT/j['cwd']
            modified=HEADER+full_body(src[ct])
            assert (folder/'design.ind').read_bytes()==modified and r['gl_design_sha']==sha(modified)
            assert j['physical_input_key']==r['physical_key']
            assert j['cmd']==['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
            aux=uid({p.name:sha(p) for p in folder.glob('mode_*.m??')})
            assert aux==base[CASE,role]['auxiliary_set_sha256']
            deps.append(t);jobs[ct,role]=folder/'out.tmn'
            checks.append(dict(id=t,role=role,ct_um=ct,legacy_ind_sha=sha(src[ct]),requested_ind_sha=sha(modified),
                   fields_manifest_sha=aux,source_ind_225_legacy_sha=sha(src[225]),source_ind_225_hypothetical_GL_sha=sha(HEADER+full_body(src[225])),
                   archived_225_monitor_sha=old[role+'_monitor_sha256'],active_dir=j['cwd']))
    assert len(deps)==len(set(deps))==4
    return deps,jobs,checks
def register():
    deps,_,checks=package()
    WD.mkdir(exist_ok=True)
    spec=dict(id=TRUNCATE,lane='post',cmd=['python','-B','../time225.py','--measure'],cwd=WD.relative_to(ROOT).as_posix(),
              expects=['validation.json','windows.csv','port_gates.csv']+['derived_'+x+'_tmn_prefix.txt' for x in ROLES],
              priority=15.,ram=170,threads=1,timeout=360,deps=deps)
    target=D/'time225.queue.jsonl'
    txt=json.dumps(spec,separators=(',',':'))+'\n'
    if target.exists():assert target.read_text()==txt
    else:
        jwrite('time225/plan.json',dict(spec=spec,checks=checks))
        temp=target.with_suffix('.tmp')
        temp.write_bytes(txt.encode());os.replace(temp,target)
    print(spec)
def load(path):
    raw=path.read_bytes().splitlines(keepends=True)
    header=[tuple(map(int,x.split(b':',1)[1].split())) for x in raw[:3]]
    values=np.loadtxt(path,skiprows=3)
    assert len(values)+3==len(raw) and values.shape[1]==1+len(header[0]) and np.all(np.isfinite(values)) and np.all(np.diff(values[:,0])>0)
    return raw,header,values
def evaluate(times,raws):
    out=[];gates=[]
    for source,ct in times:
        data=raws[source,ct]
        for scheme,width,prior in [('fractional_82_to_100_percent',None,None),('fixed_27um',27.,25.5)]+[(f'fixed_{n}_periods',n*1.31,n*1.31)for n in (8,12,16,20,24,32)]:
            bounds=None if width is None else [(ct-width,ct),(ct-width-prior,ct-width)]
            vals=fd_pair(*data,[],bounds)
            out.extend(dict(series=source,target_ct_um=ct,window=scheme,**r)for r in vals)
            p2=[v for v in vals if v['port']=='P2'and v['mode']=='fund']
            assert [v['distance_um']for v in p2]==[8,10,12]
            y=[v['relative_il_db']for v in p2]
            span=max(y)-min(y) if None not in y else None
            change=max(v['il_tail_change_db']for v in p2)if span is not None else None
            z=dict(series=source,target_ct_um=ct,window=scheme,il_8_db=y[0],il_10_db=y[1],il_12_db=y[2],
                   span_db=span,max_tail_change_db=change,incident_and_three_plane_pass=span is not None and span<=.005,
                   span_and_tail_pass=span is not None and max(span,change)<=.005)
            gates.append(z)
    for item in gates:
        for ct in (150,225):
            if ct>=item['target_ct_um'] or 'GL' not in item['series']:continue
            base=next(x for x in gates if x['target_ct_um']==ct and 'GL' in x['series'] and x['window']==item['window'])
            changes=[]
            for m in (8,10,12):
                k=f'il_{m}_db'
                x=(item[k]-base[k])if None not in (item[k],base[k]) else None
                item[f'change_from_{ct}_plane_{m}_db']=x
                if x is not None:changes.append(abs(x))
            item[f'all_plane_time_comparison_pass_from_{ct}']=len(changes)==3 and max(changes)<=.005
    return out,gates
def main(preview):
    _,jobs,checks=package()
    paths={('2020_local_direct',225):[jobs[225,r] for r in ROLES],('2026_GL_direct',150):[jobs[150,r]for r in ROLES]}
    times=list(paths);prefix=[]
    for role in ROLES:
        old,h225,t225=load(jobs[225,role])
        short,h150,t150=load(jobs[150,role])
        assert h225==h150
        if preview:continue
        raw,h300,t300=load(jobs[300,role]);assert h150==h300
        n=int(np.sum(t300[:,0]<=225));m=int(np.sum(t300[:,0]<=150));assert n>m
        for ct in (150,300):
            f=jobs[ct,role];q=next(t for t in checks if t['ct_um']==ct and t['role']==role)
            report=jread(f.parent/'task.json')
            assert report['state']=='COMPLETED' and report['id']==q['id']
            assert sha(f)==report['outputs']['out.tmn'] and report['inputs']['design.ind']==q['requested_ind_sha']
            q.update(monitor_sha=sha(f),receipt_sha=sha(f.parent/'task.json'))
        cut=WD/('derived_'+role+'_tmn_prefix.txt')
        cut.write_bytes(b''.join(raw[:n+3]))
        exact=np.array_equal(t300[:m],t150);axmatch=np.array_equal(t300[:m,0],t150[:,0])
        maxerr=float(np.max(abs(t300[:m,1:]-t150[:,1:])))if axmatch else None
        prefix.append(dict(role=role,n150=m,n225=n,direct150_samples=len(t150),old225_samples=len(t225),
            n300=len(t300),ct_last_225=float(t300[n-1,0]),ct_next=float(t300[n,0]),derived_sha256=sha(cut),
            equal_150_all_columns=exact,equal_150_bytes=short==raw[:m+3],equal_150_axis=axmatch,
            max_150_signal_abs_error=maxerr,equal_225_legacy_time_axis=np.array_equal(t225[:,0],t300[:n,0])))
    if not preview:
        assert WD.resolve()==Path.cwd().resolve()
        paths['2026_GL_DERIVED',225]=[WD/('derived_'+r+'_tmn_prefix.txt') for r in ROLES]
        paths['2026_GL_direct',300]=[jobs[300,r]for r in ROLES];times=list(paths)
    table,gates=evaluate(times,paths)
    frac={str(x['target_ct_um'])+'_'+x['series']:x for x in gates if x['window'].startswith('fractional')}
    legacy=frac['225_2020_local_direct']
    assert abs(legacy['span_db']-.008415024488092782)<1e-11
    if preview:
        print(frac);return
    exact=all(x['equal_150_all_columns']and x['equal_225_legacy_time_axis']for x in prefix)
    passed=all(f['span_and_tail_pass'] and all(y for k,y in f.items() if k.startswith('all_plane_time_comparison'))for k,f in frac.items()if 'GL'in k)
    status='UNRESOLVED' if not exact else 'PARTIALLY_VALIDATED' if passed else 'UNCONVERGED'
    for x in [*table,*gates]:
        x['derived']=x['series']=='2026_GL_DERIVED'
        x['prefix_pass_for_reuse']=exact if x['derived']else None
    cwrite('time225/windows.csv',table);cwrite('time225/port_gates.csv',gates)
    info=dict(utc=utc(),checks=checks,validation=prefix,all_150_samples_equal_and_225_time_axis_matched=exact,
         relative_IL_primary_checks_pass=passed,primary_window=frac,scope='Only recorded scalar .tmn coefficients in a causal prefix. No DFT, complex field, absolute mode power, or directional XT.',
         status=status)
    jwrite('time225/validation.json',info)
    cwrite('time225.science.csv',[dict(id=TRUNCATE,status=status,evidence=(WD/'validation.json').relative_to(ROOT).as_posix(),
         reason='150 μm 全列前缀及 225 μm 时间轴复核。仅作同定义 .tmn 时间窗与三平面诊断，无独立 DFT 或功率标定。')])
    print(status,exact,passed)
if __name__=='__main__':
    if '--register' in sys.argv:register()
    else:main('--measure' not in sys.argv)
