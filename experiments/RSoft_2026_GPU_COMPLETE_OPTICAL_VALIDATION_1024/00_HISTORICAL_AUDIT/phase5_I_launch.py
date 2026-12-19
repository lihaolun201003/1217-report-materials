"""Registered correction of the original Phase 5 I scalar 10.47531384 degree surrogate.
Preserve the nominal projected widths. Never interpret unverified odd inputs as a mode transfer.
"""
from audit_common import *
from oblique import fixed
import shutil
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
import numpy as np
I=P/'I_directional_crossing_crosstalk'
R=D.parent;HERE=D/'I_bpm'
def raw(key):
    f,=list((I/'native'/key).glob('*/*/design.ind'));folder=f.parent
    result=jread(folder/'result.json');m=jread(folder/'case.json')
    for nm in ['design.ind','out.mon','out.fld','basis0.dat','basis1.dat','basis2.dat']:assert result['sha256'][nm]==sha(folder/nm)
    assert result['success']and m['angle_deg']==10.47531384
    return folder,m,result
def submit():
    plan=[];jobs=[]
    for mode in (0,1):
        for scenario in ('coarse','base','fine','step','window','pade'):
            for role in ('blank','crossing'):
                key=f'bpm_m{mode}_{scenario}_{role}'
                supplemental=mode==1 and scenario not in ('coarse','base','fine')
                source,meta,res=raw(key.replace('m1_','m0_')if supplemental else key)
                original=(source/'design.ind').read_bytes()
                intermediate=original.replace(b'launch_file = basis0.dat',b'launch_file = basis1.dat') if supplemental else original
                assert intermediate.count(f'launch_file = basis{mode}.dat'.encode())==1
                deck=f'launch_type = LAUNCH_FILE\nlaunch_file = basis{mode}.dat\n'.encode()+intermediate
                prior=None
                if mode and scenario in ('base','fine'):
                    p,_,_=raw(key.replace('m1_','m1g_'))
                    assert (p/'design.ind').read_bytes()==deck
                    prior=str(p)
                name='audit_I_'+key
                d=HERE/name;fixed(d/'design.ind',deck)
                for m in range(3):
                    f=f'basis{m}.dat'
                    h=sha(source/f)
                    cached=HERE/'library'/h
                    fixed(cached,(source/f).read_bytes())
                    if not(d/f).exists():
                        try:os.link(cached,d/f)
                        except OSError:shutil.copyfile(cached,d/f)
                    assert sha(d/f)==h
                point=dict(id=name,case=key,geometry=role,requested_mode=mode,configuration=scenario,angle_deg=10.47531384,
                   nominal_grid=meta['grid_um'],dz_um=meta['z_step_um'],pade=meta['pade_order'],pad_um=meta['pad_um'],
                   role_class='extra_odd_control'if supplemental else'global_source_correction',cwd=d.relative_to(R).as_posix(),
                   historical_local=str(source) if not supplemental else None,historical_global=prior,same_geometry_as=str(source),
                   original_design_sha256=sha(original),design_sha256=sha(deck))
                fixed(d/'meta.json',json.dumps(point,indent=2)+'\n')
                plan.append(point)
                jobs.append(dict(id=name,cwd=point['cwd'],lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1','monitor_step_size=4'],
                           expects=['out.mon','out.fld','log.txt'],ram=214 if meta['grid_um']<=.125 else 165,threads=1,native_threads=1,profile='home',
                           timeout=3600,priority=(19.42 if mode and scenario=='coarse'else 26.5)+.0001*len(jobs),deps=[],group='audit_I',limit=2))
    assert len({t['design_sha256']for t in plan})==24
    cwrite('source/I_launch_plan_24.csv',plan)
    post=HERE/'read';post.mkdir(exist_ok=True,parents=True)
    jobs.append(dict(id='audit_I_read',lane='post',cmd=['python','-B','../../phase5_I_launch.py','--read'],cwd=post.relative_to(R).as_posix(),
        ram=160,threads=1,expects=['ready.json'],timeout=720,priority=16.8,deps=[j['id']for j in jobs],group='audit_I_post',limit=1))
    if '--register'in sys.argv:fixed(D/'phase5_I.queue.jsonl',''.join(json.dumps(j,separators=(',',':'))+'\n'for j in jobs))
    print(len(jobs))
def observation(d,source,metadata):
    p=d/'out.mon'
    if source=='2026_global':
        q=jread(d/'task.json')
        assert q['state']=='COMPLETED'and q['rc']==0
        for name in ('out.mon','out.fld'):assert sha(d/name)==q['outputs'][name]
        assert sha(d/'design.ind')==q['inputs']['design.ind']==metadata['design_sha256']
    with p.open(encoding='ascii')as f:
        header=[next(f).split(':',1)[1].split()for _ in range(5)]
        values=np.loadtxt(f)
    assert header[1]==['1','0','1','1','2','2','2'] and np.isfinite(values).all()and np.all(np.diff(values[:,0])>0)
    m=int(metadata['requested_mode']);inc=values[0,1 if m==0 else 3];ratio=inc/values[0,2]
    info=dict(source=source,case=metadata['case'],requested_mode=m,configuration=metadata['configuration'],geometry=metadata['geometry'],
       historical_input_gate=bool(.98<=ratio<=1.02),stricter_input_gate=bool(.9995<=ratio<=1.0005),start_fund=values[0,1],start_odd=values[0,3],
       input_purity=ratio,monitor_z_um=values[-1,0],total_window=values[-1,2],monitor_sha256=sha(p),field_sha256=sha(d/'out.fld'),path=str(d))
    return info,values
def db(v):return 10*math.log10(v)if v and v>0 else None
def analyse():
    raw_roles=[];controls={};measurements=[];ratings=[]
    for r in rows(D/'source/I_launch_plan_24.csv'):
        for scenario,field in [('2020_local','historical_local'),('2020_global','historical_global'),('2026_global','cwd')]:
            if not r[field]:continue
            folder=R/r[field]
            if field=='cwd' and not (folder/'task.json').exists():continue
            t,v=observation(folder,scenario,r)
            raw_roles.append(t)
            controls[(scenario,t['requested_mode'],t['configuration'],t['geometry'])]=(t,v)
    for k,payload in controls.items():
        version,mode,config,geometry=k
        other=(version,mode,config,'blank')
        if geometry!='crossing'or other not in controls:continue
        (pt,p),(bt,b)=payload,controls[other]
        assert np.array_equal(p[:,0],b[:,0])
        old=pt['historical_input_gate']and bt['historical_input_gate']
        actual=pt['stricter_input_gate']and bt['stricter_input_gate']and 'global'in version
        sep=p[:,0]*math.tan(math.radians(10.47531384))-26
        near=np.flatnonzero(sep>=20)[-4:]
        assert len(near)>=2 and near[-1]==len(p)-1
        for name,cols in [('P2_fund',[1]),('P2_oddX',[3]),('P2_oddY',[4]),('P2_guided',[1,3,4]),
                          ('P3_fund',[5]),('P3_oddX',[6]),('P3_oddY',[7]),('P3_guided',[5,6,7])]:
            t=dict(source=version,mode=mode,configuration=config,signal=name,station_um=p[-1,0],old_input=old,global_input_verified=actual,
                   historical_power_ratio=None,blank_ratio=None,raw_db=None,detection_margin_db=None,strict_candidate_db=None,status='UNRESOLVED',absolute_xt_db=None)
            if old:
                def norm(v):return v[np.ix_(near,cols)].sum(axis=1)/v[0,1 if mode==0 else 3]
                x,c=norm(p),norm(b)
                floor=max(c.max(),np.ptp(x),np.ptp(c))
                gap=db(x[-1]/floor)if floor>0 else None
                resolved=actual and gap is not None and gap>=10
                t.update(historical_power_ratio=x[-1],blank_ratio=c[-1],raw_db=db(x[-1]),detection_margin_db=gap if name.startswith('P3')else None,
                   strict_candidate_db=db(x[-1])if name.startswith('P3')and resolved else None,tail_change=np.ptp(x),
                   status='PARTIALLY_VALIDATED'if actual and (name.startswith('P2')or resolved)else 'UNRESOLVED')
                if name=='P2_guided' and min(x.min(),c.min())>0:
                    il=-10*np.log10(x/c);t.update(relative_il_db=il[-1],tail_il_span_db=np.ptp(il))
                    if actual and np.ptp(il)>.005:t['status']='UNCONVERGED'
            measurements.append(t)
        if version=='2026_global':
            for arm in ('blank','crossing'):
                ratings.append(dict(id=f'audit_I_bpm_m{mode}_{config}_{arm}',status='PARTIALLY_VALIDATED'if actual else'UNRESOLVED',
                    evidence='00_HISTORICAL_AUDIT/source/I_native_pair_observations.csv',reason='Launch mode control on 10.47531384 degree straight tangent geometry, scalar forward only.'))
    contrasts=[]
    for t in measurements:
        if t['source']!='2026_global' or t['configuration']=='base':continue
        b=next((v for v in measurements if v['source']=='2026_global'and v['configuration']=='base'and v['mode']==t['mode']and v['signal']==t['signal']),None)
        if not b:continue
        var='relative_il_db'if t['signal']=='P2_guided'else 'strict_candidate_db'if t['signal'].startswith('P3')else'raw_db'
        if t.get(var)is not None and b.get(var)is not None:
            d=t[var]-b[var];lim=.005 if var=='relative_il_db'else 1.
            contrasts.append(dict(mode=t['mode'],configuration=t['configuration'],signal=t['signal'],quantity=var,delta_db=d,
                    base_station_um=b['station_um'],varied_station_um=t['station_um'],screen=abs(d)<=lim,
                    station_match=abs(t['station_um']-b['station_um'])<1e-7))
    cwrite('source/I_native_launches.csv',raw_roles)
    cwrite('source/I_native_pair_observations.csv',measurements)
    if contrasts:cwrite('source/I_native_factor_changes.csv',contrasts)
    if ratings:cwrite('I_native.science.csv',ratings)
    result=dict(utc=utc(),read_count=Counter(t['source']for t in raw_roles),
       historical_gate=Counter(t['source']for t in raw_roles if t['historical_input_gate']),strict_gate=Counter(t['source']for t in raw_roles if t['stricter_input_gate']),
       observed_pairs=len(measurements)//8,matched_contrasts=len(contrasts),assumptions='Independent 10.47531384 degree coplanar tangent surrogate only. The denominator is the requested launch component. No backward port or absolute XT.')
    jwrite('I_SOURCE_CHECK.json',result)
    if Path.cwd().resolve()==(HERE/'read').resolve():
        assert result['read_count']['2026_global']==24
        jwrite('I_bpm/read/ready.json',result)
    print(result)
if __name__=='__main__':
    if '--read'in sys.argv:analyse()
    else:submit()
