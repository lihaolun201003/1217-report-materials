"""Route-by-route numerical budget. Distinguish raw modal power, matched loss, and centroid."""
from aggregate import *
from cuda_grid import D,MAIN,OTHER,NAME,GRIDS,CONTRASTS
from cuda_drift import mismatch
from cuda_post import wrap,db
from ruler_post import T
from record import atomic
import numpy as np
import io,gzip,csv,json,hashlib,sqlite3,statistics
sys.path.insert(0,str(V/'scripts'))
from postbeam import read_field
from scipy.interpolate import RegularGridInterpolator
def vfloat(x):return float(x) if x is not None and x!='' else None
def digest(x):return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def file_stamp(d,k):return sha(d/k)
def centroid(x,y,f):
    intensity=abs(f)**2
    def calc(w):
        u=w.sum()
        assert u>0
        return float(x@w.sum(axis=0)/u),float(y@w.sum(axis=1)/u)
    cx,cy=calc(intensity)
    def fraction(a):
        h=np.diff(a).mean();assert h>0
        return np.maximum(0,np.minimum(a+h/2,16.)-np.maximum(a-h/2,-16.))/h
    cut=fraction(y)[:,None]*fraction(x)[None,:]
    ux,uy=calc(cut*intensity)
    return dict(cx_um=cx,cy_um=cy,aperture_cx_um=ux,aperture_cy_um=uy,
          aperture_power_fraction=float(np.sum(cut*intensity)/intensity.sum()))
def centered(u,v,aperture=False):
    tag='aperture_' if aperture else ''
    return math.hypot(u[tag+'cx_um']-v[tag+'cx_um'],u[tag+'cy_um']-v[tag+'cy_um'])
def properties(power,reference):
    a,b,c=[float(t) for t in power];total=a+b+c
    return dict(power_0=a,power_x=b,power_y=c,power_guided=total,
           referenced_0=a/reference,referenced_x=b/reference,referenced_y=c/reference,
           referenced_guided=total/reference,ruler_guided=reference)
def gauge_phase(x):
    return float(np.angle(x,deg=True))
def shapes(signature):
    return (signature['grid'],signature['n'],signature['mode_hash'])
def save_zcurve(path,q):
    def output(tmp):
        with tmp.open('wb') as fp,gzip.GzipFile(filename='',mode='wb',fileobj=fp,compresslevel=2,mtime=0) as z,io.TextIOWrapper(z,encoding='utf8',newline='') as g:
            w=csv.writer(g);w.writerow(list(q));w.writerows(zip(*q.values()))
    atomic(path,output)
def recalc(r,d,m,basis):
    k=r['id'];p=r['prefix'];q=load(d/'input.json');row=dict(id=k,label=r['label'],board=r['board'],route_id=r['route_id'],route=r['route'],grid=r['grid'],
             n=int(r['n']),dx_um=float(r['dx_um']),dz_um=float(r['ds_um']),half_um=float(r['half_um']),
             geometry=r['geometry'],sequence=r['sequence'],physical_key=r['physical_key'],primary=flag(r['designated']))
    assert m['id']==k and sha(d/'input.json')==r['input_sha']==m['inputs']['input.json']
    assert sha(d/'receipt.json')==m['outputs']['receipt.json']
    if k.startswith(NAME):
        assert q['identity']==r['physical_key'] and sha(P/'cuda_grid.py')==q['producer']
        assert load(d/'receipt.json')['protocol']==sha(D/'protocol.json')
    elif k.startswith('bfit_cuda_step_'):
        assert q['arms'][r['board']]['identity']==r['physical_key']
    elif k.startswith('bfit_cuda_pack_'):
        assert q['arms'][p[0]]['definition']['identity']==r['physical_key']
    else:assert q['identity']==r['physical_key']
    for name in ('answer.json','device.json','trajectory.npz'):assert sha(d/(p+name))==m['outputs'][p+name]
    dev=load(d/(p+'device.json'));ans=load(d/(p+'answer.json'));path=d/(p+'trajectory.npz')
    assert dev['dtype']=='complex128' and not dev['tf32'] and dev['graph']
    assert dev['dx']==row['dx_um'] and dev['ds']==row['dz_um'] and dev['n']==row['n']
    assert dev['source']==sha(P/'cuda_bpm.py') and dev['definition']==sha(V/'scripts/field.py')
    row.update(mode_hash=dev['mode_sha'],evidence=path.relative_to(R).as_posix(),field_sha=m['outputs'][p+'trajectory.npz'],
          max_power_gain=dev['max_sampled_gain'],max_guided_above_window=dev['max_observed_guide_minus_window'],numerical_reference=dev['start_utc_epoch'])
    with np.load(path,allow_pickle=False) as y:
        x=y['x_um'];z=y['s_um'];v=y['trace'];u=y['reference'];f=y['field'];zero=y['reference_field'];gauge=y['gauge_to_native'];seq=y['sequence']
        assert np.array_equal(v[:,:2],u[:,:2]) and np.array_equal(z,v[:,0])
        assert abs(z[-1]-float(r['nominal_um']))<1.e-6 and abs(len(x)*np.diff(x).mean()*.5-row['half_um'])<1.e-8
        assert f.dtype==np.complex128 and f.shape==(len(x),len(x))
        end=np.flatnonzero(z>=z[-1]-100.-1.e-6)
        row.update(**centroid(x,x,f),**properties(v[-1,2:5],float(np.sum(u[-1,2:5]))),
             window=float(v[-1,5]),ruler_0=float(u[-1,2]),terminal_um=z[-1],samples=len(z),
             profile_stored=bool('profile' in y),ruler_center_um=math.hypot(*[centroid(x,x,zero)[key] for key in ('cx_um','cy_um')]))
        assert abs(float(np.vdot(f,f).real)-row['window'])<1.e-9
        row['folding_possible']=bool((4/(2*math.pi/1.31*1.5*row['dx_um']**2)+2*math.pi/1.31*(ans['reference']['neff'][0]-1.5))*row['dz_um']>=2*math.pi)
        for sc in SC:
            power=v[end,2] if sc=='fund' else v[end,2:5].sum(axis=1)
            ref=u[end,2] if sc=='fund' else u[end,2:5].sum(axis=1)
            loss=-10*np.log10(power/ref)
            assert abs(loss[-1]-ans[sc+'_db'])<1.e-9
            row.update({sc+'_excess_db':float(loss[-1]),sc+'_raw_db':db(power[-1]),sc+'_ruler_db':db(ref[-1]),
                        sc+'_readout_db':float(np.ptp(loss))})
        periods=(v[:,6:9]+1j*v[:,9:12])
        assert np.max(abs(abs(periods)**2-v[:,2:5]))<1.e-9
        cov=periods*gauge[None,:]
        phase=np.angle(cov[:,1:]*cov[:,0,None].conj(),deg=True)
        for j,axis in enumerate('xy'):
            row['phase_'+axis+'_deg']=float(phase[-1,j]) if v[-1,3+j]>1.e-6 else None
        states=dict(z_um=z,segment=v[:,1],fund=v[:,2],px=v[:,3],py=v[:,4],window=v[:,5])
        if row['profile_stored']:
            profile=y['profile'];scale=profile.sum(axis=-1)
            assert np.max(abs(scale*row['dx_um']-v[:,5,None]))<1e-9
            c=(profile@x)/scale
            states.update(cx_um=c[:,0],cy_um=c[:,1])
            assert math.hypot(c[-1,0]-row['cx_um'],c[-1,1]-row['cy_um'])<1.e-10
            row.update(max_centroid_um=float(np.max(np.linalg.norm(c,axis=1))),
                       terminal_centroid_span_um=float(np.linalg.norm(np.ptp(c[end],axis=0))))
        if basis:
            donor,donor_digest=basis
            assert sha(donor)==donor_digest
            with np.load(donor,allow_pickle=False) as w:
                modes=w['modes'];assert np.array_equal(x,w['x_um']) and digest(modes)==dev['mode_sha']
            flat=modes.reshape(3,-1)
            mx=(modes*x[None,None,:]).reshape(3,-1)@flat.T
            my=(modes*x[None,:,None]).reshape(3,-1)@flat.T
            def center(mat):
                return np.einsum('ij,ij->i',periods.conj(),periods@mat.T).real/v[:,2:5].sum(axis=1)
            states.update(modes_cx_um=center(mx),modes_cy_um=center(my))
            row.update(modes_cx_um=float(states['modes_cx_um'][-1]),modes_cy_um=float(states['modes_cy_um'][-1]),
                  centroid_gap_three_mode_um=math.hypot(states['modes_cx_um'][-1]-row['cx_um'],states['modes_cy_um'][-1]-row['cy_um']),
                  mode_file=donor.relative_to(R).as_posix())
        cut=np.r_[0.,100.,100.+np.cumsum(seq[:,0]),z[-1]]
        idx=np.searchsorted(z,cut-1.e-6)
        assert len(set(idx))==len(cut) and np.max(abs(z[idx]-cut))<1.e-6
        stations=[]
        for j,ix in enumerate(idx):
            sample=dict(label=r['label'],route=r['route'],grid=r['grid'],interface=j,**{tag:float(value[ix]) for tag,value in states.items()})
            if ix==0:sample.update(cx_um=0.,cy_um=0.)
            if ix==len(z)-1:sample.update(cx_um=row['cx_um'],cy_um=row['cy_um'])
            stations.append(sample)
        if row['profile_stored'] or basis:
            trace=D/'centroids'/(row['label']+'.csv.gz');save_zcurve(trace,states);row['cen_trace']=trace.relative_to(R).as_posix()
    return row,stations
def measured(z,g,u,obs):
    release=z['version'];d=(R if release=='2026' else S)/z['native_path']
    src=load(d/('task.json' if release=='2026' else 'execution.json'))
    path=d/'out.fld'
    assert sha(path)==src['outputs']['out.fld'] and z['monitor_sha256']==src['outputs']['out.mon']
    q=obs['fund'];v=obs['guided']
    assert q['seq_key']==g['sequence'] and q['geometry_sha']==g['geometry']
    assert abs(float(q['output_power'])+float(z['end_oddX'])+float(z['end_oddY'])-float(v['output_power']))<1.e-8
    x,y,F,s=read_field(path)
    assert abs(s-float(q['native_z_um']))<.12 and abs(np.mean(x))+abs(np.mean(y))<1e-7
    b=dict(route=g['route'],board=z['board'],route_id=z['route_id'],release=release,tier=z['tier'],monitor=z['monitor_sha256'],
           native_field=str(path),field_hash=src['outputs']['out.fld'],terminal_um=float(q['native_z_um']),
           nominal_minus_sample_um=float(g['nominal_um'])-float(q['native_z_um']),window=float(z['end_window']),
           **centroid(x,y,F),**properties([q['output_power'],z['end_oddX'],z['end_oddY']],float(v['reference_output'])))
    for tag in SC:
        b.update({tag+'_excess_db':float(obs[tag]['native_excess_db']),tag+'_ruler_db':float(obs[tag]['straight_db']),
                 tag+'_raw_db':float(obs[tag]['raw_db'])+float(obs[tag]['normalization_db']),tag+'_readout_db':float(u[tag]['readout_variation_db']),
                 tag+'_readout_ok':flag(obs[tag]['metering_ok'])})
    return b
def compare(a,b):
    delta=lambda k:a[k]-b[k]
    p=[delta('power_'+q) for q in ('0','x','y')]
    r=[delta('referenced_'+q) for q in ('0','x','y')]
    m=1-10**(-.005/10)
    z=dict(center_um=centered(a,b),center_aperture_um=centered(a,b,True),
           p_0_delta=p[0],p_x_delta=p[1],p_y_delta=p[2],p_guided_delta=delta('power_guided'),
           referenced_0_delta=r[0],referenced_x_delta=r[1],referenced_y_delta=r[2],referenced_guided_delta=delta('referenced_guided'),
           peak_modal_power_abs_delta=max(map(abs,p)),peak_referenced_modal_abs_delta=max(map(abs,r)))
    for limit in (.02,.05,.10):
        z['center_le_'+str(round(limit*1000))+'nm']=bool(z['center_um']<=limit)
    stable=True
    for sc in SC:
        excess=delta(sc+'_excess_db');raw=delta(sc+'_raw_db');ref=delta(sc+'_ruler_db')
        assert abs(excess-raw+ref)<1e-8
        v=a[sc+'_readout_db']+b[sc+'_readout_db']
        z.update({sc+'_db':excess,sc+'_raw_db':raw,sc+'_ruler_db':ref,
                 sc+'_range_sum_db':v,sc+'_within005':abs(excess)<=EPS,sc+'_with_ranges':abs(excess)+v<=EPS})
        stable=stable and abs(excess)<=EPS and max(a[sc+'_readout_db'],b[sc+'_readout_db'])<=EPS
    z.update(loss_both=stable,abs_modal_scale=z['peak_modal_power_abs_delta']<=m,referenced_modal_scale=z['peak_referenced_modal_abs_delta']<=m)
    z['power_center_joint']=stable and z['abs_modal_scale'] and z['referenced_modal_scale'] and z['center_le_50nm']
    return z
def crop_field(x,y,v,dx):
    q=(np.arange(round(32./dx))+.5)*dx-16.
    xx,yy=np.meshgrid(q,q)
    return RegularGridInterpolator((y,x),v,bounds_error=True)((yy,xx))*dx
def amplitude(x,y,v,window,discrete):
    # The split-step archive has unit Euclidean norm. A BeamPROP .fld uses
    # continuous amplitudes. Express both as amplitudes per micrometre.
    area=float(np.diff(x).mean()*np.diff(y).mean())
    w=v/math.sqrt(area) if discrete else v
    power=float(np.vdot(w,w).real*area)
    if discrete:assert abs(power-window)<1.e-8
    return w,power-window
def common_field(a,b,actual=False):
    key=a['field_sha']+'_'+(b['field_hash'] if actual else b['field_sha'])
    cache=D/'overlap_cache'/(hashlib.sha256(key.encode()).hexdigest()+'.json')
    code=sha(Path(__file__))
    if cache.exists():
        old=load(cache)
        if old['input']==key and old['script']==code:return old['reading']
    if actual:
        x2,y2,f=read_field(b['native_field'])[:3]
    else:
        with np.load(R/b['evidence'],allow_pickle=False) as w:x2=w['x_um'];y2=x2;f=w['field']
    with np.load(R/a['evidence'],allow_pickle=False) as w:x=w['x_um'];v=w['field']
    v,err1=amplitude(x,x,v,a['window'],True)
    f,err2=amplitude(x2,y2,f,b['window'],not actual)
    ref=None;result={}
    for step in (.125,.10):
        one=crop_field(x,x,v,step);two=crop_field(x2,y2,f,step)
        u=mismatch(one,two)
        p,q=[float(np.vdot(y,y).real) for y in (one,two)]
        assert abs((math.sqrt(p)-math.sqrt(q))-u['norm_difference'])<1.e-10
        if ref is not None:
            result={**u,'first_monitor_defect':err1,'second_monitor_defect':err2,
                     'first_aperture_power':p,'second_aperture_power':q,
                     'first_interpolation_defect':p-a['window']*a['aperture_power_fraction'],
                     'second_interpolation_defect':q-b['window']*b['aperture_power_fraction'],
                     'fidelity_interpolation_change':abs(ref['fidelity']-u['fidelity']),
                     'phase_interpolation_change_deg':abs(wrap(ref['uniform_phase_deg']-u['uniform_phase_deg']))}
        ref=u
    save(cache,dict(input=key,script=code,reading=result))
    return result
def budget(readings,stations,source):
    pairs=[];fields=[]
    for route in MAIN+OTHER:
        q={g:r for (name,g),r in readings.items() if name==route}
        for a,b,kind in (*CONTRASTS,('M','F','step'),('F','U','joint'),('U','U25','step_total')):
            if a not in q or b not in q:continue
            l,r=q[a],q[b];meta=dict(route=route,coarse=a,fine=b,dimension=kind,coarse_id=l['id'],fine_id=r['id'])
            u=compare(l,r)
            L=stations[route,a];M=stations[route,b];assert len(L)==len(M)
            same=[(i,j) for i,j in zip(L,M) if 'cx_um' in i and 'cx_um' in j]
            assert max(abs(i['z_um']-j['z_um']) for i,j in zip(L,M))<1.e-6
            common=[(i,j) for i,j in zip(L,M) if 'modes_cx_um' in i and 'modes_cx_um' in j]
            u.update(interfaces=len(L),direct_centers=len(same),direct_full_path=len(same)==len(L),
                   max_direct_interface_center_change_um=max(centered(i,j) for i,j in same),
                   three_mode_centers=len(common),max_three_mode_interface_center_change_um=max(
                   (math.hypot(i['modes_cx_um']-j['modes_cx_um'],i['modes_cy_um']-j['modes_cy_um']) for i,j in common),default=None))
            for ax in ('x','y'):
                key='phase_'+ax+'_deg'
                u[key]=wrap(l[key]-r[key]) if l[key] is not None and r[key] is not None else None
            pairs.append(dict(**meta,**u));fields.append(dict(**meta,**common_field(l,r)))
    return pairs,fields
def native_budget(readings,roster):
    relevant={}
    for q in roster:
        relevant[q['geometry']]=q
    hist=defaultdict(dict);native=defaultdict(dict)
    for a in read(T/'observations.csv'):
        if a['model']=='fixed' and a['geometry_sha'] in relevant:hist[a['version'],a['monitor_sha']][a['scope']]=a
    for a in read(B/'continuous_observations.csv'):
        k=a['version'],a['monitor_sha256']
        if k in hist and a['geometry_sha256'] in relevant:native[k][a['scope']]=a
    raw=[];checks=[];fields=[]
    for k,u in native.items():
        z=u['fund'];g=relevant[z['geometry_sha256']]
        v=measured(z,g,u,hist[k]);raw.append(v)
        for (route,grid),row in readings.items():
            if route!=g['route']:continue
            own=grid==z['tier']
            meta=dict(route=route,grid=grid,release=k[0],native_grid=z['tier'],same_nominal_grid=own,
                    native_monitor=k[1],native_field=v['field_hash'],job=row['id'],trajectory_sha=row['field_sha'],
                    native_readout_ok=all(v[c+'_readout_ok'] for c in SC),endpoint_shift_um=v['nominal_minus_sample_um'])
            checks.append(dict(**meta,**compare(row,v)))
            if own or grid=='U25':fields.append(dict(**meta,**common_field(row,v,True)))
    return raw,checks,fields
def recommendation(pairs,checks,readings):
    ref=[];tst=load(D/'protocol.json')['checks']
    for route in MAIN+OTHER:
        groups=[a for a in pairs if a['route']==route]
        selected=[v for v in groups if v['dimension'] in ('pitch','step','window') and v['coarse']!='M'] if route in MAIN else [v for v in groups if v['dimension']=='step_total']
        direct=[v for v in checks if v['route']==route and v['grid']=='U25' and v['native_readout_ok']]
        ready=(route,'U25') in readings
        core=[v for v in selected if (v['coarse'],v['fine']) in [('U375','U25'),('X20','X16'),('X20','U25'),('U25','W30')]]
        known=len(core)==4 and route in MAIN
        strict=known and all(v['power_center_joint'] for v in core)
        center=known and all(v['direct_full_path'] and v['max_direct_interface_center_change_um']<=tst['primary_center_comparison_um'] for v in core)
        agreement=[q for q in direct if q['release']=='2026' and q['native_grid'] in ('F','U')]
        solid=strict and center and bool(agreement) and all(v['power_center_joint'] for v in agreement)
        ref.append(dict(route=route,primary=route in MAIN,candidate='U25',candidate_observed=ready,single_factor_checks=len(selected),
            fine_factor_pairs=len(core),all_four_received=known,joint_criteria_observed=sum(v['power_center_joint'] for v in core),
            all_endpoint_screens=bool(strict),all_direct_stations=bool(center),observed_native_checks=len(direct),
            current_native_FU=len(agreement),native_checks_support=sum(z['power_center_joint'] for z in agreement),
            internal_sensitivity_supported=bool(strict and center),external_screen_supported=bool(solid),
            absolute_grid_claim=False,reason='Secondary route with step or mixed-factor checks only' if route not in MAIN else
            'Incomplete finest single-factor pairs' if not known else 'At least one internal diagnostic exceeded its screen' if not strict or not center else
            'No current native F/U readout' if not agreement else 'At least one comparison outside external screens' if not solid else
            'Conditional local support. PML, vector and finer transverse tests are separate.'))
    return ref
def update(done):
    roster=read(D/'index.csv');protocol=load(D/'protocol.json');assert len(roster)==42 and sha(D/'index.csv')==protocol['index']
    ready=[q for q in roster if q['id'] in done]
    if not ready:return
    with sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').as_uri()+'?mode=ro',uri=True,timeout=10) as db:
        states=dict(db.execute("select id,state from jobs where id glob 'bfit_cuda_*'"))
    table(D/'states.csv',[dict(label=q['label'],id=q['id'],state=states.get(q['id'],'UNREGISTERED'),
       primary=q['designated'],reused=not flag(q['new_case'])) for q in roster])
    observations=[v for v in read(T/'observations.csv') if v['geometry_sha'] in {q['geometry'] for q in roster}]
    stamp=dict(code=sha(Path(__file__)),plan=sha(D/'protocol.json'),source=sha(P/'cuda_drift.py'),
          received={q['label']:done[q['id']][1]['outputs']['receipt.json'] for q in ready},
          native=hashlib.sha256(json.dumps(observations,sort_keys=True).encode()).hexdigest())
    status=D/'processed.json'
    if status.exists() and load(status)['source']==stamp and (D/'readings.csv').exists():return
    bank={}
    for r in ready:
        if not flag(r['new_case']):continue
        d,m=done[r['id']];dev=load(d/'device.json')
        bank[dev['mode_sha']]=(d/'modes.npz',m['outputs']['modes.npz'])
    measurements={};sections={};science=[];timing=[]
    for r in ready:
        d,m=done[r['id']];dev=load(d/(r['prefix']+'device.json'));donor=bank.get(dev['mode_sha'])
        stamp1=dict(receipt=m['outputs']['receipt.json'],code=stamp['code'],basis=donor[1] if donor else None)
        cache=D/'post'/(r['label']+'.json')
        if cache.is_file() and load(cache)['source']==stamp1:
            c=load(cache);u=c['reading'];parts=c['stations']
        else:
            u,parts=recalc(r,d,m,donor);save(cache,dict(source=stamp1,reading=u,stations=parts))
        measurements[r['route'],r['grid']]=u;sections[r['route'],r['grid']]=parts
        if flag(r['new_case']):
            timing.append(dict(id=r['id'],route=r['route'],grid=r['grid'],n=dev['n'],steps=dev['steps'],
               elapsed_s=m['elapsed'],compute_s=dev['wall_propagation_s'],host_rss_mib=m.get('max_rss_mib'),
               tensor_pool_mib=dev['peak_reserved_MiB'],tensor_live_mib=dev['peak_allocated_MiB'],precision=dev['dtype']))
            stable=max(u[s+'_readout_db'] for s in SC)<=EPS
            science.append(dict(id=r['id'],status='PARTIALLY_VALIDATED' if stable else 'UNCONVERGED',evidence=u['evidence'],
                    reason='独立连续标量计算。保留沿途质心、三导模功率、同程直导与末面复场。单档仅报告出口读出。'))
    pairs,fields=budget(measurements,sections,stamp)
    raw,checks,fc=native_budget(measurements,roster)
    advice=recommendation(pairs,checks,measurements)
    for name,data in [('readings',measurements.values()),('interfaces',sum(list(sections.values()),[])),('timing',timing),
          ('factors',pairs),('field_overlaps',fields),('native',raw),('native_errors',checks),('native_fields',fc),('support',advice)]:
        if data:table(D/(name+'.csv'),data)
    if science:table(B/'cuda_grid.science.csv',science)
    save(status,dict(source=stamp,n_readings=len(measurements),n_with_profiles=sum(t['profile_stored'] for t in measurements.values()),
         n_contrasts=len(pairs),n_native=len(raw),n_native_comparisons=len(checks),
         conventions=['Contrast is first listed point minus second. Native comparisons use independent minus native, with grid labels and recorded z shifts.',
           'Centroids use the unweighted square-modulus cell integral. The centered common aperture clips cells at +/-16 um. Direct moving-frame interfaces are exact geometry endpoints.',
           'A three-mode centroid omits radiation and other components. It is never counted as a direct field centroid.',
           'The common-aperture complex-field comparison interpolates complex components on a 0.10 um mesh and repeats on a 0.125 um mesh. Uniform phase is removed only in the aligned shape metrics.',
           'Split-step Euclidean field samples are divided by the square root of the cell area before interpolation. Native .fld amplitudes retain their exported scale. Absolute L2 values include the delivery difference. Monitor and interpolation defects are reported separately.',
           'Power_0, power_x and power_y are raw modal powers. The three referenced powers divide by the independently recorded guided throughput of that straight at the same output plane.',
           'Only 0.005 dB is the requested loss threshold. The one-quarter-cell center and modal power scales are sensitivity diagnostics. Extra numerical tests do not certify a native mesh.']))
if __name__=='__main__':
    from reduce import done
    update(done())
