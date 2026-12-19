"""A common-station, two-straight phase and output budget for the 118th route.
Postprocessing only. Every direct loss retains the original denominator and sampling plane.
"""
from aggregate import *
import numpy as np
import hashlib,json
from cuda_grid import CONTRASTS
from verify_migration import readmon
D=B/'phase118/joint';T=B/'terminal_models';G=B/'cuda_grid'
def wrap(d):return (d+180.)%360.-180.
def loss(a,b=1.):return -10*math.log10(a/b)
def cut_curve(meta,z,p,phase,stations,records):
    left=stations[0][1];right=stations[-1][1]
    start=np.searchsorted(z,left)-2;end=np.searchsorted(z,right)+3
    assert start>0 and end<len(z) and np.min(p[start:end,2])>1.e-5
    phase=np.degrees(np.unwrap(phase[start:end]))
    assert max(abs(np.diff(phase)))<90.
    phase=phase-360*round(phase[2]/360.)
    powers=p[start:end];zz=z[start:end];readings=[]
    for name,t in stations:
        assert zz[1]<t<zz[-2]
        idx=np.searchsorted(zz,t)
        ix=idx if zz[idx]-t<t-zz[idx-1] else idx-1
        use=np.arange(ix-1,ix+2)
        def sample(y):
            v=float(np.interp(t,zz,y))
            quadratic=np.polynomial.polynomial.polyfit(zz[use]-t,y[use],2)[0]
            return v,v-quadratic
        a,b=sample(phase);w=np.asarray([sample(y) for y in powers.T])
        p0,px,py,win=w[:,0];guided=p0+px+py
        item=dict(label=meta['label'],kind=meta['kind'],grid=meta['grid'],station=name,z_um=t,
            nearest_um=float(zz[ix]),exact_sample=abs(zz[ix]-t)<1.e-6,phase_y_deg=wrap(a),
            phase_unwrapped_deg=a,linear_minus_quadratic_deg=b,nearest_y_deg=wrap(float(phase[ix])),
            fund=p0,oddX=px,oddY=py,window=win,guided=guided,omitted_window=win-guided,
            eta_y=py/guided,largest_interpolation_difference=float(max(abs(w[:,1]))),source=meta['source'])
        readings.append(item);records.append(item)
    v=np.asarray([x['phase_unwrapped_deg'] for x in readings])
    k=readings[-1]
    meta.update(Y_at_entry_deg=wrap(v[0]),Y_first_straight_deg=v[1]-v[0],Y_middle_arc_deg=v[2]-v[1],
         Y_last_straight_to_cut_deg=v[3]-v[2],Y_at_cut_deg=k['phase_y_deg'],Y_cut_unwrapped_deg=v[3],
         max_phase_increment_deg=float(max(abs(np.diff(phase)))),smallest_oddY=float(min(powers[:,2])),
         cut_um=k['z_um'],nearest_um=k['nearest_um'],cut_exact=k['exact_sample'],cut_0=k['fund'],cut_x=k['oddX'],
         cut_y=k['oddY'],cut_guided=k['guided'],cut_window=k['window'],cut_eta_y=k['eta_y'],omitted=k['omitted_window'],
         alternative_interpolation_deg=k['linear_minus_quadratic_deg'],alternative_interpolation_power=k['largest_interpolation_difference'])
    assert meta['cut_x']<1.e-9 and meta['cut_0']>.005
def count(meta,p0,p1,source):
    for sc in SC:
        input_=p0[0] if sc=='fund' else sum(p0[:3])
        final=p1[0] if sc=='fund' else sum(p1[:3])
        v=meta['cut_'+('0' if sc=='fund' else 'guided')]
        before=loss(v,input_);tail=loss(final,v)
        ruler,norm,excess=source[sc];replay=before+tail-ruler+norm
        assert abs(replay-excess)<1.e-8
        meta.update({sc+'_entry':input_,sc+'_out':final,sc+'_pre_db':before,sc+'_tail_db':tail,
                     sc+'_ruler_db':ruler,sc+'_norm_db':norm,sc+'_excess_db':excess,sc+'_closure_db':replay-excess})
def native_case(q,ref,stations):
    d=(R if q['version']=='2026' else S)/q['native_path'];f=d/'out.mon';assert sha(f)==q['monitor_sha256']
    z=readmon(f)
    p=z[:,[1,3,4,2]]
    meta=dict(label='BP'+q['version']+'_'+q['tier'],kind='BeamPROP',grid=q['tier'],release=q['version'],
        z_end_um=z[-1,0],source=sha(f),evidence=str(f),geometry=q['geometry_sha256'])
    records=[]
    cut_curve(meta,z[:,0],p,np.deg2rad(z[:,7]-z[:,5]),stations,records)
    values={}
    for sc in SC:
        t=ref[q['monitor_sha256'],sc]
        assert t['geometry_sha']==q['geometry_sha256'] and t['version']==q['version'] and q['tier']==t['grid']
        assert float(t['native_z_um'])==z[-1,0]
        values[sc]=tuple(float(t[k]) for k in ('straight_db','normalization_db','native_excess_db'))
        meta['ruler_source']=t['ruler_sha']
    count(meta,p[0],p[-1],values)
    return meta,records
def fft_case(q,stations):
    f=R/q['evidence'];assert sha(f)==q['field_sha']
    with np.load(f,allow_pickle=False) as a:
        v=a['trace'];u=a['reference'];g=a['gauge_to_native']
        assert np.array_equal(v[:,0],u[:,0]) and v.shape==u.shape and np.max(abs(abs(g)-1.))<1.e-10
        modal=(v[:,6:9]+1j*v[:,9:12])*g[None,:]
        phase=np.angle(modal[:,2]*modal[:,0].conj())
        meta=dict(label='FFT_'+q['grid'],kind='independent FFT',grid=q['grid'],release='complex128',
             z_end_um=v[-1,0],source=sha(f),evidence=q['evidence'],geometry=q['geometry'],ruler_source=sha(f))
        records=[]
        cut_curve(meta,v[:,0],v[:,2:6],phase,stations,records)
        values={sc:(float(q[sc+'_ruler_db']),loss(v[0,2],u[0,2]),float(q[sc+'_excess_db'])) for sc in SC}
        count(meta,v[0,2:6],v[-1,2:6],values)
        return meta,records
def transfer(w,a,angle,scope):
    v=np.array([math.sqrt(a['cut_0']),0.,math.sqrt(a['cut_y'])*np.exp(1j*math.radians(angle))])
    mask=slice(0,1 if scope=='fund' else 3)
    y=w[mask]@v;pin=np.sum(abs(v[mask])**2)
    return loss(float(np.sum(abs(y)**2)),float(pin))
def operators(jobs,plan):
    bank={};errors=[]
    for dim in plan['dimensions']:
        key='bfit_tail_sem_'+str(dim);d,m=jobs[key]
        for file in ('modal_response.csv','predictions.csv','diagnostics.json'):
            assert sha(d/file)==m['outputs'][file]
        proof=load(d/'diagnostics.json');assert proof['plan']==sha(T/'plan.json')
        modal=[q for q in read(d/'modal_response.csv') if q['target']=='118']
        for law in plan['orders']:
            values=[]
            for hist in ('MM','UU','MU','UM'):
                seq=[r for r in modal if r['history']==hist and r['method']==law]
                assert len(seq)==9
                a=np.empty((3,3),complex)
                for q in seq:
                    i,j=int(q['output_mode']),int(q['input_mode']);a[i,j]=complex(float(q['real']),float(q['imag']))
                    assert abs(float(q['measured_length_um'])-3989.)<1.e-5
                assert np.linalg.norm(a,2)<=1+1.e-7
                values.append(a)
            assert np.max(abs(np.asarray(values)-values[0]))<1.e-9
            bank[dim,law]=values[0]
        for q in read(d/'predictions.csv'):
            if q['target']!='118' or q['scope'] not in SC:continue
            h=q['history'];v=plan['inputs'][h];law=q['method'];sc=q['scope']
            assert v['source_sha']==q['source_sha']
            a=dict(cut_0=v['fund'],cut_y=v['oddY'])
            p=transfer(bank[dim,law],a,v['relY'],sc);delta=p-float(q['raw_transfer_db'])
            assert abs(delta)<1.e-7
            errors.append(dict(history=h,dim=dim,law=law,scope=sc,cut_y_only_db=p,original_db=q['raw_transfer_db'],
                         x_omission_db=delta,table_sha=m['outputs']['modal_response.csv'],id=key))
    return bank,errors
def contrasts(rows):
    for k,v in rows.items():
        if not k.startswith('FFT_'):
            q='FFT_'+v['grid']
            if q in rows:yield 'backend',rows[q],v
    for prefix in ('BP2020.03_','BP2026_','FFT_'):
        for v,w,kind in (*CONTRASTS,('M','U','joint'),('M','F','step'),('F','U','joint'),('U','U25','step_total')):
            a,b=rows.get(prefix+v),rows.get(prefix+w)
            if a and b:yield kind,a,b
    for grid in set(q['grid'] for q in rows.values()):
        a,b=rows.get('BP2026_'+grid),rows.get('BP2020.03_'+grid)
        if a and b:yield 'release',a,b
def evaluate(rows,bank):
    factors=[];pairs=[];model=[]
    for label,a in rows.items():
        for (ord_,law),w in bank.items():
            for sc in SC:
                raw=a[sc+'_tail_db'];est=transfer(w,a,a['Y_at_cut_deg'],sc)
                model.append(dict(label=label,dim=ord_,law=law,scope=sc,observed_tail_db=raw,model_tail_db=est,
                    observed_minus_model_db=raw-est,within_005=abs(raw-est)<=EPS,observed_minus_model_distance_um=a['z_end_um']-a['cut_um']-3989.,
                    source=a['source']))
    for kind,a,b in contrasts(rows):
        delta=lambda k:a[k]-b[k]
        v=dict(kind=kind,first=a['label'],second=b['label'],first_sha=a['source'],second_sha=b['source'])
        for k in ('Y_at_entry_deg','Y_first_straight_deg','Y_middle_arc_deg','Y_last_straight_to_cut_deg',
                  'Y_at_cut_deg','cut_eta_y','z_end_um'):v[k]=delta(k)
        v['Y_at_entry_deg']=wrap(v['Y_at_entry_deg']);v['Y_at_cut_deg']=wrap(v['Y_at_cut_deg'])
        net=sum(v[k] for k in ('Y_at_entry_deg','Y_first_straight_deg','Y_middle_arc_deg','Y_last_straight_to_cut_deg'))
        v.update(unwrapped_deg=net,phase_closure_deg=wrap(net-v['Y_at_cut_deg']))
        assert abs(v['phase_closure_deg'])<1.e-7
        for sc in SC:
            p=dict(**v,scope=sc)
            for name in ('pre_db','tail_db','ruler_db','norm_db','excess_db'):p[name]=delta(sc+'_'+name)
            p.update(pre_after_ruler_db=p['pre_db']-p['ruler_db']+p['norm_db'])
            assert abs(p['pre_after_ruler_db']+p['tail_db']-p['excess_db'])<1.e-8
            alternatives=[]
            for (ord_,law),w in bank.items():
                aa,ab,ba,bb=[transfer(w,r,t['Y_at_cut_deg'],sc) for r,t in ((a,a),(a,b),(b,a),(b,b))]
                ampl=(aa-ba+ab-bb)/2;phase=(aa-ab+ba-bb)/2;remain=p['tail_db']-(aa-bb)
                q=dict(**p,dim=ord_,law=law,aa_db=aa,ab_db=ab,ba_db=ba,bb_db=bb,
                    amplitude_db=ampl,phase_db=phase,interaction_db=aa+bb-ab-ba,residual_db=remain,
                    first_residual_db=a[sc+'_tail_db']-aa,second_residual_db=b[sc+'_tail_db']-bb,
                    phase_only_remainder_db=p['tail_db']-phase,term_closure_db=p['pre_after_ruler_db']+ampl+phase+remain-p['excess_db'])
                assert max(abs(q['term_closure_db']),abs(q['first_residual_db']-q['second_residual_db']-remain))<1.e-8
                q['all_arm_screen']=max(abs(q['first_residual_db']),abs(q['second_residual_db']),abs(remain))<=EPS
                alternatives.append(q);factors.append(q)
            h=next(x for x in alternatives if x['dim']==32 and x['law']=='root')
            for key in ('amplitude_db','phase_db','interaction_db','residual_db'):
                p[key]=h[key];p['min_'+key]=min(v[key]for v in alternatives);p['max_'+key]=max(v[key]for v in alternatives)
            p.update(n_models=len(alternatives),all_arms_supported=sum(x['all_arm_screen'] for x in alternatives),
                     selected_arms_supported=h['all_arm_screen'],selected='root32')
            pairs.append(p)
    return model,pairs,factors
def update(done):
    if not (G/'readings.csv').exists() or 'bfit_tail_sem_32' not in done:return
    h=load(B/'phase118/station.json');p=load(T/'plan.json')
    seq=load(B/'cuda/Z1778_118_M/input.json')['seq']
    a,b,c,d=100.+np.cumsum([t[0] for t in seq])[2:6]
    assert abs(h['edge_um']-d)<1.e-6 and h['source_um']==p['ends']['118']['cut']
    stations=[('first_straight_in',a),('first_straight_out',b),('bridge_out',c),('common_cut',h['source_um'])]
    ffts=[q for q in read(G/'readings.csv') if q['route']=='Z1778_118']
    direct=[q for q in read(B/'continuous_observations.csv') if q['board']=='Z1778' and q['route_id']=='118' and q['scope']=='fund']
    ref={(q['monitor_sha'],q['scope']):q for q in read(B/'reference_audit/observations.csv') if q['board']=='Z1778' and q['route_id']=='118' and q['model']=='fixed'}
    direct=[q for q in direct if (q['monitor_sha256'],'fund') in ref]
    source=dict(code=sha(Path(__file__)),station=sha(B/'phase118/station.json'),operators=sha(T/'plan.json'),
          digest=hashlib.sha256(json.dumps([ffts,direct,list(ref.values())],sort_keys=True).encode()).hexdigest())
    D.mkdir(parents=True,exist_ok=True)
    old=D/'processed.json'
    if old.exists() and load(old)['source']==source:return
    phase=[];panel={}
    for kind,roster in (('fft',ffts),('native',direct)):
        for q in roster:
            digest=q['field_sha'] if kind=='fft' else q['monitor_sha256']
            cache=D/'cache'/(digest+'.json');sources=dict(script=source['code'],station=source['station'],
                monitor=digest,readout=q,reference=[ref[digest,k] for k in SC] if kind=='native' else None)
            if cache.exists() and load(cache)['sources']==sources:
                item=load(cache);z,y=item['budget'],item['profile']
            else:
                if kind=='fft':z,y=fft_case(q,stations)
                else:z,y=native_case(q,ref,stations)
                save(cache,dict(sources=sources,budget=z,profile=y))
            assert z['geometry']==h['route_sha'] and z['label'] not in panel
            panel[z['label']]=z;phase.extend(y)
    bank,test=operators(done,p)
    model,pairs,factors=evaluate(panel,bank)
    for f,records in [('launch',list(panel.values())),('stations',phase),('matrix_test',test),
          ('predicted_tails',model),('contrasts',pairs),('decomposition',factors)]:table(D/(f+'.csv'),records)
    save(old,dict(source=source,cases=len(panel),n_contrasts=len(pairs),n_checks=len(test),
          largest_matrix_error_db=max(abs(q['x_omission_db']) for q in test),largest_closure_db=max(abs(q['term_closure_db']) for q in factors),
          largest_phase_closure_deg=max(abs(q['phase_closure_deg']) for q in pairs),
          definitions=['Loss contrasts are first minus second in dB. Common geometry means the propagation charge cancels exactly.',
          'Direct losses keep every original output and reference. The common incident plane is z=146221 um. The terminal matrix length is 3989 um.',
          'The station interpolation acts separately on sampled powers and unwrapped relative phase, never on endpoint losses. The quadratic repeat is a sensitivity only.',
          'For this planar vertical route the x-odd component is smaller than 1e-9. The terminal operator uses fundamental and y-odd only. Replay tests quantify omitted x-odd sensitivity.',
          'Amplitude and relative phase effects average both replacement orders. Residual includes modal truncation, operator differences, Z offsets and interpolation. Retrospective diagnostic only.'],
          files={f.name:sha(f)for f in D.glob('*.csv')}))
if __name__=='__main__':
    from reduce import done
    update(done())
