"""Compare three-component complex outputs of signed E/F devices to native monitors.
Both direct observations and phase transport over the sub-step endpoint mismatch are retained.
"""
from aggregate import *
import numpy as np
from pose_modal_post import Z,M
from statistics import median
N=Z/'native';D=Z/'complex_outputs';beat=WH/'straight_beat/calibration.csv'
def wrap(q):return (q+180.)%360.-180.
def capacity(u,v):
    # Supremum of |u* A u - v* A v| over all effects 0 <= A <= I.
    p=float(np.vdot(u,u).real);q=float(np.vdot(v,v).real);h=float(abs(np.vdot(u,v))**2)
    fidelity=min(1.,max(0.,h/(p*q)))
    upper=.5*(math.sqrt(max(0.,(p-q)**2+4*p*q*(1-fidelity)))+abs(p-q))
    H=np.outer(u,u.conj())-np.outer(v,v.conj())
    w=np.linalg.eigvalsh(H)
    assert abs(upper-max(abs(w[0]),abs(w[-1])))<1.e-7
    return fidelity,math.sqrt(1.-fidelity),upper
def model_delta(v,launch,method,case,tag,T,U,g):
    r=case['arms'][tag];L=r['length_mm']*1000+200
    dz=float(v['z_end_um'])-L
    assert abs(dz-float(v['z_error_um']))<1.e-7 and abs(dz)<1.05*float(v['dz_um'])
    Y=launch;pred=T@Y;ref=U@Y;u=np.asarray([float(v['end_fund']),float(v['end_oddX']),float(v['end_oddY'])])
    assert abs(sum(u)-float(v['end_guided']))<1.e-9
    p0=float(v['end_phase_fund_deg'])
    ph=np.asarray([0.]+[wrap(float(v['end_phase_'+j+'_deg'])-p0) for j in ('x','y')])
    correction=np.asarray([0.]+[-dz*g[v['tier'],j] for j in ('X','Y')]);aligned=wrap(ph+correction)
    raw=np.sqrt(u)*np.exp(1j*np.deg2rad(ph));state=np.sqrt(u)*np.exp(1j*np.deg2rad(aligned))
    predphase=np.angle(pred/pred[0],deg=True);p=abs(pred)**2
    ok=(p>1.e-6)&(u>1.e-6)
    phase_only=np.sqrt(u)*np.exp(1j*np.deg2rad(np.where(ok,predphase,aligned)))
    physical=capacity(state,pred);old=capacity(raw,pred);phase=capacity(state,phase_only)
    row=dict(grid=v['tier'],method=method,readout_pass=v['status']=='PARTIALLY_VALIDATED',native_z_error_um=dz,
           phase_reference='historical straight beat, first-order correction restricted to endpoint rounding',
           native_fund=u[0],predicted_fund=p[0],native_guided=u.sum(),predicted_guided=p.sum(),
           raw_fidelity=old[0],aligned_fidelity=physical[0],normalized_distance=physical[1],
           maximum_power_difference_unnormalized=physical[2],phase_only_distance=phase[1],
           phase_only_maximum_power_difference=phase[2],raw_maximum_power_difference=old[2],
           discarded_native_window_power=float(v['end_window'])-u.sum())
    for sc,i in (('fund',1),('guided',3)):
        value=-20.*math.log10(np.linalg.norm(pred[:i])/np.linalg.norm(ref[:i]));observed=float(v[sc+'_db'])
        pred_reference=-20*math.log10(np.linalg.norm(ref[:i])/np.linalg.norm(Y[:i]))
        native_reference=-10*math.log10(float(v['ref_'+sc])/float(v['input_'+sc]))
        row.update({sc+'_native_db':observed,sc+'_predicted_db':value,sc+'_error_db':value-observed,
               sc+'_ruler_contribution_db':native_reference-pred_reference,sc+'_within005':abs(value-observed)<=EPS})
    for j,axis in enumerate(('X','Y'),1):
        row.update({axis+'_native_power':u[j],axis+'_model_power':p[j],axis+'_native_deg':ph[j] if u[j]>1.e-6 else None,
              axis+'_model_deg':predphase[j] if p[j]>1.e-6 else None,axis+'_correction_deg':correction[j],
              axis+'_raw_error_deg':wrap(predphase[j]-ph[j]) if ok[j] else None,
              axis+'_aligned_error_deg':wrap(predphase[j]-aligned[j]) if ok[j] else None})
    return row
def update(native,done):
    if len(readq(Z/'quality.csv'))<12:return
    index={r['id']:r for r in read(N/'native_jobs.csv') if r['family']!='A'}
    labels=load(Z/'plan.json')['labels'];protocol=load(N/'protocol.json')
    selected={};allids={}
    for v in native:
        if v['tier'] not in ('M','F','U') or not v.get('fund_db'):continue
        k=v['id']
        if v['group'] in ('sweep','efpure'):
            code=v['name'];tag='pure'
            if len(code)!=14 or code[1:13] not in labels or code[-1] not in 'EF':continue
            pair,arm=code[1:13],code[-1]
        elif k in index:
            entry=index[k];tag=entry['launch'];pair=entry['pair'];arm=entry['family']
        else:continue
        assert k in done
        key=(pair,arm,v['tier'],tag)
        assert key not in selected
        selected[key]=v;allids[k]=[v['monitor_sha256'],v['status'],v['reference_sha256']]
    if not selected:return
    D.mkdir(exist_ok=True)
    stamp=dict(code=sha(Path(__file__)),arms=allids,model=sha(Z/'quality.csv'),calibration=sha(beat),protocol=sha(N/'protocol.json'))
    signature=D/'processed.json'
    if signature.is_file() and load(signature)==stamp and (D/'summary.csv').exists():return
    g={(r['tier'],r['axis']):math.degrees(float(r['rate_rad_um'])) for r in read(beat)}
    matrices={};hashes={}
    for record in read(Z/'quality.csv'):
        d,m=done[record['id']];f=d/'operators.npz';assert sha(f)==record['operator_sha']==m['outputs']['operators.npz']
        with np.load(f,allow_pickle=False) as ops:
            for k in ops.files:
                matrices[k]=ops[k];hashes[k]=record['operator_sha']
    data={};pairs=[]
    for (pair,arm,t,tag),v in sorted(selected.items()):
        case=labels[pair];a=case['arms'][arm];d,m=done[v['id']]
        assert m['outputs']['out.mon']==v['monitor_sha256']
        assert sha(d/'design.ind')==v['input_sha256'] and m['outputs']['out.fld']==v['field_sha256']
        nativecase=load(d/'case.json');assert nativecase['basis_sha256']==protocol['profiles']
        assert np.max(abs(np.array(nativecase['sequence'])-np.array(a['sequence'])))<1.e-7
        vector=protocol['launch'][tag];u=np.array([complex(*w) for w in vector['vector']])
        assert sha(d/('basis0.dat' if tag=='pure' else 'incident.dat'))==vector['incident_sha256']
        for model in M:
            key=a['name']+'_'+model;T,U=matrices[key]
            q=model_delta(v,u,model,case,arm,T,U,g)
            data[pair,arm,t,tag,model]=dict(id=v['id'],pair=pair,family=arm,launch=tag,
              positive_height=case['height_um']>0,dual_local=case['dual_local'],**q,
              monitor_sha=v['monitor_sha256'],reference_sha=v['reference_sha256'],operator_sha=hashes[key],
              source_sha=vector['incident_sha256'],evidence=v['evidence_path'])
    for (pair,arm,t,tag,model),a in data.items():
        if arm!='E':continue
        b=data.get((pair,'F',t,tag,model))
        if not b:continue
        for sc in SC:
            errA=a[sc+'_error_db'];errB=b[sc+'_error_db'];delta=errB-errA
            passed=abs(delta)<=EPS;both=max(abs(errA),abs(errB))<=EPS
            phases=[abs(v[axis+'_aligned_error_deg']) for v in (a,b) for axis in ('X','Y') if v[axis+'_aligned_error_deg'] is not None]
            pairs.append(dict(pair=pair,scope=sc,grid=t,launch=tag,method=model,positive_height=a['positive_height'],dual_local=a['dual_local'],
               E_error_db=errA,F_error_db=errB,contrast_error_db=delta,
               ruler_delta_error_db=b[sc+'_ruler_contribution_db']-a[sc+'_ruler_contribution_db'],both_arms_within005=both,
               contrast_within005=passed,contrast_only_within005=passed and not both,
               max_abs_phase_error_deg=max(phases) if phases else None,
               max_normalized_distance=max(v['normalized_distance'] for v in (a,b)),
               max_phase_only_distance=max(v['phase_only_distance'] for v in (a,b)),
               native_readout_ok=a['readout_pass'] and b['readout_pass'],E_id=a['id'],F_id=b['id']))
    table(D/'arms.csv',list(data.values()));table(D/'pairs.csv',pairs)
    grouped=defaultdict(list);stats=[]
    for a in pairs:
        for cohort in ('signed','local_positive'):
            if cohort=='local_positive' and not (a['positive_height'] and a['dual_local']):continue
            grouped[cohort,a['scope'],a['grid'],a['launch'],a['method']].append(a)
    for (cohort,sc,t,tag,model),q in sorted(grouped.items()):
        rows=[a for a in q if a['native_readout_ok']]
        if not rows:continue
        good=[a for a in rows if a['contrast_within005']]
        phase=[a['max_abs_phase_error_deg'] for a in good if a['max_abs_phase_error_deg'] is not None]
        stats.append(dict(cohort=cohort,scope=sc,grid=t,launch=tag,method=model,pairs=len(q),readout_ok=len(rows),
          arm_pair_within005=sum(a['both_arms_within005'] for a in rows),contrast_within005=len(good),
          cancellation=sum(a['contrast_only_within005'] for a in rows),
          contrast_mae_db=sum(abs(a['contrast_error_db']) for a in rows)/len(rows),
          max_abs_contrast_error_db=max(abs(a['contrast_error_db']) for a in rows),
          peak_abs_ruler_error_db=max(abs(a['ruler_delta_error_db']) for a in rows),
          phase_checked_when_delta_passes=len(phase),peak_phase_error_deg_when_delta_passes=max(phase,default=None),
          median_phase_error_deg_when_delta_passes=median(phase) if phase else None,
          median_phase_only_distance_when_delta_passes=median(v['max_phase_only_distance'] for v in good) if good else None))
    if stats:table(D/'summary.csv',stats)
    save(signature,stamp)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
