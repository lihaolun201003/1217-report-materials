"""Audit disjoint calibration/validation groups and independently reduce predictions.

Record model definitions before the untouched native sweeps. An early inspection of
real parts is distinct from a prospective test on the new BeamPROP endpoints.
"""
from common import *
import argparse,statistics
from collections import Counter,defaultdict
import itertools
PT=ROOT/'07_loss_model_fitting'
NR=ROOT/'03_real_geometry_simulations'
SIG=PT/'protocol.json'
COLUMNS=['r2','rmse_db','mae_db','max_abs_db','q95_abs_db','residual_mean_db','q05_db','median_db','q95_db']
def fixed():
    paths=[PT/'splits.json',PT/'features.csv',PT/'real_priority/model_validation.csv',
           PT/'real_priority/held_out_predictions.csv',PT/'propagator/full_route/declaration.json',
           PT/'propagator/s24w_calibration.csv',PT/'propagator/s16w_calibration.csv',
           ROOT/'04_parameter_sweep/initial.json',ROOT/'04_parameter_sweep/adaptive.json']
    return {p.relative_to(ROOT).as_posix():sha(p) for p in paths+
         [Path(__file__).parent/(f+'.py') for f in ('models','modal_proxy','sem','sem_forward','sweep','validation_audit')]}
def register():
    if SIG.exists():
        status=jread(SIG)
        assert status['inputs']==fixed()
        return status
    status={}
    for k in ['sweep','adaptive','sweepF']:
        state=[f for f in (S/'beam_mode').glob('*/'+k+'/*/attempt-*/running.json')]
        status[k]=len(state)
    assert max(status.values())==0,status
    z=dict(utc=utc(),inputs=fixed(),already_started=status,
          target_native=['sweep','adaptive'],main_predictor='straight_s24w',
          note='Real M endpoints and independent FFT scans inspected. No new native sweep endpoints at registration. No geometry surrogate fills the finite database.')
    jwrite(SIG,z)
    print('model declaration',z['utc'],status)
    return z

def percentile(v,p):
    t=(len(v)-1)*p
    j=int(t);w=t-j
    return v[j]+w*(v[min(j+1,len(v)-1)]-v[j])
def summary(sample):
    sig=[float(a['true_db']) for a in sample]
    delta=[float(a['estimate_db'])-v for v,a in zip(sig,sample)]
    assert max(abs(d-float(r['residual_db'])) for d,r in zip(delta,sample))<3e-12
    n=len(sig)
    y=math.fsum(sig)/n
    sse=math.fsum(x*x for x in delta);tss=math.fsum((x-y)**2 for x in sig)
    a=sorted(delta);b=sorted(abs(x) for x in delta)
    return dict(n=n,r2=None if tss<1.e-24 else 1-sse/tss,rmse_db=math.sqrt(sse/n),mae_db=math.fsum(b)/n,
        max_abs_db=b[-1],q95_abs_db=percentile(b,.95),residual_mean_db=math.fsum(delta)/n,
        q05_db=percentile(a,.05),median_db=percentile(a,.5),q95_db=percentile(a,.95),
        over_005=sum(x>.005 for x in b),largest_id=sample[max(range(n),key=lambda i:abs(delta[i]))]['id'])

def assess(real=False):
    conf=register()
    feats={q['id']:q for q in cread(PT/'features.csv')}
    assert len(feats)==359 and len({r['group'] for r in feats.values()})==335
    groups=jread(PT/'splits.json')
    design=[]
    for key,m in groups.items():
        sets=[]
        a=dict(split=key)
        for k in ['training','calibration','holdout']:
            ids=m[k]
            assert len(ids)==len(set(ids)) and set(ids)<=set(feats)
            v={feats[i]['group'] for i in ids};sets.append(v)
            a[k+'_rows']=len(ids);a[k+'_groups']=len(v)
        assert all(not left.intersection(right) for left,right in itertools.combinations(sets,2))
        design.append(a)
    dest=PT/'real_priority' if real else PT
    scores=cread((dest if real else ROOT)/'model_validation.csv')
    out=cread(dest/'held_out_predictions.csv')
    assert len(scores)==(24 if real else 120)
    native={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    b=defaultdict(list)
    for r in out:
        group=r['split'];i=r['id'];t={'initial':'sweep','real':'M','adaptive':'adaptive'}[feats[i]['source']]
        w=native[i,t]
        assert r['kind']==feats[i]['kind'] and w['monitor_sha256']==r['monitor_sha256']
        assert math.isclose(float(r['true_db']),float(w[r['scope']+'_db']),abs_tol=1.e-11)
        b[group,r['scope'],r['method']].append(r)
    assert len(b)==len(scores)
    breakdown=[];verification=[]
    for row in scores:
        g=row['split'];spec=groups[g]
        test=b[g,row['scope'],row['method']]
        assert [v['id'] for v in test]==spec['holdout']
        details=dict(split=g,scope=row['scope'],method=row['method'])
        n=summary(test)
        err=max(abs(float(row[k])-n[k]) for k in COLUMNS)
        assert err<3.e-10 and n['n']==int(row['n_test'])
        assert len(spec['training'])==int(row['n_train']) and len(spec['calibration'])==int(row['n_cal'])
        h=float(row['radius90_db'])
        covered=0
        for r in test:
            f=float(r['estimate_db']);a=float(r['true_db'])
            assert abs(float(r['upper_db'])-f-h)<3.e-10 and abs(float(r['lower_db'])-f+h)<3.e-10
            covered+=int(abs(f-a)<=h)
        assert abs(covered/n['n']-float(row['empirical_interval_fraction']))<3.e-10
        verification.append(dict(**details,max_stat_replay_diff=err,inside=covered,n=n['n'],above005=n['over_005'],worst_id=n['largest_id']))
        for attribute in ['kind','outside_feature_box']:
            for value in sorted({r[attribute] for r in test}):
                trials=[r for r in test if r[attribute]==value]
                breakdown.append(dict(**details,split_by=attribute,value=value,**summary(trials)))
    cwrite(dest/'residual_subgroups.csv',breakdown)
    cwrite(dest/'statistic_check.csv',verification)
    cwrite(PT/'group_check.csv',design)
    print('independent metrics',len(scores),'predictions',len(out),'peak',max(v['max_stat_replay_diff'] for v in verification))
    if not real:
        for r in scores:
            if r['method']==conf['main_predictor'] and r['scope']=='fund':print(r['split'],r['mae_db'],r['max_abs_db'])
        check_aux(feats,native)
def check_aux(feats,native):
    # F/U do not enter any geometry fit. Predict each grid with the measured
    # straight beat *on that grid*. No tuning based on the device outputs.
    table=cread(PT/'propagator/s24w_response.csv')
    refs={(r['id'],r['tier']):r for r in table}
    out=[];by=defaultdict(list)
    for i,f in feats.items():
        for k in ['F','U']:
            t=k if f['source']=='real' else 'sweepF' if k=='F' else None
            if not t or (i,t) not in native:continue
            n=native[i,t];p=refs[i,k]
            for s in ['fund','guided']:
                model=float(p[s+'_db']);obs=float(n[s+'_db'])
                a=dict(id=i,kind=f['kind'],source=f['source'],tier=t,scope=s,true_db=obs,estimate_db=model,residual_db=model-obs,
                   raw_sha256=n['monitor_sha256'],control_id=p['record_id'])
                out.append(a)
                subset='priority' if f['primary']=='True' else f['source']
                by[t,s,subset].append(a)
    assert sum(r['tier']=='F' for r in out)==346 and sum(r['tier']=='sweepF' for r in out)>=72
    cwrite(PT/'supplementary_native.csv',out)
    cwrite(PT/'supplementary_scores.csv',[dict(tier=t,scope=s,subset=m,**summary(v)) for (t,s,m),v in sorted(by.items())])
def chronology():
    reg=register()
    attempted={r['attempt_dir']:r for r in cread(ROOT/'native_simulation_ledger.csv')}
    rows=[]
    for b in cread(NR/'beam_pairs.csv'):
        if b['tier'] not in ('sweep','adaptive','sweepF'):continue
        v=attempted[b['path']]
        assert v['start_utc']>reg['utc'] and v['monitor_sha256']==b['monitor_sha256']
        rows.append(dict(id=b['id'],tier=b['tier'],method_lock=reg['utc'],native_started=v['start_utc'],native_completed=v['end_utc'],
              raw_hash=v['monitor_sha256']))
    assert sum(a['tier'] in ('sweep','adaptive') for a in rows)==186
    cwrite(PT/'chronology.csv',rows)
if __name__=='__main__':
    if '--chronology' in sys.argv:chronology()
    else:assess('--real' in sys.argv)

