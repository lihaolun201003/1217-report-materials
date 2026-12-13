"""Group splits locked before the stop. Zero new field solves.
The two reduced regional cohorts are retrospective. M and F FFT labels
remain separated from the native M test in every table.
"""
from models import *
from validation_audit import register,summary,assess
def partitions(rows,spec,allow):
    lookup={r['id']:i for i,r in enumerate(rows)}
    chosen=[]
    for label in ['training','calibration','holdout']:
        chosen.append(np.array([lookup[i] for i in spec[label] if i in lookup and allow(rows[lookup[i]])],dtype=int))
    groups=[{rows[i]['group'] for i in g} for g in chosen]
    assert not (groups[0]&groups[1] or groups[0]&groups[2] or groups[1]&groups[2])
    return chosen
def fitted(subjects,spec,source):
    fft={(r['id'],r['tier']):r for r in cread(NR/'scalar_pairs.csv')}
    native={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    real=source=='BeamPROP_M'
    for r in subjects:
        i=r['id']
        for sc in api.SCOPES:
            for t in 'MF':r[t+'_'+sc]=float(fft[i,t][sc+'_db'])
            if real and r['source']!='real':
                r[sc]=math.nan
            else:r[sc]=float((native[i,'M'] if real else fft[i,'F'])[sc+'_db'])
    results=[];preds=[];design=[];params={}
    for key,fold in spec.items():
        if real and key not in ['real_priority','angle_30_to_60','height_400_plus']:continue
        if not real and key=='real_priority':continue
        a,b,t=partitions(subjects,fold,lambda r:r['source']=='real' if real else True)
        assert min(len(a),len(b),len(t))>0
        label=key if real else key.replace('adaptive_native','adaptive_grid')
        design.append(dict(split=label,target=source,registered_split=key,
                  planned_train=len(fold['training']),used_train=len(a),calibration=len(b),test=len(t),
                  planned_holdout=len(fold['holdout']),test_groups=len({subjects[i]['group'] for i in t}),
                  interpretation='frozen real geometry holdout' if key=='real_priority' else
                              'regional subset, real geometries only' if real else 'FFT F comparison, no native scan'))
        x=np.array([[r[c] for c in XCOL] for r in subjects]);kinds=np.array([r['kind'] for r in subjects])
        out=((x[t]<x[a].min(0)-1.e-6)|(x[t]>x[a].max(0)+1.e-6)).any(1)|~np.isin(kinds[t],kinds[a])
        for sc in api.SCOPES:
            y=np.array([r[sc] for r in subjects])
            assert np.isfinite(y[np.r_[a,b,t]]).all()
            for method,v,co in predictions(subjects,sc,a,b,t):
                if not real and method=='independent_F':continue # identical label
                calib=defaultdict(list)
                for j,d in zip(b,abs(v[:len(b)]-y[b])):calib[subjects[j]['group']].append(d)
                u=sorted(max(g) for g in calib.values())
                rad=u[min(len(u),math.ceil(.9*(len(u)+1)))-1]
                val=v[len(b):]
                basic=dict(split=label,scope=sc,method=method,target=source)
                params[label+'__'+sc+'__'+method]=co
                group=[]
                for j,m,off in zip(t,val,out):
                    r=subjects[j];i=r['id']
                    group.append(dict(**basic,id=i,source=r['source'],kind=r['kind'],outside_feature_box=bool(off),group=r['group'],
                           true_db=y[j],estimate_db=m,residual_db=m-y[j],lower_db=m-rad,upper_db=m+rad,
                           monitor_sha256=native[i,'M']['monitor_sha256'] if real else None,
                           fft_result_sha256=fft[i,'F']['result_sha256'] if not real else None))
                v0=summary(group)
                orig=scores(y[t],val)
                assert all(abs(v0[k]-w)<2e-10 for k,w in orig.items() if w is not None)
                results.append(dict(**basic,n_train=len(a),n_cal=len(b),n_test=len(t),n_outside=int(sum(out)),
                         **v0,cal_groups=len(u),radius90_db=rad,empirical_interval_fraction=mean(abs(val-y[t])<=rad),
                         negative_predictions=int(sum(val<0))))
                preds.extend(group)
    return results,preds,design,params
def run():
    conf=register();assess(True)
    locked=jread(MOD/'splits.json')
    x=rows();guided_physics(x)
    assert len(x)==359 and len({r['group'] for r in x})==335
    design=[]
    for real in [True,False]:
        results,preds,folds,params=fitted(x,locked,'BeamPROP_M' if real else 'independent_FFT_F')
        design.extend(folds)
        if real:
            frozen=cread(MOD/'real_priority/model_validation.csv')
            assert len(results)==72 and len(frozen)==24
            for r,q in zip(results,frozen):
                assert r['split']==q['split']=='real_priority'
                for k,w in q.items():
                    if str(r[k])!=w:assert abs(float(r[k])-float(w))<1.e-9,(k,r[k],w)
            target=ROOT/'model_validation.csv';sub=MOD
        else:
            assert len(results)==88
            target=MOD/'fft_validation.csv';sub=MOD/'fft_check'
        cwrite(target,results)
        cwrite(sub/'held_out_predictions.csv',preds)
        jwrite(sub/'model_parameters.json',dict(config=conf['main_predictor'],features=XCOL,models=params))
        for r in results:
            if r['method']==conf['main_predictor'] and r['scope']=='fund':
                print(r['target'],r['split'],r['n_test'],np.round([r['r2'],r['mae_db'],r['max_abs_db'],r['empirical_interval_fraction']],6))
    cwrite(MOD/'frozen_splits.csv',design)
    native={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    assert not any(t in ('sweep','sweepF','adaptive') for i,t in native)
    db={(r['id'],r['tier']):r for r in cread(MOD/'propagator/s24w_response.csv')}
    extra=[];sub=defaultdict(list);points=[]
    initial=jread(SW/'initial.json');ledger={r['attempt_dir']:r for r in cread(ROOT/'native_simulation_ledger.csv')}
    for r in x:
        i=r['id']
        for t in 'FU':
            if (i,t) not in native:continue
            a=native[i,t];u=db[i,t]
            if r['source']!='real':
                d=initial[i]
                y=ledger[a['path']]
                assert y['monitor_sha256']==a['monitor_sha256']
                assert uid(jread((S/a['path']).parent/'input.json')['sequence'])==uid(d['sequence'])
                assert abs(float(a['length_um'])*.001-d['stats']['length_mm'])<1.e-8
                points.append(dict(id=i,tier=t,family=d['family'],theta_deg=d['theta'],height_um=d['height'],
                       R_mm=d['R'],registered=conf['utc'],start_utc=y['start_utc'],end_utc=y['end_utc'],
                       reached_after_registration=y['start_utc']>conf['utc'],sequence_sha256=uid(d['sequence']),
                       path=a['path'],monitor_sha256=a['monitor_sha256'],ref_path=a['ref_path'],fund_db=a['fund_db'],
                       guided_db=a['guided_db'],predicted_fund_db=u['fund_db'],predicted_guided_db=u['guided_db'],
                       delta_fund_db=float(u['fund_db'])-float(a['fund_db']),delta_guided_db=float(u['guided_db'])-float(a['guided_db'])))
            for sc in api.SCOPES:
                y=float(a[sc+'_db']);pred=float(u[sc+'_db'])
                v=dict(id=i,tier=t,scope=sc,kind=r['kind'],priority=r['primary'],true_db=y,estimate_db=pred,residual_db=pred-y,
                          monitor_sha256=a['monitor_sha256'],calibrated_record=u['record_id'])
                extra.append(v)
                sub[t,sc,r['source']].append(v)
                if r['primary']:sub[t,sc,'priority'].append(v)
    assert len(extra)==180 and len(points)==2
    cwrite(SW/'native_sweep.csv',points)
    cwrite(MOD/'supplementary_native.csv',extra)
    cwrite(MOD/'supplementary_scores.csv',[dict(tier=t,scope=s,subset=q,**summary(g)) for (t,s,q),g in sorted(sub.items())])
    jwrite(MOD/'frozen_protocol.json',dict(registered=conf['utc'],original=sha(MOD/'protocol.json'),real_holdout_sha256=sha(MOD/'real_priority/held_out_predictions.csv'),
           observations=sha(NR/'beam_pairs.csv'),frozen_after=utc(),real_primary_matches=True,
           primary_models=12,real_geometry_panel=173,real_holdout=38,independent_fft_controls=186,native_scan_M=0,selective_native_scan_U=len(points),
           note='Real priority is group-disjoint. Regional tests retain real rows under existing splits. FFT F labels are a sensitivity analysis, not independent native data.'))
if __name__=='__main__':run()
