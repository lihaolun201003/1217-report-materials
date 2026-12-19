"""Materialize a fit only after its exact predeclared labels have arrived."""
from aggregate import *
from prepare_migration import queue
M=V/'07_loss_model_fitting'
GROUPS={'legacy72':['real_priority','angle_30_to_60','height_400_plus'],
        'regions72':['angle_30_to_60','height_400_plus','radius_40_plus'],'adaptive24':['adaptive_native']}
def sources():
    files=[M/p for p in ('features.csv','splits.json','protocol.json','propagator/s16w_response.csv','propagator/s24w_response.csv')]
    files+=[V/'scripts'/p for p in ('models.py','frozen_model.py','validation_audit.py')]
    files+=[V/'model_validation.csv',NR/'beam_pairs.csv',NR/'scalar_pairs.csv']
    return {x.relative_to(V).as_posix():sha(x) for x in files}
def update(new,done):
    lookup={q['name']:q for q in new if q['group']=='sweep' and q['tier']=='M'}
    meta=load(M/'splits.json')
    old={(x['split'],x['scope'],x['method']):x for x in read(V/'model_validation.csv')}
    original={k for k,r in old.items() if k[0]=='real_priority'}
    assert len(old)==72 and len(original)==24
    allrows={k:dict(old[k],panel='legacy_reduced' if k not in original else 'legacy_full') for k in old}
    coverage=[];science=[];joined=[]
    for label,groups in GROUPS.items():
        folder=P/'models'/label
        expected={key for split in groups for values in meta[split].values() for key in values if key.startswith('s')} if label!='legacy72' else set()
        todo=expected-set(lookup)
        assert len(expected)=={'legacy72':0,'regions72':136,'adaptive24':186}[label]
        task='bfit_'+label
        if not todo and not (P/('49_'+label+'.queue.jsonl')).exists():
            folder.mkdir(exist_ok=True,parents=True)
            labels={}
            for name in sorted(expected):
                x=lookup[name]
                labels[name]=dict(fund_db=x['fund_db'],guided_db=x['guided_db'],status=x['status'],monitor_sha256=x['monitor_sha256'],
                       evidence=evidence(x),sha256=sha(R/evidence(x)))
            plan=dict(panel=label,splits=groups,sources=sources(),new_observations=labels)
            f=folder/'input.json'
            if f.exists():assert load(f)==plan
            else:save(f,plan)
            jobs=[dict(id=task,lane='post',cmd=['python','-B','../../model_worker.py'],cwd=folder.relative_to(R).as_posix(),
                priority=6.4,threads=1,ram=360,group='bfit',limit=1,timeout=1800,
                expects=['scores.csv','holdout_predictions.csv','verified.json','splits.csv','parameters.json'],
                deps=[lookup[k]['id'] for k in sorted(expected)])]
            queue(P/('49_'+label+'.queue.jsonl'),jobs)
        if task in done:
            d,m=done[task];v=load(d/'verified.json')
            assert v['panel']==label and m['inputs']['input.json']==v['inputs']
            assert v['scores_sha']==m['outputs']['scores.csv']==sha(d/'scores.csv')
            assert v['raw_sha']==m['outputs']['holdout_predictions.csv']
            for q in read(d/'scores.csv'):
                idx=q['split'],q['scope'],q['method']
                if label=='legacy72' and q['split']!='real_priority':continue
                allrows[idx]=q
            joined.extend(read(d/'splits.csv'))
            science.append(dict(id=task,status='PARTIALLY_VALIDATED',evidence=(d/'verified.json').relative_to(R).as_posix(),
                reason='采用原先锁定、几何分组互斥的训练、校准与留出集。指标仅用于预测评估。'))
        coverage.append(dict(panel=label,expected_new_labels=len(expected),new_labels_available=len(expected)-len(todo),
            missing_labels=len(todo),n_scores=len(groups)*24,task=task,replayed=task in done,missing_ids=' '.join(sorted(todo))))
    table(P/'model_validation.csv',[allrows[k] for k in sorted(allrows)])
    table(P/'model_fit_coverage.csv',coverage)
    table(P/'model_splits.csv',joined)
    table(P/'model.science.csv',science)
    table(P/'model_coverage_120.csv',[
       dict(split=g,scope=s,method=m,planned_holdout=len(config['holdout']),measured_holdout=allrows.get((g,s,m),{}).get('n_test'),
            full_group_verified=(g,s,m) in allrows and int(allrows[g,s,m]['n_test'])==len(config['holdout']),
            panel=allrows.get((g,s,m),{}).get('panel'))
       for g,config in meta.items() for s in SC for m in sorted({r['method'] for r in old.values()})])
