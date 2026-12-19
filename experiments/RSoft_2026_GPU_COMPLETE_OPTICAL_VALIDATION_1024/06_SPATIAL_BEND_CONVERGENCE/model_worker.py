"""Locked model fits only, run in a dispatcher slot. Never writes to a legacy path."""
import sys,os,math,collections
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
sys.dont_write_bytecode=True
from prepare_migration import P,V,R,sha
sys.path.insert(0,str(V/'scripts'));sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import read,save,table,load
import models as spec
from frozen_model import partitions
from validation_audit import summary
import numpy as np
M=V/'07_loss_model_fitting'
NR=V/'03_real_geometry_simulations'
def evaluate():
    d=Path.cwd()
    assert d.is_relative_to(P/'models')
    data=load(d/'input.json')
    assert all(sha(V/k)==h for k,h in data['sources'].items())
    labels=data['new_observations']
    for key,record in labels.items():
        f=R/record['evidence']
        assert sha(f)==record['sha256']
        observed=load(f)
        assert observed['name']==key and observed['tier']=='M' and observed['group']=='sweep'
        assert observed['monitor_sha256']==record['monitor_sha256'] and observed['input_fund']>.9999
    old={(q['id'],q['tier']):q for q in read(NR/'beam_pairs.csv')}
    fft={(q['id'],q['tier']):q for q in read(NR/'scalar_pairs.csv')}
    locked=load(M/'splits.json')
    legacy=data['panel']=='legacy72'
    subjects=spec.rows()
    assert len(subjects)==359 and len({x['group'] for x in subjects})==335
    frozen=read(M/'features.csv')
    assert len(frozen)==len(subjects)
    for r,v in zip(subjects,frozen):
        assert r['id']==v['id'] and r['group']==v['group']
        assert all(abs(r[k]-float(v[k]))<1.e-9 for k in spec.XCOL)
    spec.guided_physics(subjects)
    for r in subjects:
        i=r['id'];obs=old.get((i,'M')) if r['source']=='real' else labels.get(i)
        if r['source']=='real':assert obs is not None
        for sc in ('fund','guided'):
            for t in 'MF':r[t+'_'+sc]=float(fft[i,t][sc+'_db'])
            r[sc]=float(obs[sc+'_db']) if obs else float('nan')
        r['monitor']=obs['monitor_sha256'] if obs else None
        r['version']='2020.03' if r['source']=='real' else '2026'
        r['quality']=obs.get('status','original_label') if obs else None
    scores=[];details=[];params={};folds=[]
    for key in data['splits']:
        split=locked[key]
        a,b,t=partitions(subjects,split,lambda r:r['source']=='real' if legacy else True)
        assert min(map(len,(a,b,t)))>0
        if not legacy:
            for name,idx in zip(('training','calibration','holdout'),(a,b,t)):
                assert [subjects[i]['id'] for i in idx]==split[name]
        folds.append(dict(split=key,training=len(a),calibration=len(b),holdout=len(t),
         n_train_2026=sum(subjects[i]['version']=='2026' for i in a),n_test_2026=sum(subjects[i]['version']=='2026' for i in t),
         questionable_labels=sum(subjects[i]['quality']=='UNCONVERGED' for i in np.r_[a,b,t]),
         groups_holdout=len({subjects[i]['group'] for i in t}),group_disjoint=True,legacy_replay=legacy))
        x=np.array([[r[c] for c in spec.XCOL] for r in subjects]);kinds=np.array([r['kind'] for r in subjects])
        outside=((x[t]<x[a].min(0)-1.e-6)|(x[t]>x[a].max(0)+1.e-6)).any(1)|~np.isin(kinds[t],kinds[a])
        for sc in ('fund','guided'):
            y=np.array([r[sc] for r in subjects]);assert np.isfinite(y[np.r_[a,b,t]]).all()
            for method,estimate,co in spec.predictions(subjects,sc,a,b,t):
                marker=dict(split=key,scope=sc,method=method,target='BeamPROP_M')
                params[key+'__'+sc+'__'+method]=co
                calibrated=collections.defaultdict(list)
                for j,err in zip(b,abs(estimate[:len(b)]-y[b])):
                    calibrated[subjects[j]['group']].append(err)
                pp=sorted(max(q) for q in calibrated.values())
                rad=pp[min(len(pp),math.ceil(.9*(len(pp)+1)))-1]
                pred=estimate[len(b):]
                block=[]
                for j,v,off in zip(t,pred,outside):
                    r=subjects[j]
                    block.append(dict(**marker,id=r['id'],source=r['source'],kind=r['kind'],outside_feature_box=bool(off),
                         group=r['group'],true_db=y[j],estimate_db=v,residual_db=v-y[j],lower_db=v-rad,upper_db=v+rad,
                         monitor_sha256=r['monitor'],version=r['version'],metering_status=r['quality']))
                measured=summary(block)
                scores.append(dict(**marker,n_train=len(a),n_cal=len(b),n_test=len(t),n_outside=int(sum(outside)),
                     **measured,cal_groups=len(pp),radius90_db=rad,empirical_interval_fraction=float(np.mean(abs(pred-y[t])<=rad)),
                     negative_predictions=int(sum(pred<0)),panel=data['panel']))
                details+=block
    assert len(scores)==len(data['splits'])*12*2
    drift=[]
    if legacy:
        prior={(r['split'],r['scope'],r['method']):r for r in read(V/'model_validation.csv')}
        assert len(scores)==len(prior)==72
        for r in scores:
            p=prior[r['split'],r['scope'],r['method']]
            diff=[]
            for k,v in p.items():
                if str(r[k])==v:continue
                diff.append(abs(float(r[k])-float(v)))
            drift.append(max(diff,default=0.))
        assert max(drift)<1.e-8,max(drift)
    table(d/'scores.csv',scores)
    table(d/'splits.csv',folds)
    table(d/'holdout_predictions.csv',details)
    save(d/'parameters.json',params)
    save(d/'verified.json',dict(inputs=sha(d/'input.json'),worker_sha=sha(Path(__file__)),panel=data['panel'],
       n_predictions=len(details),n_scores=len(scores),largest_replay_difference=max(drift,default=None),
       scores_sha=sha(d/'scores.csv'),raw_sha=sha(d/'holdout_predictions.csv'),n_labels_2026=len(labels)))
    print(data['panel'],len(scores),len(details),max(drift,default=None))
if __name__=='__main__':evaluate()
