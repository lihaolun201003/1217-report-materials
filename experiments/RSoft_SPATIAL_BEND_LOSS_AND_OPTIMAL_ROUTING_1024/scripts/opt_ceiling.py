"""Additional fixed-count sensitivity design from existing continuous-path data.
Every constraint compares the peak with O0 in the *same* scenario.
"""
from common import *
from wave_collect import W,LEVELS,CASES,bank,case_values
from opt_compare import CORE,CHECK,M,scenarios,Q
import argparse
def profiles():
    data=cread(M/'candidate_costs.csv')
    h=sha(M/'history_sources.json')
    history=scenarios(data)
    assert h==sha(M/'history_sources.json')
    profiles={k:v for (k,s),v in history.items() if s=='fund'}
    stats=cread(W/'results.csv')
    done={(r['level'],r['case']) for r in stats}
    evidence=dict(jread(M/'history_sources.json')['files'])
    for level in LEVELS:
        ref=bank(level)
        assert [q['route_hash'] for q in ref]==[r['route_hash'] for r in data]
        for u in CASES:
            if not all((l,u) in done for l in LEVELS):continue
            profiles[level+'_'+u]=case_values(level,u,ref)[0]
            source=W/(level+'_'+u+'.csv.gz')
            evidence[source.relative_to(ROOT).as_posix()]=sha(source)
    assert len(profiles)==22
    return data,profiles,evidence
def lifts():
    rows,prof,ev=profiles()
    y=np.array([[round(float(t)*Q) for t in x] for x in prof.values()],dtype='int64')
    lo=np.array([n for n,r in enumerate(rows) if r['variant']=='0'])
    sel=lambda t:lo+np.array(jread(M/t/'solution.json')['selected_indices'])
    baseline=y[:,sel('O0')].max(axis=1)
    delta=y-baseline[:,None]
    excess=delta.max(axis=0)
    ok=excess<=0
    b=np.minimum.reduceat(y[0],lo)
    tight=int(b.max())
    cap=int(np.minimum.reduceat(np.where(ok,y[0],10**12),lo).max())
    assert len(b)==1024
    print('eligible',ok.sum(),'min worst',tight,'restricted',cap,'net',np.argmax(np.minimum.reduceat(np.where(ok,y[0],10**12),lo))+1)
    for j in np.flatnonzero(np.isin([int(v['route_id']) for v in rows],[610])):
        i=int(np.argmax(delta[:,j]))
        print(j,'v3',y[0,j],list(prof)[i],excess[j],'pass',ok[j])
    for name in CORE:
        s=sel(name)
        print(name,'affected nets',(excess[s]>0).sum(),'peak increase',excess[s].max(),'binding',list(prof)[np.argmax(delta[:,s].max(axis=1))])
    return rows,prof,ev,y,baseline,lo,sel,excess,cap

TAGS=['R0','R1','R2','R3']
DIR=M/'ceilings'
def generate(save=True):
    rows,prof,ev,y,baseline,lo,sel,excess,cap=lifts()
    ref=sel('O0')
    high=[k for k in prof if k in ('v3','h28w','s28w','dynamic_U') or k.startswith('h28w_')]
    assert len(high)==11 and list(prof)[0]=='v3'
    limit=int(np.minimum.reduceat(y[0],lo).max())
    peak=np.full(len(rows),10**12,dtype='int64')
    permitted=y[0]<=limit
    lower=np.minimum.reduceat(np.where(permitted,excess,peak),lo)
    worst=int(lower.max())
    active=int(np.argmax(lower))+1
    assert active==610 and worst>0
    result={};details=[]
    from opt_covered import local_inputs
    screened,stats=local_inputs(rows,ref,save)
    for name,bucket,delta,threshold in [('R0',list(prof),0,None),('R1',list(prof),worst,limit),('R2',high,0,None),('R3',list(prof),0,None)]:
        use=np.array([list(prof).index(k) for k in bucket])
        cost=y[use]-baseline[use,None]
        uncertainty=np.max(cost,axis=0)
        ok=uncertainty<=delta
        if threshold:ok &= permitted
        if name=='R3':ok[screened]=False
        banned=np.flatnonzero(~ok).tolist()
        mm=np.minimum.reduceat(np.where(ok,y[0],peak),lo)
        assert max(mm)<10**12
        spec=dict(tag=name,cap=1778,threshold=threshold,full_planar_F=(name=='R3'),cost='mean_cost_ndb',
             target='min_nominal_mean_with_peak_ceilings',cases=bucket,delta_ndb=delta,
             routewise_lower_max_ndb=int(max(mm)),binding_net=int(np.argmax(mm))+1,
             dropped=banned,ceilings_ndb=[int(i) for i in baseline[use]])
        print(name,'nominal lower max',spec['routewise_lower_max_ndb'],'limit',delta,'excluded',len(banned))
        if name=='R3':spec['local_filter_sha256']=sha(DIR/'process_filter.json')
        result[name]=spec
        for j,r in enumerate(rows):
            if not ok[j] or int(r['route_id'])==610:
                i=int(uncertainty[j]);binding=bucket[int(np.argmax(cost[:,j]))]
                details.append(dict(board=name,index=j,route_id=r['route_id'],variant=r['variant'],route_hash=r['route_hash'],
                   v3_ndb=int(y[0,j]),worst_delta_ndb=i,limiting_profile=binding,
                   allowed=bool(ok[j]),limit_ndb=delta,pass_v3=bool(not threshold or y[0,j]<=threshold)))
    if save:
        cwrite(DIR/'filters.csv',details)
        from ledger import compressed
        compressed(DIR/'profile_costs.csv.gz',['index','route_id','route_hash',*list(prof)],
              ([j,r['route_id'],r['route_hash'],*map(int,y[:,j])] for j,r in enumerate(rows)))
        jwrite(DIR/'spec.json',dict(profiles=list(prof),cost_unit='1e-9 dB per route',sources=ev,
            inputs_sha256=sha(DIR/'profile_costs.csv.gz'),groups=result))
    else:
        s=jread(DIR/'spec.json')
        assert s['sources']==ev and s['profiles']==list(prof) and s['groups']==result
        assert sha(DIR/'profile_costs.csv.gz')==s['inputs_sha256']
        import gzip
        with gzip.open(DIR/'profile_costs.csv.gz','rt') as f:
            stored=list(csv.DictReader(f))
        assert len(stored)==len(rows) and all(v['route_hash']==r['route_hash'] and
             [int(v[k]) for k in prof]==list(y[:,j]) for j,(v,r) in enumerate(zip(stored,rows)))
    return rows,prof,ev,y,baseline,lo,sel,result
def publish():
    rows,prof,ev,y,baseline,lo,sel,result=generate(False)
    from board import group_all
    from recipes import read_recipes
    from spatial import routes
    rec=list(read_recipes(['LIB']))
    items={t:[rec[j] for j in sel(t)] for t in TAGS}
    for t in TAGS:
        assert [r['route_hash'] for r in items[t]]==[uid(r) for r in routes(M/t/'routes_ramp.json')]
    group_all(items,DIR/'per_route_loss.csv',DIR/'board_comparison.csv')
    out=[];comp=[];proofs={}
    for t in [*CORE,*TAGS]:
        j=sel(t)
        spec=result.get(t)
        g=jread(M/t/'validation.json');s=jread(M/t/'solution.json')
        assert g['experimental_geometry_pass'] and g['board_sha256']==sha(M/t/'routes_ramp.json')
        assert g['solution_sha256']==sha(M/t/'solution.json') and g['same_plane_crossings']==0
        assert abs(s['statistics']['mean_db']-prof['v3'][j].mean())<1.e-11
        if t in TAGS:
            assert s['spec']==spec and g['lifts']==1778
            a=jread(M/t/'verified_bound.json')
            assert a['lower']==a['upper']==int(y[0,j].sum()) and sha(M/t/a['certificate'])==a['proof_sha256']
            proofs[t]=dict(spec=spec,arithmetic=a,files={f.name:sha(f) for f in [M/t/k for k in ('solution.json','validation.json','routes_ramp.json',a['certificate'],'verified_bound.json')]})
        for k,z in prof.items():
            i=list(prof).index(k);v=z[j];ref=z[sel('O0')]
            constrained=spec is not None and k in spec['cases']
            peak_change=int(y[i,j].max()-baseline[i])
            if constrained:assert peak_change<=spec['delta_ndb']
            out.append(dict(board=t,profile=k,constrained=constrained,lifts=g['lifts'],mean_db=v.mean(),p95_db=np.quantile(v,.95),
                    peak_db=v.max(),worst_id=int(v.argmax())+1,reference_peak_db=ref.max(),reference_mean_db=ref.mean(),
                    delta_mean_db=v.mean()-ref.mean(),delta_peak_db=v.max()-ref.max(),delta_peak_ndb=peak_change))
        scores=[r for r in out if r['board']==t]
        comp.append(dict(board=t,lifts=g['lifts'],changed=g['changed_routes'],v3_mean_db=scores[0]['mean_db'],
             v3_max_db=scores[0]['peak_db'],v3_p95_db=scores[0]['p95_db'],worst_net=scores[0]['worst_id'],
             guard_count=s['statistics']['guarded_routes'],min_mean_change_db=min(v['delta_mean_db'] for v in scores),
             max_mean_change_db=max(v['delta_mean_db'] for v in scores),max_peak_change_db=max(v['delta_peak_db'] for v in scores),
             n_positive_peaks=sum(v['delta_peak_ndb']>0 for v in scores),
             n_positive_means=sum(v['delta_mean_db']>0 for v in scores),profiles=len(scores)))
    cwrite(DIR/'results.csv',comp);cwrite(DIR/'evaluation.csv',out)
    from opt_covered import local_report
    local_report(sel)
    parts=['process_filter.json','process_costs.csv.gz','process_report.csv','spec.json','filters.csv','profile_costs.csv.gz','results.csv','evaluation.csv','per_route_loss.csv','board_comparison.csv']
    jwrite(DIR/'certificate.json',dict(groups=proofs,files={n:sha(DIR/n) for n in parts}))
    for r in comp[-4:]:print(r)
if __name__=='__main__':
    if '--publish' in sys.argv:publish()
    elif '--check' in sys.argv:generate(False)
    else:generate(True)
