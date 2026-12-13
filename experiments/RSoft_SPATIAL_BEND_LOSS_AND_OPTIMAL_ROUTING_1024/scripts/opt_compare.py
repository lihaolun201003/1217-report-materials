"""Frozen bills, shared-coefficient uncertainty and alternatives with propagation history.
This script reads existing measurements and precomputed complete paths only.
"""
from board import *
from functools import lru_cache
import gzip
M=MILP;X=ROOT/'10_crosstalk_validation'
DYN=ROOT/'07_loss_model_fitting/propagator/full_route/variable_reference'
CORE=['O'+str(i) for i in range(8)]
CHECK=['E'+str(i) for i in [1,2,3,4,7]]
STEPPED=['P'+str(i) for i in range(1779,1815)]
FRONT=['O1',*STEPPED,'O3']
ALL=CORE+CHECK+STEPPED
Q=10**9;N=1024
def gzread(p):
    with gzip.open(p,'rt',encoding='utf-8-sig') as f:yield from csv.DictReader(f)
def bills():
    gate=require_accepted()
    assert gate['release']==jread(M/'basis.json')['release']
    records=list(read_recipes(['LIB']))
    groups=[[] for _ in range(1024)]
    for i,r in enumerate(records):groups[r['route_id']-1].append(i)
    data=cread(M/'candidate_costs.csv')
    assert len(records)==len(data)==9427 and all(u['route_hash']==r['route_hash'] for r,u in zip(records,data))
    ids={};items={}
    for tag in ALL:
        sel=jread(M/tag/'solution.json')
        val=jread(M/tag/'validation.json')
        assert val['solution_sha256']==sha(M/tag/'solution.json') and val['experimental_geometry_pass'] and val['same_plane_crossings']==0
        idx=np.array([row[k] for row,k in zip(groups,sel['selected_indices'])])
        assert len(idx)==1024 and all(int(data[j]['route_id'])==i+1 for i,j in enumerate(idx))
        ids[tag]=idx;items[tag]=[records[i] for i in idx]
        assert sum(int(data[i]['mean_cost_ndb']) for i in idx)==sel['statistics']['sum_ndb']
        if tag in CORE+CHECK:
            assert val['board_sha256']==sha(M/tag/'routes_ramp.json')
            assert all(r['route_hash']==uid(o) for r,o in zip(items[tag],routes(M/tag/'routes_ramp.json')))
    return records,ids,items,data
def detailed(items):
    r,s,t,h,z=group_all({n:items[n] for n in CORE},M/'per_route_loss.csv',M/'board_comparison.csv')
    for path,q in [('top20',t),('histograms',h),('model_scenarios',z)]:cwrite(M/(path+'.csv'),q)
    # Demonstrate that no equal-count historical file was substituted.
    prior=[r for r in cread(ROOT/'per_route_loss.csv') if r['board']=='Z1778']
    now=[r for r in cread(M/'per_route_loss.csv') if r['board']=='O0']
    assert len(prior)==len(now)==2048
    for a,b in zip(prior,now):
        for k in a:
            if k!='board':assert a[k]==b[k],(k,a[k],b[k])
    for tag in CORE:
        for scope in api.SCOPES:
            q=[a for a in r if a['board']==tag and a['scope']==scope]
            assert all(v['crossing_events']==0 and v['unknown_terms']==0 for v in q)
    cwrite(M/'sensitivity_boards.csv',[stats([dict(budget(q,sc),board=t) for q in items[t]]) for t in CHECK for sc in api.SCOPES])
    return s
def scenarios(data):
    results={};evidence={}
    L=np.array([float(r['length_mm']) for r in data])
    for sc in api.SCOPES:
        results['v3',sc]=np.array([float(r[sc+'_db']) for r in data])
    keys=[]
    for tag in ('h28w','s28w','h24w','s24w'):
        src=ME/'coherent'/f'{tag}_LIB.csv.gz'
        vals=list(gzread(src));assert len(vals)==9427
        evidence[src.relative_to(ROOT).as_posix()]=sha(src)
        assert all(r['route_hash']==a['route_hash'] and abs(float(r['length_mm'])-L[j])<1.e-7 and
              int(r['index'])==j and r['kind']=='complete_route' for j,(a,r) in enumerate(zip(data,vals)))
        seq=[r['seq_key'] for r in vals]
        if keys:assert seq==keys
        keys=seq
        for sc in api.SCOPES:results[tag,sc]=np.array([float(r[sc+'_db']) for r in vals])+.005*L
    src=DYN/'coherent_paths.csv.gz'
    evidence[src.relative_to(ROOT).as_posix()]=sha(src)
    assert sha(src)==jread(DYN/'model.json')['sha256']
    cases={v['seq_key']:v for v in gzread(src)}
    assert set(keys)<=cases.keys()
    for tier in 'MFU':
        for sc in api.SCOPES:results['dynamic_'+tier,sc]=np.array([float(cases[k][tier+'_'+sc+'_db']) for k in keys])+.005*L
    assert all(np.isfinite(v).all() and np.all(v>0) for v in results.values())
    jwrite(M/'history_sources.json',dict(files=evidence,library=9427,sequences=len(set(keys))))
    return results
def history(ids,data):
    scores=scenarios(data);summary=[];checks=[];compar=[]
    for (model,sc),x in scores.items():
        ref=x[ids['O0']]
        for tag,j in ids.items():
            z=x[j];d=z-ref
            summary.append(dict(board=tag,scope=sc,model=model,mean_db=z.mean(),mean_minus_O0_db=d.mean(),
                p95_db=np.quantile(z,.95),p99_db=np.quantile(z,.99),max_db=z.max(),worst_id=int(np.argmax(z)+1),
                max_minus_O0_db=z.max()-ref.max(),better=int(sum(d< -1.e-9)),worse=int(sum(d>1.e-9)),
                mean_absolute_change_db=mean(abs(d)),best_delta_db=d.min(),worst_delta_db=d.max()))
            if tag in CORE:
                v=scores['v3',sc][j]
                for i,idx in enumerate(j):
                    checks.append((tag,sc,model,i+1,data[idx]['route_hash'],z[i],v[i],z[i]-v[i],d[i]))
        for left,right in [('O2','O1'),('O3','O1'),('O6','O3'),('O7','O3'),('O7','O0'),('E3','O3'),('P1779','O1'),('O3','P1814')]:
            a=x[ids[left]];b=x[ids[right]]
            compar.append(dict(scope=sc,model=model,left=left,right=right,mean_difference_db=mean(a-b),
                  p95_difference_db=np.quantile(a,.95)-np.quantile(b,.95),max_difference_db=a.max()-b.max(),
                  fewer=int(sum(a<b-1.e-8)),more=int(sum(a>b+1.e-8)),ties=int(sum(abs(a-b)<=1.e-8))))
    cwrite(M/'continuous_comparison.csv',summary)
    cwrite(M/'history_contrasts.csv',compar)
    from ledger import compressed
    # Use a dedicated, deterministic compressed stream.
    import io
    with (M/'continuous_per_route.csv.gz').open('wb') as h:
        with gzip.GzipFile(fileobj=h,mode='wb',mtime=0,filename='') as f,io.TextIOWrapper(f,encoding='utf-8',newline='') as t:
            w=csv.writer(t,lineterminator='\n')
            w.writerow(['board','scope','model','route_id','route_hash','model_db','v3_db','model_minus_v3_db','model_minus_O0_db'])
            w.writerows(checks)
    for r in summary:
        if r['scope']=='fund' and r['board'] in ('O0','O1','O2','O3','O6','O7') and r['model'] in ('h28w','s28w','dynamic_F'):
            print('history',r['board'],r['model'],np.round([r['mean_db'],r['p95_db'],r['max_db']],6),r['worst_id'],flush=True)
def contrasts(ids,items,data):
    fm={t:expression(a) for t,a in items.items()}
    out=[];changed=[]
    for ref in ('O0','O1','O3'):
        for tag,a in items.items():
            if tag==ref:continue
            x,y=ids[tag],ids[ref]
            for sc in api.SCOPES:
                u=shared_cost_difference(fm[tag],fm[ref],sc)
                d=np.array([float(data[i][sc+'_db'])-float(data[j][sc+'_db']) for i,j in zip(x,y)])
                assert abs(u['difference_sum_db']/N-d.mean())<1.e-10
                dl=(fm[tag][0]-fm[ref][0])/N/10
                out.append(dict(left=tag,right=ref,scope=sc,difference_db=d.mean(),different_hashes=int(sum(x!=y)),
                    n_better=int(sum(d< -1.e-9)),n_worse=int(sum(d>1.e-9)),median_delta_db=np.median(d),
                    shared_lo_db=u['shared_lo_sum_db']/N,shared_hi_db=u['shared_hi_sum_db']/N,net_keys=u['net_keys'],
                    with_alpha_lo_db=u['shared_lo_sum_db']/N-abs(dl)*.01,with_alpha_hi_db=u['shared_hi_sum_db']/N+abs(dl)*.01))
                if ref=='O0' and tag in CORE:
                    for i,j in enumerate(x):
                        if j==y[i]:continue
                        new,old=data[j],data[y[i]]
                        changed.append(dict(board=tag,scope=sc,route_id=i+1,delta_db=d[i],previous_db=old[sc+'_db'],current_db=new[sc+'_db'],
                              old_variant=old['variant'],new_variant=new['variant'],old_hash=old['route_hash'],new_hash=new['route_hash'],
                              lift_change=int(new['lifts'])-int(old['lifts']),length_change_mm=float(new['length_mm'])-float(old['length_mm'])))
    cwrite(M/'shared_pressure.csv',out)
    cwrite(M/'changes_from_O0.csv',sorted(changed,key=lambda r:(r['board'],r['scope'],-abs(r['delta_db']))))
if __name__=='__main__':
    r,ids,items,data=bills()
    detailed(items);contrasts(ids,items,data);history(ids,data)
