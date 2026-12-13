"""R3 uses the intersection of completed local scenarios and the F-planar library.
A missing local scenario disqualifies the choice. The reference is O0 in each case.
"""
from frozen_fab import read_available,TEST,geometry,groups,compute,read_recipes,OUTDIR,FILES,NR
from common import *
from ledger import compressed
from opt_compare import M,Q
import gzip
D=M/'ceilings'
def local_inputs(data,ref,save):
    path=D/'process_costs.csv.gz'
    sources=[*FILES,OUTDIR/'change_in_blocks.csv',OUTDIR/'excluded.csv',OUTDIR/'planar_response.csv.gz',NR/'planar_blocks.csv',
             ROOT/'01_geometry_extraction/route_recipes.csv.gz',M/'candidate_costs.csv']
    costs=[]
    p,design=geometry();nom,ch,absent=read_available()
    rec=list(read_recipes(['LIB']))
    assert len(rec)==len(data)==9427 and all(r['route_hash']==u['route_hash'] for r,u in zip(rec,data))
    for r,entry in zip(rec,data):
        ks=sum(groups(r),[])
        q=[]
        for setting in TEST:
            if any((setting,k) in absent for k in ks):
                q.append(None)
                continue
            diff=compute(r,setting,p,design,nom,ch)[0]['change_M_db']
            q.append(round((float(entry['fund_db'])+diff)*Q))
        costs.append(q)
    if save:
        compressed(path,['index','route_hash',*TEST],([j,r['route_hash'],*costs[j]] for j,r in enumerate(data)))
    else:
        with gzip.open(path,'rt',encoding='utf-8-sig') as f:
            z=list(csv.DictReader(f))
            assert len(z)==len(data) and all(r['route_hash']==entry['route_hash'] and
                [int(r[k]) if r[k] else None for k in TEST]==costs[j] for j,(r,entry) in enumerate(zip(z,data)))
    bounds=[max(costs[j][a] for j in ref) for a in range(len(TEST))]
    rules=[];bad=[]
    for row in range(len(data)):
        valid=all(k is not None for k in costs[row])
        exceed=any(k is not None and k>b for k,b in zip(costs[row],bounds))
        guard=int(data[row]['guarded_blocks'])>0
        if not valid or exceed or guard:bad.append(row)
        rules.append((valid,exceed,guard))
    status=dict(scenarios=TEST,source_sha256={p.relative_to(ROOT).as_posix():sha(p) for p in sources},
            values_sha256=sha(path),maxima_ndb=bounds,missing=sum(not a for a,b,c in rules),
            exceed_observed=sum(b for a,b,c in rules),guarded=sum(c for a,b,c in rules),rejected_union=len(bad))
    if save:jwrite(D/'process_filter.json',status)
    else:assert jread(D/'process_filter.json')==status
    return bad,status
def local_report(sel):
    with gzip.open(D/'process_costs.csv.gz','rt') as f:data=list(csv.DictReader(f))
    out=[]
    for s in TEST:
        base=np.array([int(data[j][s]) for j in sel('O0')])/Q
        ids=sel('R3')
        x=np.array([int(data[j][s]) for j in ids])/Q
        assert len(x)==len(base)==1024 and x.max()<=base.max()
        out.append(dict(profile=s,v3_shifted_mean_db=x.mean(),v3_shifted_p95_db=np.quantile(x,.95),v3_shifted_max_db=x.max(),
                   worst_route=int(x.argmax()+1),ref_mean_db=base.mean(),ref_max_db=base.max(),
                   mean_change_db=x.mean()-base.mean(),peak_change_db=x.max()-base.max()))
    cwrite(D/'process_report.csv',out)

