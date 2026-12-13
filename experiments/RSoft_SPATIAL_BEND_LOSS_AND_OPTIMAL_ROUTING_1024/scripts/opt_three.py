"""Complete discrete Pareto set in (lifts, mean, peak) by certificate reuse.

Only previously frozen per-path optical budgets enter. Peak ceilings are the
actual attainable catalogue costs between the route-wise lower bound and
the largest peak on the already-proved two-objective frontier.
"""
from opt_catalogue import tables,PEAK,FRONT,M,N,Q,gzread
from board import *
from collections import defaultdict

D=M/'three_objectives'
def compare(a,b,scores,ids,records):
    x=np.array(ids[a]);y=np.array(ids[b])
    f,g=[expression([records[j] for j in z]) for z in (x,y)]
    bounds=shared_cost_difference(f,g,'fund')
    out=[]
    for k,v in scores.items():
        d=v[x]-v[y]
        out.append(dict(left=a,right=b,scenario=k,changed=int(np.sum(x!=y)),
           mean_db=float(v[x].sum())/(N*Q),peak_db=int(v[x].max())/Q,
           delta_mean_db=int(d.sum())/(N*Q),delta_peak_db=int(v[x].max()-v[y].max())/Q,
           fewer=int(np.sum(d<0)),more=int(np.sum(d>0)),
           shared_lo_db=bounds['shared_lo_sum_db']/N if k=='v3' else None,
           shared_hi_db=bounds['shared_hi_sum_db']/N if k=='v3' else None))
    assert abs(out[0]['delta_mean_db']-bounds['difference_sum_db']/N)<1.e-9
    return out
def dominates(a,b):return all(p<=q for p,q in zip(a,b)) and any(p<q for p,q in zip(a,b))
def run():
    D.mkdir(exist_ok=True)
    by,ids=tables()
    costs=cread(M/'candidate_costs.csv')
    tab=list(gzread(M/'ceilings/profile_costs.csv.gz'))
    assert len(costs)==len(tab)==9427 and len(FRONT)==38
    assert all(i==int(u['index'])==int(r['index']) and u['route_hash']==r['route_hash'] and int(u['v3'])==int(r['mean_cost_ndb'])
               for i,(u,r) in enumerate(zip(tab,costs)))
    scores={k:np.array([int(r[k]) for r in tab],dtype=np.int64) for k in list(tab[0])[3:]}
    assert len(scores)==22 and min(min(a) for a in scores.values())>0
    v=scores['v3']
    lo=max(min(int(c['mean_cost_ndb']) for c in costs if int(c['route_id'])==i) for i in range(1,N+1))
    hi=max(int(v[ids[t]].max()) for t in FRONT)
    levels=sorted({int(z) for z in v if lo<=z<=hi})
    assert levels==[1394420792,1414457147,1422802555]
    assert {r['route_id'] for r in costs if int(r['mean_cost_ndb']) in levels}=={'610'}
    proofs={}
    for t in [*FRONT,'O2',*PEAK]:
        sol=jread(M/t/'solution.json');s=sol['statistics'];sel=ids[t]
        assert [int(costs[j]['variant']) for j in sel]==sol['selected_indices']
        g=jread(M/t/'validation.json')
        proof=jread(M/t/'verified_bound.json')
        assert g['experimental_geometry_pass'] and g['solution_sha256']==sha(M/t/'solution.json')
        assert proof['objective']=='mean_cost_ndb' and proof['proof_sha256']==sha(M/t/proof['certificate'])
        assert proof['lower']==proof['upper']==s['sum_ndb']==int(v[sel].sum())
        assert int(v[sel].max())==s['max_ndb'] and proof['gap']==0
        proofs[t]=(s,proof,g)
    # Optimizing over a superset gives a lower bound. Reusing its optimum is
    # valid only if it also satisfies BOTH target constraints of the subset.
    rows=[];actual={};solutions={};allproofs=set()
    for cap,base in enumerate(FRONT,1778):
        assert proofs[base][0]['lifts']==cap
        for limit in levels:
            if proofs[base][0]['max_ndb']<=limit:t=base
            elif limit==lo and cap==1778:t='O2'
            else:t=('Q' if limit==lo else 'H')+str(cap)
            s,h,g=proofs[t]
            assert h['cap'] is None or h['cap']>=cap
            assert h['peak_ndb_constraint'] is None or h['peak_ndb_constraint']>=limit
            assert s['max_ndb']<=limit and s['lifts']<=cap
            allproofs.add(t)
            a=(s['lifts'],h['lower'],s['max_ndb'])
            actual[cap,limit]=a;solutions.setdefault(a,t)
            rows.append(dict(lift_cap=cap,peak_ceiling_ndb=limit,source=t,lifts=a[0],mean_db=s['mean_db'],p95_db=s['p95_db'],
                         max_db=s['max_db'],peak_ndb=a[2],mean_lower_ndb_sum=h['lower'],mean_upper_ndb_sum=h['upper'],
                         mean_denominator=Q*N,gap=0,geometry_sha256=g['board_sha256'],proof_sha256=h['proof_sha256'],
                         guard_count=s['guarded_routes'],max_net=s['worst_route_id']))
    assert allproofs==set(proofs) and len(rows)==114
    valid={a:t for a,t in solutions.items() if not any(dominates(b,a) for b in solutions)}
    assert all(actual[k,m][1]>=actual[k+1,m][1] for k in range(1778,1815) for m in levels)
    assert all(actual[k,a][1]>=actual[k,b][1] for k in range(1778,1816) for a,b in zip(levels,levels[1:]))
    assert actual[1815,lo]==actual[1815,hi] and actual[1815,lo][2]==lo
    for r in rows:
        a=actual[r['lift_cap'],r['peak_ceiling_ndb']]
        r['efficient']=a in valid
    cwrite(D/'cap_grid.csv',rows)
    pareto=[]
    for a,t in sorted(valid.items()):
        u=proofs[t][0]
        pareto.append(dict(lifts=a[0],board=t,mean_db=u['mean_db'],p95_db=u['p95_db'],max_db=u['max_db'],
                          mean_lower_sum_ndb=a[1],mean_upper_sum_ndb=a[1],peak_ndb=a[2],gap=0,geometry_pass=True))
    cwrite(D/'pareto.csv',pareto)
    rec=list(read_recipes(['LIB']))
    assert all(x['route_hash']==y['route_hash'] for x,y in zip(costs,rec)) and len(rec)==len(costs)
    contrasts=[]
    for a,b in [('P1779','O1'),('Q1779','O2'),('Q1779','P1779'),('Q1779','O0'),('H1778','O2')]:
        contrasts.extend(compare(a,b,scores,ids,rec))
    cwrite(D/'profiles.csv',contrasts)
    changes=[]
    for k,(x,y) in enumerate(zip(ids['Q1779'],ids['O2']),1):
        if x==y:continue
        changes.append(dict(route_id=k,index_Q1779=x,index_O2=y,delta_lifts=int(costs[x]['lifts'])-int(costs[y]['lifts']),
            delta_db=float(costs[x]['fund_db'])-float(costs[y]['fund_db']),new_hash=costs[x]['route_hash'],old_hash=costs[y]['route_hash']))
    assert sum(z['delta_lifts'] for z in changes)==1
    cwrite(D/'changes.csv',changes)
    note=dict(integerization='round each route at 1e9 per dB',min_lifts=1778,first_free_optimum=1815,
       rule='All possible non-dominated peaks are drawn from the 9427 route costs. Higher peaks lose to the certified mean optimum at the same lift cap. O3 attains both global lower bounds at 1815.',
       bottleneck_net=610,possible_efficient_peaks_ndb=levels,grid=len(rows),proofs=len(allproofs),new_proofs=len(PEAK),
       distinct_triples=len(solutions),efficient_triples=len(pareto),by_peak={str(p):sum(a[2]==p for a in valid) for p in levels},
       sources={p.relative_to(ROOT).as_posix():sha(p) for p in [M/'ceilings/profile_costs.csv.gz',M/'selection_map.csv.gz',M/'candidate_costs.csv',*[D/k for k in ['cap_grid.csv','pareto.csv','profiles.csv','changes.csv']]]})
    jwrite(D/'summary.json',note)
    print({k:v for k,v in note.items() if k!='sources'})
    for k in range(1778,1816):
        x,y=actual[k,lo],actual[k,hi]
        if x!=y:print('cap',k,'integer sum cost of minimum peak',x[1]-y[1])
if __name__=='__main__':run()
