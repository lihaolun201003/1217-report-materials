"""Normalised route budgets and the 73 certified selections. Optional CSV export by tag."""
from opt_compare import *
from ledger import compressed
from opt_ceiling import TAGS
from collections import defaultdict
BUDGET=M/'library_budgets.csv.gz'
CHOICE=M/'selection_map.csv.gz'
from opt_replay import PEAK
SETS=[*CORE,*TAGS,*CHECK,*STEPPED,*PEAK]
def generate():
    require_accepted()
    lib=list(read_recipes(['LIB']))
    opts=cread(M/'candidate_costs.csv')
    assert len(opts)==len(lib)==9427 and len(SETS)==73
    cells=[];bills=[];pernet=defaultdict(list)
    for j,(r,q) in enumerate(zip(lib,opts)):
        assert int(q['index'])==r['index']==j and r['route_hash']==q['route_hash']
        pernet[r['route_id']].append(j)
        for scope in api.SCOPES:
            t=budget(r,scope)
            assert t['unknown_terms']==0 and t['total_db']==float(q[scope+'_db']) and t['crossing_events']==0
            bills.append(dict(index=j,variant=r['variant'],**t))
    means=[];idx={}
    for t in SETS:
        sol=jread(M/t/'solution.json')
        geo=jread(M/t/'validation.json')
        assert geo['solution_sha256']==sha(M/t/'solution.json') and geo['experimental_geometry_pass']
        group=[]
        for i,k in enumerate(sol['selected_indices'],1):
            j=pernet[i][k];r=lib[j]
            assert r['variant']==k
            cells.append(dict(board=t,route_id=i,variant=k,index=j,route_hash=r['route_hash']))
            group.append(r)
        idx[t]=[v['index'] for v in group]
        for scope in api.SCOPES:
            rec=stats([dict(budget(r,scope),board=t) for r in group])
            assert rec['lifts']==geo['lifts'] and rec['unknown_terms']==rec['crossings']==0
            if scope=='fund':
                for k in ['mean_db','p95_db','max_db']:assert abs(rec[k]-sol['statistics'][k])<1.e-11
            means.append(rec)
    assert len(cells)==len(SETS)*1024
    compressed(CHOICE,list(cells[0]),(list(row.values()) for row in cells))
    cwrite(M/'all_statistics.csv',means)
    keys=list(dict.fromkeys(k for row in bills for k in row))
    def clean(v):
        if isinstance(v,float) and not math.isfinite(v):return None
        if isinstance(v,(dict,list,tuple)):return json.dumps(v,separators=(',',':'))
        return v
    compressed(BUDGET,keys,([clean(row.get(k)) for k in keys] for row in bills))
    costs=cread(M/'candidate_costs.csv')
    for name in ('O0','O1','O2','O3','O4','O5','O6','O7',*TAGS):
        f='per_route_loss.csv' if name.startswith('O') else 'ceilings/per_route_loss.csv'
        for r in cread(M/f):
            if r['board']!=name:continue
            q=costs[idx[name][int(r['route_id'])-1]]
            assert r['route_hash']==q['route_hash'] and float(r['total_db'])==float(q[r['scope']+'_db'])
    print(len(cells),'complete selections;',len(bills),'catalogue rows;',len(means),'statistic rows',flush=True)
def tables():
    by=defaultdict(dict);choices=defaultdict(list)
    for r in gzread(BUDGET):by[int(r['index'])][r['scope']]=r
    for r in gzread(CHOICE):
        j=int(r['index']);i=int(r['route_id']);t=r['board']
        assert i==len(choices[t])+1 and set(by[j])==set(api.SCOPES)
        assert all(q['route_id']==r['route_id'] and q['route_hash']==r['route_hash'] and
               q['variant']==r['variant'] for q in by[j].values())
        choices[t].append(j)
    assert all(len(g)==N for g in choices.values()) and list(choices)==SETS
    return by,choices
def decode():
    """Return exact 3-D paths by full digest, reading geometry only."""
    source=Z/'result'
    p=jread(source/'proof.json')
    assert sha(source/'proof.json')==jread(M/'basis.json')['proof_sha256']
    known={w['sha256'] for group in p['domains'] for w in group}
    out={}
    for entry in p['inputs']:
        f=source/entry['directory']/entry['file']
        assert sha(f)==entry['board_sha256']
        for row in routes(f):
            h=uid(row)
            if h in known:out[h]=row
    assert len(known)==len(out)==9427
    return out
if __name__=='__main__':
    if len(sys.argv)==1:generate()
    elif len(sys.argv)==3:
        tag,path=sys.argv[1:];by,chosen=tables()
        assert tag in SETS and not Path(path).exists()
        cwrite(path,(dict(by[j][scope],board=tag) for scope in api.SCOPES for j in chosen[tag]))
    else:raise ValueError('supply no arguments or tag and an unused output CSV path')

