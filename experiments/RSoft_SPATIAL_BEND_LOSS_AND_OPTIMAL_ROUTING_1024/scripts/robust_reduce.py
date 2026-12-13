"""Independent presolve by a weighted canonic lower bound.
Uses only integer values and the standard library. It never calls an optimizer.
"""
from opt_replay import Checker,read,csvdata,digest,ROOT,M,nat
from collections import defaultdict,Counter
from itertools import combinations
import sys,json,time,gzip,csv
P=M/'robust32'
D=P/'R4'
C=M/'ceilings'
def input_values(b):
    meta=read(D/'solution.json')
    for k,v in meta['spec']['source_hashes'].items():assert digest(ROOT/k)==v
    cfg=read(M/'R3/solution.json')['spec']
    assert meta['spec']['tag']=='robust32/R4'
    assert len(meta['selected_indices'])==1024 and all(nat(j) for j in meta['selected_indices'])
    chosen=[b.by[i][k] for i,k in enumerate(meta['selected_indices'])]
    baseline=[b.by[i][k] for i,k in enumerate(b.old)]
    dropped=b.ceilings('R3',cfg,chosen)
    assert len(dropped)==9427-8318 and not set(chosen)&dropped and not set(baseline)&dropped
    assert sum(b.lift[j] for j in chosen)==1778
    assert not set(combinations(chosen,2))&b.edges
    costs={i:[] for i in range(b.n) if i not in dropped}
    fields=[]
    for f,cols in [('profile_costs',3),('process_costs',2)]:
        with gzip.open(C/(f+'.csv.gz'),'rt') as p:
            rows=csv.DictReader(p)
            keys=rows.fieldnames[cols:]
            fields+=keys
            for j,row in enumerate(rows):
                assert int(row['index'])==j and row['route_hash']==b.data[j]['route_hash']
                if j in costs:costs[j].extend(int(row[k]) for k in keys)
            assert j+1==b.n
    assert len(set(fields))==len(fields)==32
    base=[costs[v] for v in baseline]
    maxima=[max(v) for v in zip(*base)]
    assert all(all(0<z<=p for z,p in zip(q,maxima)) for q in costs.values())
    delta={j:[v-a for v,a in zip(q,base[b.which[j]])] for j,q in costs.items()}
    sums=list(map(sum,zip(*(delta[j] for j in chosen))))
    assert dict(zip(fields,sums))==meta['profile_delta_sum_ndb'] and max(sums)==meta['max_delta_ndb']<0
    return delta,fields,chosen,baseline,costs
def reduce_root(b):
    delta,keys,chosen,baseline,costs=input_values(b)
    r=read(D/'root_relaxation.json');target=r['target']
    assert target+1==read(D/'solution.json')['max_delta_ndb']
    assert not r['cuts']
    weights=r['weights'];scale=r['scale']
    assert nat(scale) and len(weights)==32 and all(nat(t) for t in weights) and sum(weights)==scale>0
    opts=b.reduce([set(v).intersection(delta) for v in b.by])
    c={j:sum(a*z for a,z in zip(weights,delta[j])) for v in opts for j in v}
    support={};penalties={};pay=0
    assert len(r['prices'])==len({k for k,w in r['prices']})
    for k,w in r['prices']:
        assert nat(k) and nat(w) and w>0
        if k==len(b.cl)+1024:
            pay+=w*1778
            for j in c:c[j]+=w*b.lift[j]
        else:
            assert k<len(b.cl)
            penalties[k]=w
            support[k]=set(b.cl[k])&c.keys()
            pay+=w
            for j in support[k]:c[j]+=w
    mins=[min(c[j] for j in v) for v in opts]
    raw=sum(mins)-pay
    assert raw==r['raw'] and -(-raw//scale)==r['ceiling']
    allowance=target*scale-raw
    excess={j:x-mins[b.which[j]] for j,x in c.items()}
    assert min(excess.values())>=0
    # For a strictly improving integer choice, the sum of all option excesses
    # and all prices of untouched cliques is at most this exact allowance.
    narrow=b.reduce([{j for j in v if excess[j]<=allowance} for v in opts])
    assert sum(map(len,narrow))==r['active']
    if __name__=='__main__':print('initial',len(c),'surplus allowance',allowance,'after',sum(map(len,narrow)),flush=True)
    return delta,keys,chosen,baseline,costs,allowance,excess,support,penalties,narrow
def probe(b,allowance,excess,support,penalties,narrow):
    """Force a choice. Drop it if propagation plus nonnegative slacks alone
    already exceed the global allowance. Commit forced singletons globally.
    """
    D={i:frozenset(v) for i,v in enumerate(narrow)}
    options=frozenset().union(*narrow)
    members={k:group&options for k,group in support.items()}
    linked={j:[] for j in options}
    for k,v in members.items():
        for j in v:linked[j].append(k)
    implications={j:{u:row&D[u] for u,row in b.bad[j].items() if row&D[u]} for j in options}
    incoming=defaultdict(list)
    for t in options:
        for i,T in implications[t].items():
            for j in D[i]-T:incoming[j].append((t,T))
    # Each removal can invalidate a support or uncover a penalty.
    def fixed(seed):
        active=D.copy();cl={k:v for k,v in members.items()}
        low={i:min(excess[j] for j in v) for i,v in D.items()}
        cost=sum(low.values())+sum(penalties[k] for k,v in cl.items() if not v)
        q=list(seed)
        while True:
            while q:
                j=q.pop()
                i=b.which[j]
                live=active[i]
                if j not in live:continue
                if len(live)==1:return None
                live=active[i]=live-{j}
                for k in linked[j]:
                    if j not in cl[k]:continue
                    cl[k]=cl[k]-{j}
                    if not cl[k]:cost+=penalties[k]
                if excess[j]==low[i]:
                    v=min(excess[t] for t in live)
                    cost+=v-low[i];low[i]=v
                if cost>allowance:return None
                for z,blocked in incoming[j]:
                    if z in active[b.which[z]] and live<=blocked:q.append(z)
            if cost>allowance:return None
            room=allowance-cost
            for k,v in cl.items():
                if v and penalties[k]>room:
                    # Any option that rules out all ways of occupying a
                    # mandatory clique cannot belong to an improving tuple.
                    first=next(iter(v))
                    test={b.which[first]}|set(implications[first])
                    for u in test:
                        blocked=active[u]
                        for t in v:
                            if u==b.which[t]:blocked=blocked-{t}
                            else:blocked=blocked&implications[t].get(u,set())
                            if not blocked:break
                        q.extend(blocked)
            if not q:return active
    rounds=0
    while True:
        # Global unit implications and a probe for each residual alternative.
        D=fixed([])
        assert D
        alive=frozenset().union(*D.values())
        members={k:group&alive for k,group in support.items()}
        failed=[]
        for i,v in D.items():
            if len(v)<2:continue
            for j in v:
                if fixed(v-{j}) is None:failed.append(j)
        if not failed:break
        D=fixed(failed)
        assert D
        alive=frozenset().union(*D.values())
        members={k:group&alive for k,group in support.items()}
        rounds+=1
        print('probe',rounds,'pruned',len(failed),'retained',sum(map(len,D.values())),flush=True)
    return [D[i] for i in range(1024)]
if __name__=='__main__':
    t=time.perf_counter()
    b=Checker()
    mats=reduce_root(b)
    d=probe(b,*mats[5:])
    print('time',time.perf_counter()-t,'remaining',sum(map(len,d)),Counter(map(len,d)),flush=True)
    if '--record' in sys.argv:
        (D/'reduced.json').write_text(json.dumps([sorted(q) for q in d],separators=(',',':'))+'\n',encoding='utf8',newline='\n')

