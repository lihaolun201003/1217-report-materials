"""Feasibility problem below the R4 incumbent, with small integer rows."""
from robust_reduce import *
def system(b,mats,d):
    delta,keys,chosen,baseline,costs,allowance,excess,support,penalties,narrow=mats
    target=read(D/'solution.json')['max_delta_ndb']-1
    assert len(d)==1024 and all(v and set(v)<=g for v,g in zip(d,narrow))
    alive=set().union(*d)
    free=set(j for v in d if len(v)>1 for j in v)
    base=[pick if pick in v else min(v) for pick,v in zip(chosen,d)]
    # The profile inequalities test possible improvement by >=1 unit.
    # Remove one reference cost per route. The reference is just an offset.
    ids=sorted(free);groups=[]
    pos={j:r for r,j in enumerate(ids)}
    for v in d:
        if len(v)>1:groups.append(sorted(pos[j] for j in v))
    rows=[{pos[j]:delta[j][s]-delta[base[b.which[j]]][s] for j in ids} for s in range(32)]
    rhs=[target-sum(delta[j][s] for j in base) for s in range(32)]
    # Every positive-price clique with price > global slack is saturated.
    # Repeated restrictions and constraints within a single route are redundant.
    cliques={}
    for k,g in enumerate(b.cl):
        v=tuple(sorted(alive.intersection(g)))
        force=penalties.get(k,0)>allowance
        if not v:
            assert not force
            continue
        nets={b.which[j] for j in v}
        if len(nets)==1:
            assert not force or set(d[next(iter(nets))])==set(v)
            continue
        assert set(v)<=free
        cliques[v]=cliques.get(v,False) or force
    for v,must in sorted(cliques.items()):
        rows.append({pos[j]:1 for j in v});rhs.append(1)
        if must:rows.append({pos[j]:-1 for j in v});rhs.append(-1)
    cap={pos[j]:b.lift[j]-b.lift[base[b.which[j]]] for j in ids if b.lift[j]!=b.lift[base[b.which[j]]]}
    need=1778-sum(b.lift[j] for j in base)
    rows.extend([cap,{j:-v for j,v in cap.items()}])
    rhs.extend([need,-need])
    assert len(ids)==sum(map(len,groups)) and sorted(i for g in groups for i in g)==list(range(len(ids)))
    return ids,groups,rows,rhs
def setup(exchange=False):
    b=Checker();mats=reduce_root(b)
    d=read(D/'reduced.json')
    if not exchange:assert d==[sorted(v) for v in probe(b,*mats[5:])]
    return system(b,mats,d)
if __name__=='__main__':
    out=setup()
    print(len(out[0]),len(out[1]),len(out[2]))

