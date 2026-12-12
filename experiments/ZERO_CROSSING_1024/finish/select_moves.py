"""Exact lexicographic MWIS by per-route interval relaxation and branching."""
from collections import defaultdict
from functools import lru_cache
from bisect import bisect_left
from catalogue import Frozen,geometry,require


def graph(options):
    ps=[geometry(c['pieces'],(c['route_id'],c['first'],c['last']),c['family']) for c in options]
    edges=[];overlap=[]
    for i,x in enumerate(options):
        require(x['id']==i,'order')
        idx=Frozen(ps[i])
        for j in range(i+1,len(options)):
            y=options[j]
            if x['route_id']==y['route_id']:
                if x['first']<=y['last'] and y['first']<=x['last']:overlap.append((i,j))
            elif idx.clashes(ps[j]):edges.append((i,j))
    return edges,overlap


def exact(options,edges,allowed):
    """A branch forbids one endpoint of a selected cross-route conflict."""
    table=defaultdict(list)
    score={}
    for x in options:
        if x['family'] not in allowed:continue
        table[x['route_id']].append(x)
        score[x['id']]=(x['lifts_saved'],x['vertical_saved_um'],round(x['length_saved_mm']*1e6))
    for group in table.values():group.sort(key=lambda z:(z['last'],z['first'],z['id']))
    def add(a,b):return tuple(x+y for x,y in zip(a,b))
    zero=(0,0,0)
    def relaxation(blocked):
        value=zero
        taken=()
        for group in table.values():
            dp=[(zero,())]
            ends=[]
            for x in group:
                k=x['id']
                if k in blocked:continue
                base,prior=dp[bisect_left(ends,x['first'])]
                dp.append(max(dp[-1],(add(base,score[k]),prior+(k,))))
                ends.append(x['last'])
            value=add(value,dp[-1][0])
            taken+=dp[-1][1]
        return value,tuple(sorted(taken))
    proof=[]
    @lru_cache(None)
    def solve(blocked):
        ub,choice=relaxation(blocked)
        active=set(choice)
        conflict=next(((a,b) for a,b in edges if a in active and b in active),None)
        if conflict:
            result=max(solve(blocked|{x}) for x in conflict)
        else:result=(ub,choice)
        proof.append(dict(blocked=sorted(blocked),upper=ub,cross_conflict=conflict,optimum=result[0]))
        return result
    result=solve(frozenset())
    return dict(score=result[0],picked=result[1],proof=proof)


def optimize(options):
    edges,overlap=graph(options)
    base={'level','short','corner_short'}
    modes={'straight':base,'plus_ramp':base|{'ramp'},'plus_inclined':base|{'inclined'},
           'all':base|{'ramp','inclined'}}
    arms={k:exact(options,edges,v) for k,v in modes.items()}
    return dict(scope='Exact only on the serialized representative options with frozen-input viability, '
                      'nonoverlapping same-route part intervals and pairwise cross-route clearance.',
                objective=['lifts saved','absolute Z saved (um)','length saved (nm, rounded per edit)'],
                cross_edges=edges,overlap_edges=overlap,arms=arms)
