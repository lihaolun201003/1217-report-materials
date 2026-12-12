"""Check a finite whole-route proof using variable elimination, without rerunning the search."""
from collections import Counter,defaultdict
from functools import lru_cache
import argparse
import json
from pathlib import Path
import math
from solve import read,sha,require,library,g


def bound(costs, conflicts):
    """Minimize by fixing a complete route and filtering its neighbors, component by component."""
    forbidden=defaultdict(set)
    graph=defaultdict(set)
    for i,a,j,b in conflicts:
        forbidden[(i,a)].add((j,b))
        forbidden[(j,b)].add((i,a))
        graph[i].add(j)
        graph[j].add(i)

    @lru_cache(None)
    def eliminate(domains):
        if not domains:return 0
        allowed=dict(domains)
        optimum=sum(costs[i][ks[0]] for i,ks in domains)
        first={(i,ks[0]) for i,ks in domains}
        degree={v:len(first.intersection(forbidden[v])) for v in first}
        if max(degree.values())==0:return optimum
        i,_=max(sorted(first),key=lambda v:degree[v])
        best=math.inf
        for k in allowed[i]:
            remainder=tuple((j,tuple(a for a in values if (j,a) not in forbidden[i,k]))
                            for j,values in domains if i!=j)
            if any(not opts for _,opts in remainder):continue
            if costs[i][k]+sum(costs[j][ks[0]] for j,ks in remainder)>=best:continue
            best=min(best,costs[i][k]+eliminate(remainder))
        return best

    total=sum(c[0] for i,c in enumerate(costs) if i not in graph)
    left=set(graph)
    while left:
        comp={min(left)}
        stack=list(comp)
        while stack:
            new=graph[stack.pop()]-comp
            comp.update(new)
            stack.extend(new)
        left-=comp
        total+=eliminate(tuple((i,tuple(range(len(costs[i])))) for i in sorted(comp)))
    return total


def tree_bound(costs,edges,stage):
    # Reconstruct forbidden neighbors with sets, independently of the solver's
    # bitset propagation. An unavailable neighbor can never be a valid support.
    blocked=defaultdict(lambda:defaultdict(set))
    for i,k,j,l in edges:
        blocked[i,k][j].add(l)
        blocked[j,l][i].add(k)
    scale=stage['scale']
    require(type(scale) is int and scale>0,'positive units')

    def visit(domains,node):
        while True:
            drop=[(i,k) for i,row in enumerate(domains) for k in row
                  if any(domains[j]<=bad for j,bad in blocked[i,k].items())]
            if not drop:break
            for i,k in drop:domains[i].remove(k)
            if any(not row for row in domains):return math.inf
        if 'branch' in node:
            i=node['branch']
            kids=node['children']
            require(0<=i<len(domains) and sorted(k for k,_ in kids)==sorted(domains[i]),'incomplete partition')
            return min(visit([{k} if j==i else set(r) for j,r in enumerate(domains)],child)
                       for k,child in kids)
        adj=[[x*scale for x in row] for row in costs]
        paid=0
        for clause,price in node['positive_prices']:
            require(type(price) is int and price>0,'charge')
            require(len(set(map(tuple,clause)))==len(clause)>0,'duplicate term')
            for i,k in clause:
                require(i>=0 and k>=0,'price indices')
                adj[i][k]+=price
                for j,l in clause:
                    require(i>=j or (i,k,j,l) in edges,'unsupported clause')
            paid+=price
        raw=sum(min(row[k] for k in d) for row,d in zip(adj,domains))-paid
        lower=(raw+scale-1)//scale
        require(node['lower']==lower,'integer lower bound mismatch')
        return lower

    return visit([set(range(len(row))) for row in costs],stage['tree'])


def check(folder):
    proof=read(folder/'proof.json')
    report=read(folder/'validation.json')
    inputs=[folder/x['directory'] for x in proof['inputs']]
    lib,records=library(inputs,folder)
    require(records==proof['inputs'],'sources')
    domains=[[dict(sources=o.sources,sha256=o.hash,lifts=o.stats['lifts']) for o in row] for row in lib]
    require(domains==proof['domains'],'domain or cost changed')
    costs=[[o['lifts'] for o in row] for row in domains]
    require(sum(row[0] for row in costs)==proof['routewise_lower_bound'],'base lower bound')
    edges=set()
    for stage in proof['rounds']:
        for w in stage['witnesses']:
            if isinstance(w,list):
                i,a,j,b,u,v=w
                require(0<=i<j<len(lib) and min(a,b,u,v)>=0,'indices')
                x,y=lib[i][a].spans[u],lib[j][b].spans[v]
                limit=.08 if x.lo==x.hi==y.lo==y.hi else .05
                evidence=g.compare(x.arc,y.arc,limit,Counter())
                require(evidence and evidence['status']=='violation' and evidence['witness_upper_mm']<limit,
                        'unsupported conflict')
                edges.add((i,a,j,b))
                continue
            i,j=w['route_a']-1,w['route_b']-1
            a,b=w['index_a'],w['index_b']
            require(0<=i<j<len(lib) and min(a,b,w['piece_a'],w['piece_b'])>=0,'witness indices')
            x=lib[i][a].spans[w['piece_a']]
            y=lib[j][b].spans[w['piece_b']]
            limit=.08 if x.lo==x.hi==y.lo==y.hi else .05
            evidence=g.compare(x.arc,y.arc,limit,Counter())
            require(evidence and evidence['status']=='violation' and evidence['witness_upper_mm']<limit,
                    'uncertified conflicting pair')
            require(all(w[k]==v for k,v in json.loads(json.dumps(evidence)).items()),'witness changed')
            edges.add((i,a,j,b))
    if 'tree' in proof['rounds'][-1]:
        lb=tree_bound(costs,edges,proof['rounds'][-1])
    else:
        lb=bound(costs,edges)
    path=folder/'routes_ramp.json'
    require(sha(path)==proof['board_sha256']==report['board_sha256'] and
            sha(folder/'proof.json')==report['proof_sha256'],'archive hash')
    ids=proof['selected_indices']
    require(len(ids)==1024 and all(0<=k<len(lib[i]) for i,k in enumerate(ids)),'selection')
    selected=[lib[i][k] for i,k in enumerate(ids)]
    require(read(path)['routes']==[o.route for o in selected],'selected geometry')
    clear=g.clearance([p for o in selected for p in o.spans])
    require(clear['pass_'] and clear==report['clearance'],'physical upper certificate')
    require({x.lo/2000 for o in selected for x in o.spans if x.lo==x.hi}==g.LEVELS,'plateaus')
    ub=sum(o.stats['lifts'] for o in selected)
    require(lb==ub==proof['lower_bound']==proof['upper_bound']==report['lower_bound']==
            report['upper_bound']==report['lifts'],'bounds differ')
    print('Verified',len(records),'boards,',sum(map(len,lib)),'variants,',len(edges),
          'witnesses. Exact minimum in this finite library:',ub)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path)
    check(ap.parse_args().folder.resolve())
