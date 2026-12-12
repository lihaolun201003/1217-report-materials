"""Conflict graph and exact integer lower bounds for several very different layouts."""
from solve import *
from scipy import sparse
from scipy.optimize import linprog
from propagate import supports, propagate, narrow


def graph(lib):
    parts=[]
    owner=[]
    mask=[]
    offset=[]
    for i,row in enumerate(lib):
        for k,item in enumerate(row):
            if len(row)==1:continue
            parts.extend(item.spans)
            offset.extend(range(len(item.spans)))
            mask.extend([sum(1<<s for s in item.sources)]*len(item.spans))
            owner.extend([(i,k)]*len(item.spans))
    if not parts:return {}
    masks=np.array(mask,dtype=np.uint64)
    idx=g.Index(parts)
    hits={}
    for first in range(0,len(parts),256):
        boxes=idx.box[first:first+256]+np.array([-.08,-.08,.08,.08])
        i,j=idx.tree.query(shapely.box(*boxes.T))
        i+=first
        keep=(idx.rid[i]<idx.rid[j]) & ((masks[i]&masks[j])==0) & (np.maximum(idx.lo[i]-idx.hi[j],idx.lo[j]-idx.hi[i])<100)
        for p,q in zip(i[keep].tolist(),j[keep].tolist()):
            a,b=owner[p]
            c,d=owner[q]
            key=a,b,c,d
            if key in hits:continue
            x,y=parts[p],parts[q]
            lim=.08 if x.lo==x.hi==y.lo==y.hi else .05
            hit=g.compare(x.arc,y.arc,lim,idx.counts)
            if hit and hit['status']=='violation':
                hits[key]=dict(route_a=a+1,index_a=b,piece_a=offset[p],
                               route_b=c+1,index_b=d,piece_b=offset[q],**hit)
    return hits


def bicliques(edges):
    groups=defaultdict(lambda:defaultdict(set))
    for i,x,j,y in edges:groups[i,j][x].add(y)
    for (i,j),nbr in sorted(groups.items()):
        choices=set()
        for n in nbr.values():
            s=frozenset(n)
            choices.update([s]+[k&s for k in choices if k&s])
        for opts in sorted(map(sorted,choices)):
            a=[(i,k) for k in sorted(nbr) if set(opts)<=nbr[k]]
            b=[(j,k) for k in opts]
            yield a+b


def dual_bound(costs,clauses,prices,scale,dom):
    adj=[[int(scale)*v for v in row] for row in costs]
    require(len(clauses)==len(prices),'price count')
    for c,v in zip(clauses,prices):
        require(type(v) is int and v>=0,'dual price')
        for i,k in c:adj[i][k]+=v
    lower=sum(min(x for k,x in enumerate(row) if d>>k&1) for d,row in zip(dom,adj))-sum(prices)
    return -(-lower//scale)


def maximal_groups(lib,edges):
    """Maximal cliques over conflicting whole routes and alternatives of each net."""
    adj={}
    for i,row in enumerate(lib):
        group={(i,k) for k in range(len(row))}
        for v in group:adj[v]=group-{v}
    for i,k,j,l in edges:
        adj[i,k].add((j,l));adj[j,l].add((i,k))
    def visit(r,p,x):
        if not p and not x:
            if len({a for a,b in r})>1:yield sorted(r)
            return
        u=max(p|x,key=lambda v:len(p&adj[v]))
        for v in sorted(p-adj[u]):
            yield from visit(r+[v],p&adj[v],x&adj[v])
            p.remove(v)
            x.add(v)
    remaining=set(adj)
    seen=set()
    for v in sorted(adj,key=lambda v:len(adj[v])):
        remaining.remove(v)
        yield from visit([v],remaining&adj[v],seen&adj[v])
        seen.add(v)

def optimize(lib,edges,strong=False):
    clauses=list(maximal_groups(lib,edges) if strong else bicliques(edges))
    costs=[[o.stats['lifts'] for o in row] for row in lib]
    cols={(i,k):0 for i,row in enumerate(lib) for k in range(len(row))}
    cols={x:j for j,x in enumerate(cols)}
    vec=np.array([costs[i][k] for i,k in cols])
    def matrix(groups):
        q=[(r,cols[x]) for r,c in enumerate(groups) for x in c]
        rc=np.array(q,dtype=np.int32).reshape(-1,2)
        return sparse.coo_matrix((np.ones(len(q)),(rc[:,0],rc[:,1])),shape=(len(groups),len(cols))).tocsr()
    A=matrix(clauses)
    E=matrix([[(i,k) for k in range(len(row))] for i,row in enumerate(lib)])
    G=supports(costs,edges)
    start=[(1<<len(row))-1 for row in costs]
    scale=10**7
    best=min(([next(k for k,o in enumerate(row) if src in o.sources) for row in lib]
              for src in set(s for o in lib[0] for s in o.sources)),
             key=lambda ids:sum(costs[i][k] for i,k in enumerate(ids)))
    ub=sum(costs[i][k] for i,k in enumerate(best))
    states=0
    if strong:
        from scipy.optimize import milp,LinearConstraint
        trial=milp(vec,integrality=1,constraints=[LinearConstraint(E,1,1),LinearConstraint(A,-np.inf,1)],
                   options={'time_limit':18,'mip_rel_gap':0.})
        if trial.x is not None:
            y=np.rint(trial.x)
            require(np.min(y)>=0 and np.all(E@y==1) and np.all(A@y<=1),'invalid MIP incumbent')
            if round(vec@y)<=ub:
                best=[max(range(len(row)),key=lambda k:y[cols[i,k]]) for i,row in enumerate(lib)]
                ub=round(vec@y)
        print('cliques',len(clauses),'feasible',ub,flush=True)

    def visit(dom,depth):
        nonlocal ub,best,states
        states+=1
        if dom is None:return dict(infeasible=True)
        keep=[j for (i,k),j in cols.items() if dom[i]>>k&1]
        result=linprog(vec[keep],A[:,keep],np.ones(len(clauses)),E[:,keep],np.ones(len(lib)),method='highs')
        if result.status==2:
            # A solver status alone cannot close a branch. Minimize a common
            # slack variable and use its nonnegative dual charges to obtain
            # an integer lower bound exceeding any feasible incumbent.
            phase=linprog(np.r_[np.zeros(len(keep)),1.],
                          sparse.hstack([A[:,keep],-np.ones((len(clauses),1))]),np.ones(len(clauses)),
                          sparse.hstack([E[:,keep],np.zeros((len(lib),1))]),np.ones(len(lib)),method='highs')
            require(phase.success,phase.message)
            weights=[max(0,round(-float(y)*scale)) for y in phase.ineqlin.marginals]
            for factor in (1,10**3,10**6,10**9):
                prices=[v*factor for v in weights]
                lower=dual_bound(costs,clauses,prices,scale,dom)
                if lower>=ub:
                    return dict(lower=lower,positive_prices=[(c,v) for c,v in zip(clauses,prices) if v])
            raise ValueError('No integer evidence of LP infeasibility')
        require(result.success,result.message)
        prices=[max(0,round(-float(y)*scale)) for y in result.ineqlin.marginals]
        lb=dual_bound(costs,clauses,prices,scale,dom)
        node=dict(lower=lb,positive_prices=[(c,v) for c,v in zip(clauses,prices) if v])
        if states<=15:print('depth',depth,'options',len(keep),'integer lower',lb,'best',ub,flush=True)
        if strong and states>600:raise RuntimeError('certificate tree too large')
        if lb>=ub:return node
        x=np.zeros(len(cols))
        x[keep]=result.x
        if np.max(abs(x-np.rint(x)))<1.e-6:
            ids=[max(range(len(row)),key=lambda k:x[cols[i,k]]) for i,row in enumerate(lib)]
            value=sum(costs[i][k] for i,k in enumerate(ids))
            require(value==lb,'Integer price precision')
            ub,best=value,ids
            return node
        free={i for (i,k),j in cols.items() if 1.e-6<x[j]<1-1.e-6}
        # A high-degree route fixes many other routes through pairwise support.
        if strong:
            def score(i):
                sizes=[]
                for k in range(len(lib[i])):
                    if not (dom[i]>>k&1):continue
                    child=propagate(G,narrow(dom,i,k),[i])
                    gain=sum(a.bit_count()-b.bit_count() for a,b in zip(dom,child)) if child else len(cols)
                    sizes.append(gain)
                return (min(sizes)+.05*sum(sizes)/len(sizes))/len(sizes)
            i=max(sorted(free,key=lambda r:-len(G[r]))[:12],key=score)
        else:i=max(sorted(free),key=lambda r:len(G[r]))
        choices=sorted((k for k in range(len(costs[i])) if dom[i]>>k&1),
                       key=lambda k:-x[cols[i,k]])
        children=[]
        for k in choices:
            child=visit(propagate(G,narrow(dom,i,k),[i]),depth+1)
            children.append((k,child))
        return dict(branch=i,children=children)

    tree=visit(start,0)
    if strong:
        # Equal-count exchanges. All lower-bound proofs use only the lift count.
        for _ in range(20):
            edits=0
            for i,row in enumerate(lib):
                for k in range(best[i]):
                    if costs[i][k]!=costs[i][best[i]]:continue
                    if all(not (blocked[k]>>best[j]&1) for j,blocked in G[i].items()):
                        best[i]=k;edits+=1;break
            if not edits:break
    # Store local span indices only. The checker recomputes continuous
    # violations, including a strict upper distance bound, for every clause.
    witnesses=[[*key,e['piece_a'],e['piece_b']] for key,e in sorted(edges.items())]
    print('certified integer solution',ub,'states',states,flush=True)
    return best,ub,dict(scale=scale,tree=tree,states=states,witnesses=witnesses)


def fast(out,inputs,strong=False):
    out=out.resolve()
    require(inputs and len(inputs)<=64 and all(x.resolve()!=out for x in inputs),'Separate output. At most 64 boards.')
    lib,records=library(inputs,out)
    first=sum(row[0].stats['lifts'] for row in lib)
    print('starting lower bound',first,'options',sum(map(len,lib)),flush=True)
    edges=graph(lib)
    print('conflicts',len(edges),flush=True)
    sel,lb,c=optimize(lib,edges,strong)
    proof=dict(inputs=records,routewise_lower_bound=first,unique_routes=sum(map(len,lib)),
               method='Integer dual prices of mutually incompatible assignment sets. Each net takes one option. '
                      'Selected route geometry is independently checked using the continuous clearance certificate.',
               domains=[[dict(sources=o.sources,sha256=o.hash,lifts=o.stats['lifts']) for o in row]
                        for row in lib],rounds=[c],selected_indices=sel,lower_bound=lb)
    save_result(out,inputs,False,lib,records,proof,len(c['witnesses']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    parser.add_argument('inputs',type=Path,nargs='+')
    parser.add_argument('--strong',action='store_true')
    opt=parser.parse_args()
    fast(opt.out,opt.inputs,opt.strong)
