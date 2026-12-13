"""Geometry-only implications among already witnessed conflicts.
A fixed option can force a second route, which can eliminate further options.
Test these implications in the original master; a superset of the true feasible region.
"""
from opt_bound import *
def close(b):
    root=b.prune(np.ones(b.n,bool))
    assert root is not None
    edges=set(b.edges);drop=set()
    print('test',b.n,'baseline',len(edges))
    t=time.monotonic()
    for ix,(i,k) in enumerate(b.coords):
        if not (root[i]>>k&1):
            drop.add(ix)
            continue
        child=propagate(b.graph,narrow(root,i,k),[i])
        if child is None:
            drop.add(ix)
            continue
        for j,(orig,sub) in enumerate(zip(root,child)):
            if orig==sub or i==j:continue
            for l in bits(orig^sub):
                edges.add((i,k,j,l) if i<j else (j,l,i,k))
    print('implied edges',len(edges),'drops',len(drop),'time',round(time.monotonic()-t,2),flush=True)
    active={(i,k,m,l) for i,k,m,l in edges if b.cols[i,k] not in drop and b.cols[m,l] not in drop}
    print('live',len(active),flush=True)
    if len(active)>500000:return
    add=sorted({tuple(b.cols[x] for x in c) for c in maximal_groups(b.dom,active)}-set(b.cliques))
    print('new cliques',len(add),'terms',sum(map(len,add)),'time',round(time.monotonic()-t,2),flush=True)
    for q in drop:
        # x_q=0 represented by an implication proven from original conflict constraints.
        pass
    save_zip(MILP/'implications.json.gz',dict(invalid=sorted(drop),extra=add))
    b.A=sparse.vstack([b.A,matrix(add,b.n)],format='csr')
    for tag in ('P1779','P1786','P1791','O3','O7'):
        cfg=restrictions(b,tag)
        v,mask=setup(b,cfg)
        mask[list(drop)]=False
        keep=np.where(mask)[0]
        a=b.A;h=np.ones(a.shape[0])
        if cfg['cap']:
            a=sparse.vstack([a,b.lift[None,:]],format='csr');h=np.r_[h,cfg['cap']]
        mins=np.minimum.reduceat(v,b.lo)
        t0=time.monotonic()
        r=linprog(((v-mins[b.row])/LP_SCALE)[keep],a[:,keep],h,b.E[:,keep],np.ones(N),method='highs')
        opt=jread(MILP/tag/'solution.json')['integer_sum']
        print(tag,r.message,'gap',round(opt-(r.fun*LP_SCALE+mins.sum())),'frac',sum(abs(r.x-np.rint(r.x))>1.e-7),
             'time',round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':close(Problem())
