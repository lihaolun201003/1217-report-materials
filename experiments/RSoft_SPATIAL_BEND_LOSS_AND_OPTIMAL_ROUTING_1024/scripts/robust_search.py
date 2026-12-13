"""Root relaxation for the 32-condition minimax supplement."""
from robust32 import *
from opt_bound import cut_row,separate_two
import collections
DPRICE=10**8
def price(b,ids,diff,B,h,rhs,x,dual,w):
    # cover with exact integer weights, summing exactly to DPRICE
    w=np.maximum(w,0.);w/=w.sum()
    weight=np.rint(w*DPRICE).astype(np.int64)
    weight[np.argmax(w)]+=DPRICE-int(weight.sum())
    lam=np.rint(-np.minimum(dual,0.)*DPRICE*rhs).astype(np.int64)
    assert np.max(np.abs(B.T@lam.astype(float)))<8.e18
    v=diff@weight+B[:,ids].T@lam
    lo=np.minimum.reduceat(v,np.r_[0,np.nonzero(np.diff(b.row[ids]))[0]+1])
    assert len(lo)==1024
    value=sum(map(int,lo))-sum(int(a)*int(z) for a,z in zip(lam,h))
    return value,v-lo[b.row[ids]],weight,lam
def master():
    b=Problem()
    fields,base,peaks,ids,diff=costs(b)
    cert=jread(H/'solution.json')
    target=cert['max_delta_ndb']-1
    nc=len(b.cliques);scale=1e5
    B=sparse.vstack([b.A,b.E,b.lift[None,:]],format='csr',dtype=np.int64)
    h=np.r_[np.ones(B.shape[0]-1,np.int64),np.int64(1778)]
    cuts=[];wall=time.perf_counter()
    start=0
    while True:
        keep=np.r_[0:nc,nc+1024:len(h)]
        # use the <= lift relaxation for an integer-price certificate
        I=sparse.bmat([[B[keep][:,ids],None],[sparse.csr_matrix(diff.T/scale),-np.ones((32,1))]],format='csr')
        E=sparse.hstack([b.E[:,ids],sparse.csr_matrix((1024,1))])
        r=linprog(np.r_[np.zeros(len(ids)),1.],I,np.r_[h[keep],np.zeros(32)],E,np.ones(1024),
                 bounds=[(0,None)]*len(ids)+[(None,None)],method='highs',
                 options=dict(primal_feasibility_tolerance=1e-8,dual_feasibility_tolerance=1e-8))
        assert r.success,r.message
        x=np.zeros(b.n);x[ids]=r.x[:-1]
        dual=np.zeros(len(h));dual[keep]=r.ineqlin.marginals[:-32]
        value,slack,weights,lam=price(b,ids,diff,B,h,scale,x,dual,-r.ineqlin.marginals[-32:])
        gap=DPRICE*target-value
        frac=(abs(x-np.rint(x))>1e-6)
        viable=ids[slack<=gap]
        mask=np.zeros(b.n,bool);mask[viable]=True
        d=b.prune(mask)
        print('LP',start,'cuts',len(cuts),'time',round(time.perf_counter()-wall,3),'nonint',int(frac.sum()),'gap',gap/DPRICE,'opt',len(viable),
              None if d is None else len(b.keep(d)),'tight',int((lam>gap).sum()),'weights',[(fields[i],int(a)) for i,a in enumerate(weights) if a],flush=True)
        new=separate_two(B,h,x,attempt=start%3)
        if not new or start>=8:break
        more=[];rhs=[]
        for p,z in new:
            v,t=cut_row(B,h,p,z)
            assert v@x>t+1.e-6
            more.append(sparse.csr_matrix(v[None,:]));rhs.append(t)
        cuts.extend(new)
        B=sparse.vstack([B,*more],format='csr');h=np.r_[h,rhs]
        start+=1
    assert d is not None
    js=b.keep(d)
    print('remaining options',len(js),'domains',collections.Counter(a.bit_count() for a in d))
    chosen=set(map(int,js))
    import networkx as nx
    G=nx.Graph();G.add_nodes_from(i for i,a in enumerate(d) if a.bit_count()>1)
    for i,k,u,j in b.edges:
        if b.cols[i,k] in chosen and b.cols[u,j] in chosen:G.add_edge(i,u)
    print('components',collections.Counter(map(len,nx.connected_components(G))))
    dropped=np.ones(b.n,bool);dropped[ids]=False
    output=dict(target=target,weights=weights.tolist(),scale=DPRICE,
        prices=[[int(i),int(lam[i])] for i in np.flatnonzero(lam)],cuts=cuts,raw=value,ceiling=-(-value//DPRICE),active=len(chosen))
    jwrite(H/'root_relaxation.json',output)
if __name__=='__main__':master()

