"""Cutoff sensitivity of the conditional locally-parallel model.

For a nonincreasing radial scenario k, split its 140-um-capped kernel as
  k(min(d,140)) = k(min(d,100)) - k(100) + k(clip(d,100,140)).
Re-use the prior 0.5-um near-field enclosure exactly. Add the second band
directly from the saved full-board analytic elements with a *fresh* broad
phase. This code neither consumes nor enlarges the native evidence mask.
"""
from contact_integral import *

def outer_pairs(P,Q,R,L,owner):
    sag=R*2*np.sin(.25*L/R)**2
    lo=(np.minimum(P,Q)-sag[:,None]).T.copy()
    hi=(np.maximum(P,Q)+sag[:,None]).T.copy()
    # An arc lies in a tube about its chord of radius sag. Even in the
    # presence of nearly parallel tangents this sweep uses necessary tests.
    margin=140.00002
    a,b,c=lo-margin;A,B,C=hi+margin
    pairs=[]
    for i in range(1,len(owner)):
        ids=np.flatnonzero((owner[:i]!=owner[i])&(lo[0,:i]<=A[i])&(hi[0,:i]>=a[i])&
            (lo[1,:i]<=B[i])&(hi[1,:i]>=b[i])&(lo[2,:i]<=C[i])&(hi[2,:i]>=c[i]))
        if len(ids):pairs.append(np.vstack([np.full(len(ids),i),ids]))
    i,j=np.concatenate(pairs,axis=1)
    print(utc(),'AABB',len(i),flush=True)
    # Cull by separation of parallel supporting planes and retain possible
    # arc-length intervals on the source, never a sampled polyline gap.
    U=norm(Q-P);E=(Q-P)/U[:,None]
    def part(i,j):
        x=E[i];y=E[j];w=P[j]-P[i]
        a=dot(w,x);b=dot(Q[j]-P[j],x)
        h=margin+sag[i]+sag[j]
        l=np.maximum(0.,a+np.minimum(0.,b)-h)
        r=np.minimum(U[i],a+np.maximum(0.,b)+h)
        n=np.cross(x,y);cn=norm(n)
        orth=np.cross(y,n)
        sn=norm(orth);safe=np.maximum(sn,1.e-12);z=dot(w,orth)/safe
        l=np.where(sn>1.e-7,np.maximum(l,(z-h)/safe),l)
        r=np.where(sn>1.e-7,np.minimum(r,(z+h)/safe),r)
        dist=norm(np.cross(w,x))
        possible=((cn<1.e-7)|(abs(dot(w,n))<=h*cn+1.e-8))&(dist<=h+cn*U[j])&(r>=l-.00002)
        # The bound dist - cn*U[j] is the triangle inequality along the second chord.
        i0=i[possible]
        def s(d):
            return .5*L[i0]+R[i0]*np.arcsin((np.clip(d[possible],0.,U[i0])-.5*U[i0])/R[i0])
        return i0,j[possible],np.maximum(0.,s(l)-.00003),np.minimum(L[i0],s(r)+.00003)
    v=[]
    for k in range(0,len(i),60000):
        a=slice(k,k+60000)
        v.extend([part(i[a],j[a]),part(j[a],i[a])])
    return tuple(np.concatenate(q) for q in zip(*v))

def extend(tag):
    P,Q,T,N,R,L,owner,i0,j0,c0,d0,length,l0,r0=prepare(tag)
    i,j,l,r=outer_pairs(P,Q,R,L,owner)
    def idx(i,j):return i*len(P)+j
    lookup=idx(i,j)
    assert len(np.unique(lookup))==len(lookup)
    # Every event in the independently generated 100 um narrow-phase list
    # must occur in this fresh index, in both directions.
    assert np.isin(idx(i0,j0),lookup).all()
    assert (r>=l).all()
    c=i*1024+owner[j];order=np.argsort(c,kind='stable')
    # The existing geometry certificate gives a >49.95-um lower bound.
    # Only completeness up to 140 um is needed in this outer band.
    print(utc(),tag,'retained',len(i),'contains',len(i0),'prior oriented events',flush=True)
    return (P,Q,T,N,R,L,owner,i[order],j[order],c[order],np.full(len(i),49.95),length,l[order],r[order])

def outer_band(arg,step,edges,k,zero):
    accum=np.zeros((2,2,1024*1024));N=0
    for i,j,dx,lo,hi in cells(arg,step,edges):
        N+=len(i);active=lo<140.
        if not np.any(active):continue
        p=(i*1024+j)[active]
        ix=np.r_[0,np.flatnonzero(np.diff(p))+1];pid=p[ix]
        z=dx[active]
        for side,ds in enumerate((hi,lo)):
            d=np.clip(ds[active],100.,140.)
            for m in [0,1]:
                x=(np.interp(d,edges,k[m])-zero[m])*z
                np.add.at(accum[m,side],pid,np.add.reduceat(x,ix))
    print(utc(),'step',step,'cells',N,flush=True)
    accum=accum.reshape(2,2,1024,1024)
    assert np.all(accum[:,1]>=accum[:,0]-2.e-20)
    return accum,N

def bound(tag,arg,steps):
    table=cread(DIR/'fine_shells.csv')
    edges=np.array([float(v['lower_um']) for v in table])
    k=np.array([[float(v[h+'_upper']) for v in table] for h in ['fund','odd']])
    assert np.all(np.diff(k,axis=1)<=0) and edges[-1]==140.
    cap=k[:,np.flatnonzero(edges==100.).item()]
    L=arg[11]
    base=cap[:,None,None]*L[None,:,None]
    tail=k[:,-1,None,None]*L[None,:,None]
    with np.load(DIR/(tag+'_integrated.npz'),allow_pickle=False) as f:
        z=np.stack([[np.sqrt(f[m+'_'+b]) for b in ('lower','upper')] for m in ('fund','odd')])
        assert float(f['step_um'])<=.5
    floor=z[:,0]-base
    assert np.nanmin(floor)>-1.e-18
    summary=[];prev=None;design=[]
    for step in steps:
        tmp,n=outer_band(arg,step,edges,k,k[:,-1])
        if prev is None:combined=tmp
        else:
            combined[:,0]=np.maximum(prev[:,0],tmp[:,0])
            combined[:,1]=np.minimum(prev[:,1],tmp[:,1])
            assert np.all(combined[:,1]+1.e-17>=combined[:,0])
        prev=combined
        # Drop at most the full length times k(140) from the lower side.
        # This treats the far contribution as unknown within the scenario.
        lo=np.maximum(0.,floor)+combined[:,0]
        upper=np.minimum(z[:,1],z[:,1]-base+combined[:,1]+tail)
        full=np.stack([lo,upper],axis=1)**2
        assert np.nanmin(upper-lo)>-1.e-16
        for m in full:
            for g in m:assert np.array_equal(np.isfinite(g),~np.eye(1024,dtype=bool))
        cond=.99*full[0]+.01*full[1]
        agg=np.nansum(cond,axis=1);u=int(np.argmax(agg[1]))
        assert np.min(agg)>0
        other=np.max(np.delete(agg[1],u))
        assert agg[0,u]<=agg[1,u]
        for side,label in enumerate(['lower','upper']):
            y=db(agg[side])
            v=cond[side]
            a,b=np.unravel_index(np.nanargmax(v),v.shape)
            r=dict(board=tag,outer_step_um=step,side=label,exposed_cells=n,odd_fraction=.01,
                   peak_pair_db=db(v[a,b]),strongest_source=a+1,strongest_receiver=b+1,
                   strongest_inbound_db=max(y),max_receiver=int(y.argmax()+1),median_db=np.median(y),
                   p95_db=np.quantile(y,.95),p99_db=np.quantile(y,.99),top_over_others_db=db(agg[0,u]/other),
                   max100_vs_min140_db=db(np.max(np.nansum(.99*z[0,1]**2+.01*z[1,1]**2,axis=0))/max(agg[0])),
                   max_receiver_spread_db=max(db(agg[1]/agg[0])))
            for h in [85,80,75,70,65,60]:r['count_ge_minus'+str(h)]=int(sum(y>=-h))
            summary.append(r)
        print(utc(),tag,'max vs median',np.round([[a['strongest_inbound_db'],a['median_db'],
             a['top_over_others_db'],a['count_ge_minus70']] for a in summary[-2:]],6).tolist(),flush=True)
    for i in range(1024):
        v=cond[1,:,i];j=np.nanargmax(v)
        design.append(dict(board=tag,receiver=i+1,step_um=step,lower_db=db(agg[0,i]),upper_db=db(agg[1,i]),
                    source=int(j+1),pair_lower_power=cond[0,j,i],pair_upper_power=cond[1,j,i],
                    main_fraction=v[j]/agg[1,i],span_db=db(agg[1,i]/agg[0,i])))
    cwrite(DIR/(tag+'_cutoff.csv'),summary)
    cwrite(DIR/(tag+'_cutoff_receivers.csv'),design)
    print('saved',tag,len(summary),len(design),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='+');p.add_argument('--steps',nargs='+',type=float,default=[12.,3.])
    p.add_argument('--index-only',action='store_true')
    a=p.parse_args()
    for t in a.tags:
        args=extend(t)
        if not a.index_only:bound(t,args,a.steps)
        del args

