"""Refine the locally parallel exposure score without counting a length twice.

The score uses the nearest point on the *receiving route* at every source
station and replaces distances beyond 100 um by 100 um. Lower/upper numbers
here concern quadrature of that one counterfactual score, not actual power.
This file only reads packed inputs, no geometry library or solver required.
"""
from common import *
import argparse
X=ROOT/'10_crosstalk_validation'
DIR=X/'modal'/'exposure'
FRACTION=.01
def dot(a,b):return np.einsum('ij,ij->i',a,b)
def norm(a):return np.sqrt(dot(a,a))
def add(p,t,v):return p+t[:,None]*v
def positions(p,t,n,r,s):
    a=s/r;c=np.cos(a);v=np.sin(a)
    return add(add(p,r*v,t),r*2*np.sin(.5*a)**2,n),add(t*c[:,None],v,n)
def distance(p,y,P,Q,T,N,R,L):
    q,t,n,r=P[y],T[y],N[y],R[y]
    v=p-q
    u=dot(v,t)
    coord=r*np.arctan2(u,r-dot(v,n))
    bad=(coord<0)|(coord>L[y])
    # Includes projections that wrap across the atan2 cut.
    tail=Q[y]-q
    w=np.where(2*dot(tail,v)>dot(tail,tail),L[y],0.)
    s=np.where(bad,w,coord)
    a=s/r
    return (v-(r*np.sin(a))[:,None]*t)-(r*2*np.sin(.5*a)**2)[:,None]*n
def spans(i,j,P,Q,L,R):
    chord=Q-P;U=norm(chord);E=chord/U[:,None]
    S=R*2*np.sin(.25*L/R)**2
    x=E[i];y=E[j];w=P[j]-P[i]
    a=dot(w,x);b=dot(chord[j],x)
    h=100.+S[i]+S[j]+.000004
    l=np.maximum(0.,a+np.minimum(0.,b)-h)
    r=np.minimum(U[i],a+np.maximum(0.,b)+h)
    orth=x-dot(x,y)[:,None]*y
    sn=norm(orth);safe=np.maximum(sn,1.e-12);c=dot(w,orth)/safe
    l=np.where(sn>1.e-8,np.maximum(l,(c-h)/safe),l)
    r=np.where(sn>1.e-8,np.minimum(r,(c+h)/safe),r)
    def s(d):
        return .5*L[i]+R[i]*np.arcsin((np.clip(d,0.,U[i])-.5*U[i])/R[i])
    assert np.all(r>=l-1.e-3),(r-l).min()
    return np.maximum(0.,s(l)-.00001),np.minimum(L[i],s(r)+.00001)
def prepare(tag):
    with np.load(DIR/(tag+'_arcs.npz'),allow_pickle=False) as f:
        m=f['arc_mm'];pairs=f['index']
    with np.load(DIR/(tag+'_intervals.npz'),allow_pickle=False) as f:
        d=f['lower_um'];length=f['length_um']
        for k,s in enumerate(('source_1based','receiver_1based')):
            assert np.array_equal(m[pairs[:,k],0],f[s])
    owners=m[:,0].astype(np.int64)-1
    P=m[:,3:6]*1000;Q=m[:,6:9]*1000;T=m[:,9:12];K=m[:,12:15];L=m[:,15]*1000
    R=1000./np.maximum(norm(K),1.e-21)
    N=K*(R*.001)[:,None]
    assert np.max(L/R)<np.pi/2 and R.min()>14999.999
    assert np.max(norm(positions(P,T,N,R,L)[0]-Q))<.0001
    assert np.max(abs(length-np.bincount(owners,weights=L)))<.0001
    i,j=pairs.T
    i,j=np.r_[i,j].astype('i8'),np.r_[j,i].astype('i8')
    # Group by source primitive and receiving channel; no overlaps across groups.
    code=i*1024+owners[j];order=np.argsort(code,kind='stable')
    i,j,c,d=i[order],j[order],code[order],np.r_[d,d][order]
    l,r=spans(i,j,P,Q,L,R)
    return (P,Q,T,N,R,L,owners,i,j,c,d,length,l,r)
def cells(arg,step,edges):
    P,Q,T,N,R,L,owners,i,j,c,d,length,l,r=arg
    count=np.ceil(L/step).astype('i8')
    width=L/count;h=width[i]
    first=np.maximum(0,np.floor(l/h).astype('i8'))
    past=np.minimum(count[i],1+np.floor(r/h).astype('i8'))
    size=np.maximum(0,past-first)
    groups=np.r_[0,np.flatnonzero(np.diff(c))+1,len(c)]
    sums=np.r_[0,size.cumsum()]
    left=0;t=time.perf_counter()
    while left<len(c):
        # Never split a group at a vectorization boundary.
        cut=np.searchsorted(sums,sums[left]+78000)
        right=groups[min(len(groups)-1,np.searchsorted(groups,cut))]
        if right==left:raise AssertionError('empty batch')
        q=np.repeat(np.arange(left,right),size[left:right])
        loc=np.arange(len(q))-sums[q]+sums[left]+first[q]
        left=right
        if not len(q):continue
        x=i[q];y=j[q]
        A=width[x]*.5
        p,tan=positions(P[x],T[x],N[x],R[x],(loc+.5)*width[x])
        vec=distance(p,y,P,Q,T,N,R,L)
        gap=norm(vec)
        assert np.min(gap-d[q])>-.0002,(gap-d[q]).min()
        der=abs(dot(tan,vec))
        # Endpoint-optimal projections on arcs shorter than pi satisfy
        # n.(q'-q) <= |q'-q|^2/(2R). Complete the square in q'-q, then
        # bound the source tangent residual by A^2/(2Rsource).
        down=gap**2-2*der*A-gap*A*A*(1/R[x]+1/np.maximum(R[y]-gap,1.e-6))
        upper=gap**2+2*der*A+(1+gap/R[x])*A*A
        lo=np.maximum(np.maximum(d[q],gap-A),np.sqrt(np.maximum(0,down))-.00002)
        hi=np.minimum(gap+A,np.sqrt(upper))+.00002
        assert lo.min()>=edges[0] and np.min(hi-lo)>-1.e-6
        assert loc.min()>=0 and loc.max()<2**26
        ids=c[q]*2**26+loc
        if np.any(np.diff(ids)<=0):
            order=np.argsort(ids,kind='stable')
            ix=np.r_[0,np.flatnonzero(np.diff(ids[order]))+1]
            lo=np.minimum.reduceat(lo[order],ix)
            hi=np.minimum.reduceat(hi[order],ix)
            s=order[ix]
            x=x[s];y=y[s];gap=np.minimum.reduceat(gap[order],ix)
        assert np.min(gap-lo)>-.0002 and np.min(hi-gap)>=0
        # At support boundary 100 um the score stays at its (small) tail.
        yield owners[x],owners[y],width[x],lo,hi
def integrate(tag,arg,step,rows):
    edges=np.array([float(r['lower_um']) for r in rows])
    linear='odd_upper' in rows[0]
    k=np.array([[float(r[h+('_upper' if linear else '_per_um')]) for r in rows] for h in ('fund','odd')])
    assert np.all(np.diff(k,axis=1)<=0)
    tidx=np.flatnonzero(edges==100.).item()
    n=1024
    A=np.zeros((2,2,n*n))
    widths=np.zeros(n*n)
    N=0
    t=time.monotonic()
    for i,j,dx,l,u in cells(arg,step,edges):
        p=i*n+j
        N+=len(i)
        # Select one contribution for each distinct source station.
        k0=np.flatnonzero(l<100.)
        if not len(k0):continue
        p=p[k0];dx=dx[k0]
        ix=np.r_[0,np.flatnonzero(np.diff(p))+1];pid=p[ix]
        np.add.at(widths,pid,np.add.reduceat(dx,ix))
        for side,a in enumerate((u[k0],l[k0])):
            if not linear:
                idx=np.minimum(tidx,np.searchsorted(edges,a,side='right')-1)
                assert idx.min()>=0
            for m in [0,1]:
                coef=np.interp(np.minimum(a,100.),edges,k[m]) if linear else k[m,idx]
                pressure=(coef-k[m,tidx])*dx
                np.add.at(A[m,side],pid,np.add.reduceat(pressure,ix))
    L=arg[11]
    assert np.min(L[:,None]-widths.reshape(n,n))>-.0001
    A=A.reshape(2,2,n,n)
    for m in (0,1):
        A[m]+=k[m,tidx]*L[:,None]
        assert np.all(A[m,0]<=A[m,1]*(1+1.e-12))
        for sub in A[m]:np.fill_diagonal(sub,np.nan)
    print(utc(),tag,step,'cells',N,'elapsed',round(time.monotonic()-t,3),flush=True)
    return A**2,widths.reshape(n,n)


def db(v):return 10*np.log10(v)
def summary(tag,step,A):
    rows=[]
    for f in (0.,.001,.01,.1,1.):
        p=(1-f)*A[0]+f*A[1]
        c=np.nansum(p,axis=1)
        i,j=np.unravel_index(np.nanargmax(p[1]),p[1].shape)
        v=np.argmax(c[1]);u=np.nanargmax(p[1,:,v])
        upper=db(np.nanmax(p[1])); lower=db(np.nanmax(p[0]))
        rows.append(dict(board=tag,step_um=step,fraction=f,peak_lower_db=lower,peak_upper_db=upper,
           pair_gap_db=upper-lower,source=i+1,receiver=j+1,channel_lower_db=db(max(c[0])),channel_upper_db=db(max(c[1])),
           victim=v+1,highest_source=u+1,highest_share=p[1,u,v]/c[1,v],median_db=db(np.median(c[1])),
           max_channel_gap_db=max(db(c[1]/c[0])),channel_gap_db=db(max(c[1])/max(c[0])),p95_upper_db=db(np.quantile(c[1],.95)),
           direct_native=False))
        if f==.01:print('peak',upper,i+1,j+1,'victim',v+1,'range',db(max(c[0])),db(max(c[1])),flush=True)
    return rows
def export(tag,A,widths,step,tab):
    mask=~np.eye(1024,dtype=bool)
    assert np.all(np.isfinite(A)==mask) and np.nanmin(A)>0 and np.nanmax(A)<1
    rows=[];contributors=[];results=[];f=FRACTION
    cond=(1-f)*A[0]+f*A[1];inc=np.nansum(cond,axis=1)
    # Include key directed pairs even where the only applicable term is
    # the far-tail scenario. The scope is carried in every output.
    watches=[(637,75),(637,452),(741,713),(666,530),(396,393),(178,391),(323,197),(367,196)]
    watches=[(a-1,b-1) for u,v in watches for a,b in ((u,v),(v,u))]
    watches.extend((i-1,int(np.nanargmax(cond[1,i-1]))) for i in (637,741,139))
    top=[np.unravel_index(t,mask.shape) for t in np.argsort(np.where(mask,-cond[1],np.inf).ravel())[:20]]
    for j in range(1024):
        i=int(np.nanargmax(cond[1,:,j]))
        rows.append(dict(board=tag,receiver=j+1,main_source=i+1,fraction=f,pair_db=db(cond[1,i,j]),
                inbound_db=db(inc[1,j]),lower_db=db(inc[0,j]),main_share=cond[1,i,j]/inc[1,j],
                n_exposed=int(np.sum(widths[:,j]>0))))
    for j in np.argsort(-inc[1])[:10]:
        for rank,i in enumerate(np.argsort(-cond[1,:,j])[:10],1):
            contributors.append(dict(board=tag,receiver=j+1,source=i+1,rank=rank,fraction=f,pair_db=db(cond[1,i,j]),
                inbound_db=db(inc[1,j]),share=cond[1,i,j]/inc[1,j],screened_um=widths[i,j]))
            watches.append((i,j))
    for i,j in dict.fromkeys(top+watches):
        results.append(dict(board=tag,source=i+1,receiver=j+1,fraction=f,lower_db=db(cond[0,i,j]),upper_db=db(cond[1,i,j]),
            fund_db=db(A[0,1,i,j]),odd_db=db(A[1,1,i,j]),screened_um=widths[i,j],tail_only=widths[i,j]<=0,
            reverse_upper_db=db(cond[1,j,i]),direction_change_db=db(cond[1,i,j]/cond[1,j,i])))
    cwrite(DIR/(tag+'_channels.csv'),rows)
    cwrite(DIR/(tag+'_contributors.csv'),contributors)
    cwrite(DIR/(tag+'_directions.csv'),results)
    np.savez_compressed(DIR/(tag+'_integrated.npz'),fund_lower=A[0,0],fund_upper=A[0,1],odd_lower=A[1,0],odd_upper=A[1,1],
        mask=mask,step_um=np.array(step),route_ids=np.arange(1,1025))
    cwrite(DIR/(tag+'_limits.csv'),tab)
def main(tag,steps,refine=False):
    arg=prepare(tag)
    rows=cread(DIR/'fine_shells.csv')
    tab=[];joint=None
    if refine:
        # Continue from a previously exported enclosure. No rerun of the coarse meshes.
        with np.load(DIR/(tag+'_integrated.npz'),allow_pickle=False) as f:
            joint=np.stack([[f[m+'_'+b] for b in ('lower','upper')] for m in ('fund','odd')])
            old=float(f['step_um'])
        tab=cread(DIR/(tag+'_limits.csv'))
        assert old==float(tab[-1]['step_um']) and old>max(steps)
    for h in steps:
        A,w=integrate(tag,arg,h,rows)
        # Two independent partitions must give overlapping intervals
        # even though all their cell boundaries may be different.
        if joint is None:joint=A.copy()
        else:
            joint[:,0]=np.maximum(joint[:,0],A[:,0])
            joint[:,1]=np.minimum(joint[:,1],A[:,1])
            assert np.nanmax(joint[:,0]/joint[:,1])<1+2.e-7
        tab.extend(summary(tag,h,A))
    export(tag,A,w,h,tab)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('boards',nargs='*',default=['Z1778','Z2177'])
    p.add_argument('--steps',type=float,nargs='+',default=[8.,2.])
    p.add_argument('--refine',action='store_true')
    a=p.parse_args()
    assert min(a.steps)>.02 and a.steps==sorted(a.steps,reverse=True)
    for tag in a.boards:main(tag,a.steps,a.refine)
    cwrite(DIR/'integrated_comparison.csv',[r for p in sorted(DIR.glob('*_limits.csv')) for r in cread(p)])

