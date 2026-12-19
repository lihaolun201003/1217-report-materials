"""Classify real 3D near-contact witnesses. Resolve simultaneous neighbouring guides."""
from board_base import *
import numpy as np
import contact_integral as ci
from collections import defaultdict,Counter
from history_xt import table
N=1024
LABELS=['none','registered_crossing','same_plane_parallel','other_plane_parallel','same_plane_counter',
        'other_plane_counter','same_plane_nonparallel','projected_near_intersection','other_plane_nonparallel',
        'planar_arc','ordinary_lift','through_ramp','skew_turn','long_ramp']
def ranks(z,k,planes):
    rows=np.abs(z[:,None]-planes[None,:])
    flat=k=='flat'
    assert np.max(np.min(rows[flat],axis=1))<1.e-6
    return np.where(flat,np.argmin(rows,axis=1)+1,0).astype('u1')
def classify(tag,A,G,planes):
    i,j=A['index'].T
    a,b=A['source_1based'].astype(int)-1,A['receiver_1based'].astype(int)-1
    x,y=A['witness_a_mm'],A['witness_b_mm']
    gap=np.linalg.norm(x-y,axis=1)*1.e3
    assert np.max(abs(gap-A['upper_um']))<1.e-4
    k=A['arc_kind'];arc=A['arc_mm']
    ra,rb=ranks(x[:,2],k[i],planes),ranks(y[:,2],k[j],planes)
    co=A['sense']==1;contra=A['sense']==-1
    alpha=A['angle_deg']
    flat=(ra>0)&(rb>0);same=(ra==rb)&flat
    crossing=(G['crossing_count'][a,b]>0)&(gap<.05)
    planar_arc=(np.linalg.norm(arc[:,12:15],axis=1)>1.e-15)&(k=='flat')
    geo_order=['transition','through_ramp','skew_turn','long_ramp']
    curved=planar_arc[i]|planar_arc[j]
    xy_um=np.linalg.norm(x[:,:2]-y[:,:2],axis=1)*1000
    projected=(xy_um<=.1)&(np.minimum(alpha,180.-alpha)>1.e-3)&flat&~same
    typ=np.where(same,6,8)
    typ[projected]=7
    typ[curved]=9
    for num,knd in enumerate(geo_order,10):typ[(k[i]==knd)|(k[j]==knd)]=num
    typ[co]=np.where(same[co],2,3);typ[contra]=np.where(same[contra],4,5)
    typ[crossing]=1
    assert np.all(typ>0)
    code=a*N+b
    # Anchor each reference to the smallest sampled upper gap. Tie resolution is
    # deterministic at 1e-6 µm. Pair scores are never split by primitive count.
    order=np.lexsort((np.arange(len(a)),-A['overlap_mm'],np.round(gap,6),code))
    _,ix,cnt=np.unique(code[order],return_index=True,return_counts=True)
    t=order[ix];u=a[t];v=b[t]
    n=G['near_100um']
    assert n.sum()==2*len(t) and n[u,v].all()
    assert np.all(cnt==G['near_piece_counts'][u,v])
    assert np.max(abs(gap[t]-G['gap_hi_um'][u,v]))<=.00001
    typemap=np.zeros((N,N),np.uint8);typemap[u,v]=typemap[v,u]=typ[t]
    lr=np.zeros_like(typemap)
    lr[u,v]=ra[t];lr[v,u]=rb[t]
    anchors=np.zeros((N,N),np.int32)-1;anchors[u,v]=anchors[v,u]=t
    mask=np.zeros((N,N),np.uint16)
    rows=[]
    for code_id,label in enumerate(LABELS[1:],1):
        hit=typ==code_id
        hit_pair=np.unique(code[hit])
        mask.flat[hit_pair]|=np.uint16(1<<(code_id-1))
        rows.append(dict(board=tag,code=code_id,category=label,primitive_pairs=int(hit.sum()),
           unordered_with_this_class=len(hit_pair),unordered_primary=int(np.sum(typ[t]==code_id)),
           minimum_witness_um=float(gap[hit].min()) if hit.any() else None,
           longest_flat_overlap_mm=float(A['overlap_mm'][hit].max()) if hit.any() else None))
    mask|=mask.T
    assert np.array_equal(typemap>0,n) and np.array_equal(mask>0,n)
    assert np.array_equal(G['crossing_count']>0,typemap==1)
    assert np.count_nonzero(~n & np.isfinite(G['gap_hi_um']))==0
    np.savez_compressed('classes.npz',principal_class=typemap,all_class_bits=mask,
        nearest_witness_index=anchors,source_layer_rank=lr,class_names=np.array(LABELS),
        plane_heights_mm=planes,per_contact_class=typ.astype('u1'),per_contact_gap_um=gap,
        per_contact_planar_arc=curved,per_contact_projected=projected,per_contact_layer_a=ra,
        per_contact_layer_b=rb,per_contact_crossing=crossing)
    cwrite('class_counts.csv',rows)
    return dict(principal_pairs=len(t),n_projected_primitive_pairs=int(projected.sum()),
       n_plane_arc_primitive_pairs=int(curved.sum()),n_registered_crossing_pairs=int(np.count_nonzero(typemap==1)//2),
       same_layer_near_non_cross=int(np.sum((lr==lr.T)&(lr!=0)&(typemap!=1))//2),
       adjacent_layer_near=int(np.sum((np.abs(lr.astype(int)-lr.T)==1)&(lr!=0)&(lr.T!=0))//2))
def witness(tag,A,G):
    """Check all other candidate primitives against each internal witness station."""
    m=A['arc_mm'];owner=m[:,0].astype(int)
    P=m[:,3:6]*1000;Q=m[:,6:9]*1000;T=m[:,9:12];K=m[:,12:15];L=m[:,15]*1000
    R=1000./np.maximum(ci.norm(K),1.e-21);Ndir=K*(R*.001)[:,None]
    i,j=A['index'].T
    p=np.vstack([A['witness_a_mm'],A['witness_b_mm']])*1000
    src=np.r_[i,j];other=np.r_[j,i]
    index=np.argsort(src,kind='stable')
    src=src[index];other=other[index];p=p[index]
    origin=p-P[src]
    s=R[src]*np.arctan2(ci.dot(origin,T[src]),R[src]-ci.dot(origin,Ndir[src]))
    assert s.min()>-.0001 and max(s-L[src])<.0001
    vp,_=ci.positions(P[src],T[src],Ndir[src],R[src],s)
    assert max(ci.norm(vp-p))<.0001
    station=s*.001+A['arc_offset_mm'][src]
    group=np.bincount(src,minlength=len(owner));ini=np.r_[0,np.cumsum(group)]
    # Process station batches. One guide represented by multiple segments counts once.
    degree=np.zeros((3,len(src)),dtype='i2')
    keymat=[];distmat=[]
    max_inner=0
    for a in range(0,len(src),1920):
        end=min(a+1920,len(src))
        ids=src[a:end];num=group[ids]
        q=np.repeat(np.arange(a,end),num)
        sub=np.arange(len(q))-np.repeat(np.cumsum(num)-num,num)
        targ=other[ini[src[q]]+sub]
        d=ci.norm(ci.distance(p[q],targ,P,Q,T,Ndir,R,L))
        labels=owner[targ]
        ok=(d<=100.0000001)
        d=d[ok];labels=labels[ok];q=q[ok]
        code=q*1024+labels-1
        sort=np.argsort(code,kind='stable')
        first=np.r_[0,np.flatnonzero(np.diff(code[sort]))+1] if len(sort) else np.empty(0,int)
        if len(sort)==0:continue
        norm=np.minimum.reduceat(d[sort],first)
        unique=code[sort[first]];wx=unique//1024
        for k,h in enumerate((60,75,100)):
            included=norm<=h+1.e-7
            degree[k,a:end]=np.bincount(wx[included]-a,minlength=end-a)
        keymat.append(unique);distmat.append(norm)
        max_inner=max(max_inner,len(q))
    keys=np.concatenate(keymat);dist=np.concatenate(distmat)
    locations=keys//1024;receiver=keys%1024+1
    assert np.all(receiver!=owner[src[locations]])
    assert np.all(degree[0]<=degree[1]) and np.all(degree[1]<=degree[2])
    starts=np.searchsorted(locations,np.arange(len(src)+1))
    out=[];evidence=[]
    for k,h in enumerate((60,75,100)):
        m=degree[k];which=owner[src]
        maxima=np.zeros(1025,dtype=int);np.maximum.at(maxima,which,m)
        best=int(m.max());winners=np.where(m==best)[0]
        sel=sorted(np.flatnonzero(m>=2),key=lambda t:(-int(m[t]),float(max(dist[starts[t]:starts[t+1]][dist[starts[t]:starts[t+1]]<=h+1e-7]))))
        route_seen=set()
        for t in sel:
            guide=int(which[t])
            if guide in route_seen:continue
            route_seen.add(guide)
            records=[]
            for n in range(starts[t],starts[t+1]):
                if dist[n]>h+1e-7:continue
                records.append((float(dist[n]),int(receiver[n])))
            assert len(records)==m[t]
            rd=sorted(records)
            evidence.append(dict(board=tag,screen_um=h,central_guide=guide,different_neighbours=int(m[t]),
              station_mm=station[t],source_kind=A['arc_kind'][src[t]],source_part=int(A['arc_mm'][src[t],1]),
              witness_xyz_mm=(p[t]/1000).tolist(),receiver_ids=[r for d,r in rd],gap_um=[d for d,r in rd],
              registered_crossing_present=bool(any(G['crossing_count'][guide-1,r-1]>0 for d,r in rd))))
        counts=Counter(int(v) for v in maxima[1:])
        out.append(dict(board=tag,screen_um=h,observed_max_neighbours=best,n_sampled_witnesses=len(m),
               n_witnesses_ge2=int((m>=2).sum()),n_central_routes_ge2=int((maxima>=2).sum()),
               n_central_routes_ge3=int((maxima>=3).sum()),example_guide=int(which[winners[0]]),
               per_route_max_hist=counts,global_max_certified=False))
    np.savez_compressed('simultaneous.npz',source_guide=owner[src],arc_index=src,contact_row=index%len(i),
       reference_xyz_mm=p/1000,station_mm=station,degree_60_75_100=degree,
       pointer=starts,receiver=receiver,gap_um=dist)
    cwrite('simultaneous.csv',out);cwrite('examples.csv',evidence)
    return dict(n_stations=len(src),max_seen_neighbours_by_screen=[x['observed_max_neighbours'] for x in out],
         measured='nearest analytic receiving point at each reconstructed source witness, union by receiver ID',
         global_max_certified=False)
def straight(tag,src):
    """Find every positive-length overlap where at least three straight guides run parallel."""
    pieces=defaultdict(list);data=cread(src);marks=[];maxlens=Counter()
    for r in data:
        i,j=int(r['i']),int(r['j'])
        L=float(r['length_mm']);x=float(r['source_s0_mm']);a=float(r['receiver_s0_mm']);b=float(r['receiver_s1_mm'])
        sg=int(r['sense']);dx=float(r['dx_um']);dy=float(r['dy_um'])
        assert abs(abs(b-a)-L)<1e-6
        pieces[i].append((x,x+L,j,sg,dx,dy))
        pieces[j].append((min(a,b),max(a,b),i,sg,-sg*dx,-dy))
    for guide,edges in pieces.items():
        knots=sorted({x for r in edges for x in r[:2]})
        for a,b in zip(knots,knots[1:]):
            if b-a<1.e-7:continue
            point=(a+b)/2.
            nbr={u:(sg,x,y) for x0,x1,u,sg,x,y in edges if x0<point<x1}
            if len(nbr)<2:continue
            aligned=sum(v[0]==1 for v in nbr.values())
            maxlens['all']=max(maxlens['all'],b-a)
            if aligned>=2:maxlens['co']=max(maxlens['co'],b-a)
            marks.append(dict(board=tag,guide=guide,start_mm=a,stop_mm=b,length_mm=b-a,
                        neighbours=len(nbr),co_neighbours=aligned,counter_neighbours=len(nbr)-aligned,
                        receiver_ids=list(nbr),sense_dx_dy_um=[v for v in nbr.values()]))
    cwrite('parallel_clusters.csv',sorted(marks,key=lambda r:-r['length_mm']),
         ['board','guide','start_mm','stop_mm','length_mm','neighbours','co_neighbours','counter_neighbours','receiver_ids','sense_dx_dy_um'])
    return dict(n_parallel_windows=len(marks),longest_three_parallel_mm=maxlens['all'],
           longest_three_co_mm=maxlens['co'],max_parallel_neighbours=max([0]+[r['neighbours'] for r in marks]))
def run(tag):
    base=JOB/('geo_'+tag)
    rules,proc=read_rules()
    files=[Path(__file__),HERE/'history_xt.py',HERE/'board_base.py',Path(ci.__file__),rules,
       base/'contacts.npz',base/'geometry.npz',base/'parallel.csv']
    H=proc['plane_heights_mm'];arr=sorted(H.items(),key=lambda r:r[1])
    cwrite('layers.csv',[dict(rank=k+1,logical_id=i,z_mm=z) for k,(i,z) in enumerate(arr)])
    planes=np.array([x[1] for x in arr])
    assert np.max(abs(np.diff(planes)-.05))<1.e-7
    A=table(base/'contacts.npz');G=table(base/'geometry.npz')
    report=classify(tag,A,G,planes)
    print(tag,report,flush=True)
    sim=witness(tag,A,G)
    straight_report=straight(tag,base/'parallel.csv')
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,**report,**sim,**straight_report,absolute_power=False))
if __name__=='__main__':run(sys.argv[1])
