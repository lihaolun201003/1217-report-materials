"""Rebuild the 100 µm spatial index from actual analytic routes, including G4/V."""
from board_base import *
import time
from collections import Counter
import numpy as np
import gaps as g
from spatial import part_length
from certify import dot,sub,cross,add
R=.100
EPS=.000025

def scale(v,a):return tuple(y*a for y in v)
def unit(v):return scale(v,1./math.hypot(*v))
def pack(obj):
    a=obj.arc
    if a.center:
        r=a.radius
        tx=unit(cross(sub(a.p,a.center),sub(a.q,a.center)))
        start=unit(sub(a.p,a.center))
        t=unit(cross(tx,start))
        k=scale(start,-1./r)
        assert 0<a.angle<math.pi/2 and r>=15-1e-7
        L=r*a.angle
        assert math.dist(a.q,add(add(a.p,r*math.sin(a.angle),t),-2*r*math.sin(.5*a.angle)**2,start))<1e-7
    else:
        t=unit(sub(a.q,a.p))
        k=(0,0,0);L=math.dist(a.p,a.q)
    return [*obj.tag[:3],*a.p,*a.q,*t,*k,L]
def tangent(a,p):
    if not a.center:return unit(sub(a.q,a.p))
    n=unit(cross(sub(a.p,a.center),sub(a.q,a.center)))
    return unit(cross(n,sub(p,a.center)))
def parallel(a,b):
    if a.center or b.center:return 0.,0.,0.,0.
    u=unit(sub(a.q,a.p));v=unit(sub(b.q,b.p))
    if math.hypot(*cross(u,v))>1e-9:return 0.,0.,0.,0.
    L=math.dist(a.p,a.q);M=math.dist(b.p,b.q)
    sense=1 if dot(u,v)>0 else -1
    shift=dot(sub(b.p,a.p),u)
    l=max(0.,min(shift,shift+sense*M))
    h=min(L,max(shift,shift+sense*M))
    if h-l<1e-9:return 0.,0.,0.,0.
    return h-l,sense,l,(l-shift)*sense

def screen(tag):
    t0=time.perf_counter()
    files=[Path(__file__),HERE/'board_base.py',BOARDS[tag],Path(g.__file__),Path(g.ct.__file__),
           Path(g.g.__file__),Path(g.solve.__file__),SCRIPTS/'spatial.py']
    if tag=='Z1778':files.append(ALIAS)
    r=load(tag);idx=g.board_idx(r);items=idx.parts
    ar=np.array([pack(u) for u in items])
    owners=ar[:,0].astype(int)-1
    totals=np.bincount(owners,weights=ar[:,15])
    length=np.array([math.fsum(part_length(t) for t in v['parts']) for v in r])
    assert np.max(abs(totals-length))<1e-6
    offsets=np.zeros(len(items));progress=np.zeros(1024)
    for q,i in enumerate(owners):
        offsets[q]=progress[i];progress[i]+=ar[q,15]
    events=[];pars=[];stats=Counter()
    mm=np.full((1024,1024),np.nan);mx=mm.copy()
    counts=np.zeros((1024,1024),np.uint16)
    nearco=counts.copy();nearcounter=counts.copy()
    for off in range(0,len(items),256):
        box=idx.box[off:off+256]+[-R,-R,R,R]
        a,b=idx.tree.query(g.g.shapely.box(*box.T));a+=off
        keep=(idx.rid[a]<idx.rid[b]) & (np.maximum(idx.lo[a]-idx.hi[b],idx.lo[b]-idx.hi[a])<=200)
        for ix,jx in zip(a[keep].tolist(),b[keep].tolist()):
            stats['tested']+=1
            x,y=items[ix],items[jx];i,j=x.tag[0]-1,y.tag[0]-1
            result=g.bracket(x.arc,y.arc,R+g.GUARD,EPS)
            if not result:continue
            lo,hi,p,q=result
            lo*=1e3;hi*=1e3
            if lo>100.000002:continue
            assert hi>=lo and hi-lo<.02501
            if tag not in ('G4','variable_radius'):assert hi>=49.9999
            if not counts[i,j] or mm[i,j]>lo:mm[i,j]=mm[j,i]=lo
            if not counts[i,j] or mx[i,j]>hi:mx[i,j]=mx[j,i]=hi
            counts[i,j]+=1;counts[j,i]+=1
            u=tangent(x.arc,p);v=tangent(y.arc,q)
            angle=math.degrees(math.atan2(math.hypot(*cross(u,v)),dot(u,v)))
            L,sense,start,target=parallel(x.arc,y.arc)
            ki=r[i]['parts'][x.tag[1]]['kind'];kj=r[j]['parts'][y.tag[1]]['kind']
            if sense and hi<=100.00001 and min(angle,180-angle)<1e-6:
                mask=nearco if sense==1 else nearcounter
                mask[i,j]+=1;mask[j,i]+=1
                stats['co' if sense==1 else 'counter']+=1
                pa=add(x.arc.p,start,u);pb=add(y.arc.p,target,v)
                ex=unit(cross((0,0,1),u));ey=cross(u,ex)
                delta=scale(sub(pb,pa),1000.)
                assert abs(dot(delta,u))<1e-5 and abs(math.hypot(*delta)-hi)<.0001
                pars.append(dict(board=tag,i=i+1,j=j+1,part_i=x.tag[1],part_j=y.tag[1],primitive_i=x.tag[2],primitive_j=y.tag[2],
                    kind_i=ki,kind_j=kj,arc_i=ix,arc_j=jx,length_mm=L,sense=sense,gap_um=math.hypot(*delta),
                    dx_um=dot(delta,ex),dy_um=dot(delta,ey),source_s0_mm=offsets[ix]+start,
                    receiver_s0_mm=offsets[jx]+target,receiver_s1_mm=offsets[jx]+target+sense*L,
                    source_xyz_mm=pa,receiver_xyz_mm=pb,source_t=u,receiver_t=v,
                    phase_matched_scalar_eligible=bool(sense==1 and ki==kj=='flat' and abs(u[2])<1e-10 and lo>=49.95)))
            special=ki not in ('flat','transition') or kj not in ('flat','transition')
            planar=ki==kj=='flat'
            if special:stats['spatial_pair_pieces']+=1
            if planar and abs(p[2]-q[2])<1e-9:stats['coplanar_near']+=1
            if planar and abs(p[2]-q[2])>1e-9 and math.dist(p[:2],q[:2])<1e-7 and min(angle,180-angle)>1e-5:
                stats['projected_transverse_contacts']+=1
            events.append((ix,jx,lo,hi,angle,sense,L,*p,*q))
        if off%4096==0: print(tag,off,len(events),round(time.perf_counter()-t0,2),flush=True)
    e=np.asarray(events)
    a,b=e[:,:2].astype(int).T
    i,j=owners[a],owners[b]
    assert np.all(i<j)
    near=counts>0
    assert (near==np.isfinite(mm)).all() and (near==np.isfinite(mx)).all()
    assert not np.diag(near).any()
    old=OLDXT/(tag+'_crosstalk.npz');check={}
    if old.is_file():
        files.append(old)
        with np.load(old,allow_pickle=False) as z:
            check=dict(v3_near_mismatch=int(np.count_nonzero(near!=z['near_100um'])),
                v3_count_mismatch=int(np.count_nonzero(counts!=z['near_piece_counts'])),
                v3_gap_hi_max_difference_um=float(np.nanmax(abs(mx-z['gap_hi_um']))),
                v3_gap_lo_max_difference_um=float(np.nanmax(abs(mm-z['gap_lo_um']))),
                v3_coprop_mismatch=int(np.count_nonzero((nearco>0)!=z['parallel_coprop_partial_mask'])))
        print('historical cross-check',check,flush=True)
        assert not any(v>1e-6 for v in check.values()),check
    crossing=np.zeros((1024,1024),np.uint8)
    if tag in ('G4','variable_radius'):
        src=PROJ/'experiments/RSoft_FINAL/board_results/04_geometry_mapping'/(tag+'_events.csv')
        files.append(src);cx=cread(src)
        for rr in cx:
            x,y=int(rr['route_a'])-1,int(rr['route_b'])-1
            crossing[x,y]+=1;crossing[y,x]+=1
        assert len(cx)==(1283 if tag=='G4' else 1266)
        assert np.all((~(crossing>0))|near)
        check.update(crossing_events=len(cx),crossing_pairs=int((crossing>0).sum())//2,
            crossing_pair_missing=int(((crossing>0)&~near).sum()),crossing_largest_gap_hi_um=float(mx[crossing>0].max()),
            noncrossing_sub49_95_um=int(((crossing==0)&(mx<49.95)).sum()))
        print('published crossing checks',check,flush=True)
        assert check['crossing_largest_gap_hi_um']<.02501
    np.savez_compressed('contacts.npz',index=e[:,:2].astype(np.int32),arc_mm=ar,
        lower_um=e[:,2],upper_um=e[:,3],angle_deg=e[:,4],sense=e[:,5].astype(np.int8),overlap_mm=e[:,6],
        witness_a_mm=e[:,7:10],witness_b_mm=e[:,10:13],
        source_1based=(i+1).astype('u2'),receiver_1based=(j+1).astype('u2'),length_um=length*1000.,
        arc_offset_mm=offsets,arc_kind=np.array([r[w.tag[0]-1]['parts'][w.tag[1]]['kind'] for w in items],dtype='U16'))
    np.savez_compressed('geometry.npz',route_ids=np.arange(1,1025),near_100um=near,gap_lo_um=mm,gap_hi_um=mx,
        near_piece_counts=counts,coprop_count=nearco,counter_count=nearcounter,crossing_count=crossing)
    cwrite('parallel.csv',pars);cwrite('sources.csv',manifest(files))
    report=dict(board=tag,geometry_sha256=sha(BOARDS[tag]),directed=1024*1023,pieces=len(items),hits=len(events),
        near_directed=int(near.sum()),co_directed=int((nearco>0).sum()),counter_directed=int((nearcounter>0).sum()),
        longest_parallel_mm=float(max(v['length_mm'] for v in pars)),max_width_um=float((mx-mm)[near].max()),
        eligible_scalar_partial=sum(v['phase_matched_scalar_eligible'] for v in pars),
        min_gap_lo_um=float(mm[near].min()),min_gap_hi_um=float(mx[near].min()),
        elapsed_s=time.perf_counter()-t0,**stats,**check)
    jwrite('summary.json',report)
    print(report,flush=True)
if __name__=='__main__':screen(sys.argv[1])
