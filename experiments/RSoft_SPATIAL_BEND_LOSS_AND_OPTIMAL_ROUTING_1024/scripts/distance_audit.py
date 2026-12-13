"""Independent, analytic finite-library geometry cross-check. Uses only the
source JSON, selection indices, frozen path hashes and the geometric proof.
Does not import any historical geometry, optimization or optics implementation.

Two independent obligations: every forbidden pair has an interior conflict
witness on the original curves; every pair used together by any published
solution clears the geometric thresholds. Checks use double precision with an
explicit tolerance. This is a numerical cross-check, not exact real arithmetic.
"""
from pathlib import Path
import math,json,csv,gzip,hashlib,sys
from collections import Counter
import numpy as np
import shapely
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT.parent/'ZERO_CROSSING_1024'
PROOF=SRC/'result/proof.json'
PINS=SRC/'support/zero_crossing_1024/result/routes_l3d.json'
OPT=ROOT/'11_loss_aware_milp'
A=ROOT/'evidence/audit'
TOL=2e-9 # mm. clearance cross-check only. 2e-6 micrometres
SAFETY=1e-9 # strict debiting of conflict measurements
BASIC='2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624'
def read(p):
    return json.loads(p.read_bytes().decode('utf-8-sig'))
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def digest(r):
    return hashlib.sha256(json.dumps(r,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write_csv(p,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def dot(x,y):return np.einsum('ij,ij->i',x,y)
def norm(x):return np.sqrt(dot(x,x))
def col(x):return x[:,None]
def normalized(x):return x/col(norm(x))
def pieces(r):
    """Original indivisible curves. No chord subdivision or piece IDs from the master."""
    for part in r['parts']:
        typ=part['kind']
        if typ=='flat':
            z=part['z_mm']
            for b in part['primitives']:
                arc=b['kind']=='arc'
                assert arc or b['kind']=='line'
                yield (*b['p0'],z),(*b['p1'],z),(*b['center'],z) if arc else (0.,)*3,b.get('radius',0),abs(b.get('sweep',0)),True
        elif typ=='transition':
            v=(*part['start'],part['z0']);w=(*part['end'],part['z1'])
            radius=part['radius_mm']
            dz=math.copysign(radius,w[2]-v[2])
            centre=tuple((x+y)/2 for x,y in zip(v,w))
            ang=2*math.asin(math.dist(v,w)/(4*radius))
            yield v,centre,(*v[:2],v[2]+dz),radius,ang,False
            yield centre,w,(*w[:2],w[2]-dz),radius,ang,False
        else:
            assert typ in ['long_ramp','skew_turn','through_ramp']
            for b in part['pieces']:
                v,w=b['start'],b['end'];curve='center' in b
                assert curve==('radius_mm' in b and 'sweep_rad' in b)
                yield v,w,b.get('center',(0.,)*3),b.get('radius_mm',0),b.get('sweep_rad',0),abs(v[2]-w[2])<1e-10 and (not curve or b['kind']=='planar_arc')
def port(r,source):
    end=r['parts'][0 if source else -1]
    assert end['kind']=='flat'
    q=end['primitives'][0 if source else -1]
    assert q['kind']=='line'
    return (*q['p0' if source else 'p1'],end['z_mm']),(*(np.subtract(q['p1'],q['p0'])),0)
def catalogue():
    meta=read(PROOF)
    assert sha(PROOF)=='ba07754ba90c74519099e794993b133b79b7699eeff2ad7a3fe468f30234cc38'
    assert sha(PINS)=='d9b7b2634fe4d697783477807e6700051a7ea502e49bb709c8330f3daf43bd5a'
    assert sha(SRC/'result/routes_ramp.json')==sha(OPT/'O0/routes_ramp.json')==BASIC==meta['board_sha256']
    assert len(meta['rounds'])==1 and len(meta['inputs'])==24
    paths={};source_refs=Counter()
    for item in meta['inputs']:
        p=PROOF.parent/item['directory']/item['file']
        assert sha(p)==item['board_sha256']
        rr=read(p)['routes']
        assert sorted(r['route_id'] for r in rr)==list(range(1,1025))
        for r in rr:
            code=digest(r)
            paths[code]=r;source_refs[code]+=1
    assert len(paths)==9427
    ref=sorted(read(PINS)['routes'],key=lambda r:r['route_id'])
    assert len({r[k] for r in ref for k in ['source_endpoint','target_endpoint']})==2048
    ident='route_id plane source_endpoint target_endpoint source_side target_side source_row target_row relation manual_group start_z_mm end_z_mm'.split()
    records=table(OPT/'candidate_costs.csv')
    codes=[];sizes=[];nets=[];steps=[];expected=[];curves=[];index=[]
    for net,variants in enumerate(meta['domains']):
        index.append([])
        for k,o in enumerate(variants):
            code=o['sha256'];r=paths[code];j=len(codes);row=records[j]
            assert len(o['sources'])==source_refs[code]
            assert all(r[t]==ref[net][t] for t in ident)
            assert int(row['index'])==j and int(row['route_id'])==r['route_id']==net+1 and int(row['variant'])==k and row['route_hash']==code
            index[-1].append(j)
            c=list(pieces(r));sizes.append(len(c));curves.extend(c)
            codes.append(code);nets.append(net);expected.append(float(row['length_mm']));steps.append(o['lifts'])
            assert sum(s['kind']!='flat' for s in r['parts'])==steps[-1]==int(row['lifts'])
    assert len(set(codes))==len(codes)==9427
    solutions={}
    for obj in sorted(OPT.glob('*/solution.json')):
        rec=read(obj);tag=obj.parent.name
        sel=rec['selected_indices']
        assert len(sel)==1024 and tag==rec['spec']['tag']
        if tag=='O0':assert sel==meta['selected_indices']
        choices=np.array([a[b] for a,b in zip(index,sel)])
        assert sum(steps[j] for j in choices)==rec['statistics']['lifts']
        src=obj.with_name('routes_ramp.json')
        if src.exists():assert [digest(r) for r in read(src)['routes']]==[codes[j] for j in choices]
        solutions[tag]=choices
    assert set(solutions)|{'R4'}==set(read(ROOT/'optimality_certificate.json')['groups']) and len(solutions)==73
    supplement=OPT/'robust32/R4/solution.json'
    sup=read(supplement)
    extra=np.array([row[k] for row,k in zip(index,sup['selected_indices'])])
    assert len(sup['selected_indices'])==len(extra)==1024 and sum(steps[j] for j in extra)==1778
    assert [digest(r) for r in read(supplement.parent/'routes_ramp.json')['routes']]==[codes[j] for j in extra]
    solutions['R4']=extra
    forbidden=np.array([(index[a][b],index[c][d]) for a,b,c,d,_,_ in meta['rounds'][0]['witnesses']],np.int32)
    assert len(set(map(tuple,forbidden)))==len(forbidden)==62871 and np.all(forbidden[:,0]<forbidden[:,1])
    return curves,np.array(sizes),np.array(nets),np.array(expected),np.array(steps),ref,solutions,forbidden
def maximum_projection(start,end,aa,bb,span,origin,finish):
    # The maximum of A cos(t) + B sin(t) in [start,end] occurs at an
    # endpoint or when t=atan2(B,A) modulo a full turn.
    t=np.arctan2(bb,aa)
    return np.where((span>0)&(start<=t)&(t<=end),
                    np.hypot(aa,bb),np.maximum(origin,finish))
def extrema(a,b,theta):
    # Stationary points measured relative to the initial position.
    t=np.arctan2(b,a)
    return np.where((0<t)&(t<theta),np.hypot(a,b)-a,0.)
class Curves:
    def __init__(s,items,sizes,nets,expected,steps,ref):
        s.p,s.q,ctr,r,theta,horiz=map(np.asarray,zip(*items))
        arc=r>0;line=~arc
        d=s.q-s.p
        a=s.p-ctr
        a[line]=0.
        h=np.cross(a,d);b=np.zeros_like(a)
        b[arc]=np.cross(normalized(h[arc]),a[arc])
        # The sweep inferred from the endpoints fixes the orientation. No
        # projection, segment splitting, or planarisation of the physical arcs.
        ang=2*np.arcsin(norm(d[arc])/(2*r[arc]))
        assert np.all(theta[line]==0) and np.min(theta[arc])>0 and theta.max()<math.pi
        angle_error=float(abs(ang-theta[arc]).max())
        circle_err=max(float(abs(norm(x[arc]-ctr[arc])-r[arc]).max()) for x in (s.p,s.q))
        assert angle_error<1e-8 and circle_err<1e-8 and min(r[arc])>=15-1e-8,(angle_error,circle_err)
        s.theta=theta;s.a=a;s.b=b;s.arc=arc;s.horiz=horiz;s.r=r
        s.sizes=sizes;s.route=nets;s.steps=steps
        s.fst=np.cumsum(sizes)-sizes;s.last=s.fst+sizes-1;s.n=len(sizes)
        s.owner=np.repeat(np.arange(s.n),sizes)
        s.ds=np.where(arc,r*theta,norm(d))
        s.length=np.add.reduceat(s.ds,s.fst)
        err=float(abs(s.length-expected).max())
        assert err<1e-6
        arct=col(theta)
        continuous=s.p+col(-2*np.sin(.5*theta)**2)*a+np.sin(arct)*b
        miss=float(norm(continuous[arc]-s.q[arc]).max())
        assert miss<TOL*.25,miss
        t0=normalized(np.where(col(arc),b,d))
        t1=normalized(np.where(col(arc),np.cos(arct)*b-np.sin(arct)*a,d))
        heads=np.ones(len(r),bool);heads[s.fst]=False
        i=np.flatnonzero(heads)
        pos=float(norm(s.p[i]-s.q[i-1]).max())
        tan=float(norm(t0[i]-t1[i-1]).max())
        pin_error=[]
        for source,pts,tanvec,idx in [(True,s.p,t0,s.fst),(False,s.q,t1,s.last)]:
            marks,vectors=map(np.asarray,zip(*(port(z,source) for z in ref)))
            pin_error += [float(norm(pts[idx]-marks[nets]).max()),float(norm(tanvec[idx]-normalized(vectors)[nets]).max())]
        assert max([pos,tan]+pin_error)<1e-7,(pos,tan,pin_error)
        # Bounding boxes of the true circles, including interior extrema.
        s.hi=np.maximum(np.maximum(s.p,s.q),s.p+extrema(a,b,arct))
        s.lo=np.minimum(np.minimum(s.p,s.q),s.p-extrema(-a,-b,arct))
        assert (s.hi<=[150.0000001,150.0000001,.6500001]).all() and (s.lo>=[-1.e-7,-1.e-7,-.3500001]).all()
        assert np.all(np.abs(s.hi[horiz,2]-s.lo[horiz,2])<1e-8)
        s.level=np.where(horiz,np.rint(s.p[:,2]*1000),-999).astype(int)
        assert set(s.level[horiz])==set(range(-325,626,50))
        assert max(abs(s.p[horiz,2]*1000-s.level[horiz]))<1e-5
        z=np.sign(d[:,2]);tilt=~horiz
        assert np.all(abs(d[tilt,2])>0.)
        assert (t0[tilt,2]*z[tilt]>=-1e-7).all() and (t1[tilt,2]*z[tilt]>=-1e-7).all()
        start=tilt&(~heads|np.roll(horiz,1))
        assert np.array_equal(np.add.reduceat(start.astype(int),s.fst),steps)
        assert np.all(z[tilt&~start]==np.roll(z,1)[tilt&~start])
        assert np.max(np.add.reduceat(np.where(tilt,abs(d[:,2]),0.),np.flatnonzero(start)))<.4500001
        s.stats=dict(raw_curves=len(items),arcs=int(arc.sum()),minimum_radius_mm=float(min(r[arc])),largest_sweep_rad=float(theta.max()),
           maximum_endpoint_fit_error_mm=miss,maximum_circle_error_mm=circle_err,largest_sweep_error_rad=angle_error,route_length_error_mm=err,
           maximum_joint_error_mm=pos,maximum_joint_tangent_error=tan,maximum_port_position_error_mm=max(pin_error[::2]),maximum_port_tangent_error=max(pin_error[1::2]))
        print('independent circle reconstruction',s.stats,flush=True)

    def value(s,i,t):
        # Stable parameter form, t in [0,1] of the actual line or minor arc.
        x=col(s.theta[i]*t)
        return s.p[i]+np.where(col(s.arc[i]),np.sin(x)*s.b[i]-2*np.sin(x*.5)**2*s.a[i],col(t)*(s.q[i]-s.p[i]))
    def support(s,i,left,right,direction,x,y):
        # Return maximum in this direction relative to the curve start.
        sa=dot(s.a[i],direction);sb=dot(s.b[i],direction)
        theta=s.theta[i]
        origin=dot(x-s.p[i],direction)+sa
        final=dot(y-s.p[i],direction)+sa
        return maximum_projection(theta*left,theta*right,sa,sb,theta,origin,final)-sa
    def cull(s,u,v):
        # A coplanar threshold applies only to two horizontal primitives on the same level.
        one=s.owner[u]==s.owner[v]
        plane=s.horiz[u]&s.horiz[v]&(s.level[u]==s.level[v])
        limits=np.where(one,.00001,np.where(plane,.08,.05))
        gap=np.maximum(s.lo[u]-s.hi[v],s.lo[v]-s.hi[u])
        lb=norm(np.maximum(gap,0.))
        return limits,(lb<limits-TOL)
    def witness_queries(s,bad):
        # Search the full Cartesian product of original pieces per forbidden
        # route pair. No dependence on the historical witness piece numbers.
        for base in range(0,len(bad),1800):
            a,b=bad[base:base+1800].T
            size=s.sizes[a]*s.sizes[b];row=np.repeat(np.arange(len(size)),size)
            k=np.arange(len(row))-np.repeat(size.cumsum()-size,size)
            u=s.fst[a[row]]+k//s.sizes[b[row]];v=s.fst[b[row]]+k%s.sizes[b[row]]
            limit,keep=s.cull(u,v)
            yield u[keep],v[keep],limit[keep],row[keep]+base
    def joint_queries(s,solutions):
        # Spatial search on the union of paths, then intersect board membership.
        chosen=np.stack(list(solutions.values()))
        keys=np.unique(chosen.ravel())
        reverse=np.full(s.n,-1);reverse[keys]=np.arange(len(keys))
        together=np.zeros((len(keys),len(keys)),bool)
        for ids in reverse[chosen]:together[ids[:,None],ids[None,:]]=True
        s.unique_used=len(keys)
        s.coexisting=int(np.triu(together,1).sum())
        active=np.flatnonzero(reverse[s.owner]>=0)
        lo=s.lo[active];hi=s.hi[active]
        tree=shapely.STRtree(shapely.box(*lo[:,:2].T,*hi[:,:2].T))
        for first in range(0,len(active),512):
            block=slice(first,first+512)
            i,j=tree.query(shapely.box(*(lo[block,:2]-.08000001).T,*(hi[block,:2]+.08000001).T))
            i+=first
            u=active[i];v=active[j]
            a=s.owner[u];b=s.owner[v]
            keep=(u<v)&((a!=b)|(v>u+1))&together[reverse[a],reverse[b]]
            u=u[keep];v=v[keep]
            limit,keep=s.cull(u,v)
            yield u[keep],v[keep],limit[keep]
def axis(p,q,a,b):
    # Test both endpoint-to-line projections and the unconstrained stationary
    # point of two lines. Only proposes a direction: even a suboptimal one
    # yields a valid lower bound through analytic support.
    u=q-p;v=b-a;w=a-p
    uu=dot(u,u);vv=dot(v,v);uv=dot(u,v);uw=dot(u,w);vw=dot(v,w)
    assert (uu>0).all() and (vv>0).all()
    cross=np.cross(u,v);den=dot(cross,cross)
    inv=1/np.where(den<=0,1.,den)
    x=np.clip(dot(np.cross(w,v),cross)*inv,0.,1.)
    y=np.clip(dot(np.cross(w,u),cross)*inv,0.,1.)
    delta=w+col(y)*v-col(x)*u
    d=dot(delta,delta)
    for i,j in [(np.zeros_like(x),-vw/vv),(np.ones_like(x),(uv-vw)/vv),(uw/uu,np.zeros_like(y)),((uw+uv)/uu,np.ones_like(y))]:
        i=np.clip(i,0,1);j=np.clip(j,0,1)
        r=w+col(j)*v-col(i)*u;z=dot(r,r);accept=z<d
        x[accept]=i[accept];y[accept]=j[accept];delta[accept]=r[accept];d[accept]=z[accept]
    n=delta/col(np.sqrt(np.where(d==0,1.,d)))
    return x,y,n
def test(s,i,j,lim,edge=None,store=None):
    zero=np.zeros(len(i));one=np.ones(len(i));l,r,h,k=zero.copy(),one.copy(),zero.copy(),one.copy()
    ninit=len(i);calls=0;depth=0
    # For upper solutions require a lower separation bound everywhere.
    # For forbidden pairs require ONE actual point-to-point witness below the bound.
    while len(i):
        calls+=len(i)
        assert depth<58 and len(i)<2_000_000,('unresolved',len(i),i[:5],j[:5])
        a=s.value(i,l);b=s.value(i,r);c=s.value(j,h);d=s.value(j,k)
        x,y,n=axis(a,b,c,d)
        u=l+x*(r-l);v=h+y*(k-h)
        true=norm(s.value(i,u)-s.value(j,v))
        # Projection of B-A onto n. Unlike a chord tube, this uses every
        # interior stationary point of the actual arc in that direction.
        gap=dot(s.p[j]-s.p[i],n)-s.support(i,l,r,n,a,b)-s.support(j,h,k,-n,c,d)
        assert (gap-true<3.e-10).all()
        if edge is None:
            if (true<lim-TOL).any():
                z=np.argmin(true-lim)
                raise ValueError(('intersection',s.owner[i[z]],s.owner[j[z]],i[z],j[z],u[z],v[z],true[z],lim[z]))
            keep=gap<lim-TOL
        else:
            found=true<lim-SAFETY
            if found.any():
                take=np.flatnonzero(found)
                # Keep an actual point pair for each edge, including local IDs.
                # Deterministic order, retain the largest penetration at this level.
                order=np.lexsort((true[take]-lim[take],edge[take]))
                t=take[order]
                sel=t[np.r_[True,edge[t[1:]]!=edge[t[:-1]]]]
                a0=i[sel];b0=j[sel]
                store[edge[sel]]=np.stack([a0-s.fst[s.owner[a0]],b0-s.fst[s.owner[b0]],u[sel],v[sel],true[sel],lim[sel]],axis=1)
            keep=np.isnan(store[edge,0])&(gap<lim-SAFETY)
        if not keep.any():break
        pos=np.flatnonzero(keep)
        assert ((s.arc[i[pos]]|s.arc[j[pos]])).all()
        w=s.r[i[pos]]*((r[pos]-l[pos])*s.theta[i[pos]])**2
        z=s.r[j[pos]]*((k[pos]-h[pos])*s.theta[j[pos]])**2
        first=w>=z
        # Bisect the arc of larger curvature times squared length.
        split0=.5*(l[pos]+r[pos]);split1=.5*(h[pos]+k[pos])
        if edge is not None:edge=np.tile(edge[pos],2)
        i,j,lim,l,r,h,k=[np.tile(a[pos],2) for a in (i,j,lim,l,r,h,k)]
        m=len(pos)
        r[:m][first]=split0[first];l[m:][first]=split0[first]
        k[:m][~first]=split1[~first];h[m:][~first]=split1[~first]
        depth+=1
    return ninit,calls,depth
def counts(rows):
    return dict(active_curve_pairs=sum(i for i,n,d in rows),interval_tests=sum(n for i,n,d in rows),maximum_depth=max(d for i,n,d in rows))
def strengthen(s,bad,store):
    # Improve shallow initial witnesses where possible. For each still
    # ambiguous pair, repeat the complete search with a reduced distance.
    trials={}
    for margin in [.1,.01,.001,.0001,.00001,.000001]:
        target=margin*.001
        recheck=np.flatnonzero(store[:,5]-store[:,4]<target+SAFETY)
        tmp=np.full((len(recheck),6),np.nan)
        for u,v,lim,idx in s.witness_queries(bad[recheck]):
            test(s,u,v,lim-target,idx,tmp)
        found=np.flatnonzero(np.isfinite(tmp[:,0]))
        tmp[found,5]=np.where(tmp[found,5]>.065,.08,.05)
        store[recheck[found]]=tmp[found]
        trials[str(margin)]=dict(needing_check=len(recheck),improved=len(found),
                                  witnessed_at_margin=len(bad)-len(recheck)+len(found))
    return trials
def recorded(s,bad,f):
    # Parse the saved witnesses, check the ordered option pairs and evaluate
    # their actual positions. A second search is done independently below.
    raw=np.loadtxt(f,delimiter=',',skiprows=1)
    assert raw.shape==(len(bad),8) and np.isfinite(raw).all()
    assert np.array_equal(raw[:,:2],bad)
    assert np.equal(raw[:,2:4],np.rint(raw[:,2:4])).all()
    return raw[:,2:].copy()
def witness_check(s,bad,store):
    a,b=bad.T;i=s.fst[a]+store[:,0].astype(int);j=s.fst[b]+store[:,1].astype(int)
    assert (s.owner[i]==a).all() and (s.owner[j]==b).all()
    assert (store[:,2:4]>=0).all() and (store[:,2:4]<=1).all()
    true=norm(s.value(i,store[:,2])-s.value(j,store[:,3]))
    assert (abs(true-store[:,4])<1.e-12).all()
    required,_=s.cull(i,j)
    assert (required==store[:,5]).all() and (true<required-SAFETY).all()
    return true,required
def conflicts(s,bad,save=False):
    store=np.full((len(bad),6),np.nan)
    totals=[test(s,u,v,lim,e,store) for u,v,lim,e in s.witness_queries(bad)]
    left=np.flatnonzero(~np.isfinite(store[:,0]))
    assert not len(left),(len(left),left[:10],bad[left[:10]])
    trials=strengthen(s,bad,store)
    true,required=witness_check(s,bad,store)
    f=A/'geometric_edges.csv.gz'
    if save:
        with f.open('wb') as out,gzip.GzipFile(filename='',fileobj=out,mode='wb',mtime=0) as z:
            z.write(b'option_a,option_b,piece_a,piece_b,fraction_a,fraction_b,distance_mm,required_mm\n')
            for (x,y),(m,n,u,v,d,t) in zip(bad,store):
                z.write(f'{x},{y},{int(m)},{int(n)},{u},{v},{d},{t}\n'.encode())
    witness_check(s,bad,recorded(s,bad,f))
    return dict(**counts(totals),margin_trials_um=trials,confirmed=len(bad),at_80_um=int((required==.08).sum()),at_50_um=int((required==.05).sum()),
       minimum_shortfall_um=float(np.min(required-true)*1000),weakest_edge=[int(x) for x in bad[np.argmin(required-true)]])

def joint(s,solutions):
    tasks=[];mix=Counter()
    involved=set()
    for a,b,t in s.joint_queries(solutions):
        tasks.append(test(s,a,b,t))
        mix.update(t.tolist())
        involved.update(zip(s.owner[a].tolist(),s.owner[b].tolist()))
    return dict(**counts(tasks),by_required_mm={str(x):n for x,n in mix.items()},
        solution_count=len(solutions),different_options=s.unique_used,
        distinct_co_selected_option_pairs=s.coexisting,distinct_pairs_needing_projection_including_self=len(involved),
        route_pairs_per_board=1024*1023//2,unresolved=0,violations=0)
def run(save=False):
    if not __debug__:raise RuntimeError('Python assertions disabled')
    a=catalogue();s=Curves(*a[:6]);solutions,bad=a[6:]
    lower=conflicts(s,bad,save)
    print('independently confirmed forbidden option pairs',lower,flush=True)
    upper=joint(s,solutions)
    print('independently checked simultaneous curves',upper,flush=True)
    report=dict(baseline_sha256=BASIC,proof_sha256=sha(PROOF),pin_reference_sha256=sha(PINS),
        historical_boards=24,unique_options=9427,nets=1024,poses=2048,levels=20,
        geometry=s.stats,forbidden_pairs=lower,selected_boards=upper,
        tolerance_mm=TOL,witness_guard_mm=SAFETY,
        method='Full unsplit analytic curves, exact-form support extrema and interval bisection. Independent double precision cross-check, no field solver or MILP.',
        indexing='Options use candidate_costs.csv index. Pieces zero-based in original order. A transition gives two circles. Parameters are fractions of each primitive length.',
        source_files={p.relative_to(ROOT).as_posix():sha(p) for p in [Path(__file__).resolve(),OPT/'candidate_costs.csv',ROOT/'optimality_certificate.json',OPT/'robust32/R4/solution.json',A/'geometric_edges.csv.gz']})
    if save:
        (A/'distance_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf8',newline='\n')
    else:
        expected=read(A/'distance_validation.json')
        # STree ordering may differ on other systems. Only require equivalent
        # coverage and physically negligible numeric differences.
        for key in ['baseline_sha256','proof_sha256','pin_reference_sha256','unique_options','source_files']:
            assert expected[key]==report[key],key
        assert lower['confirmed']==expected['forbidden_pairs']['confirmed']
        assert upper['distinct_co_selected_option_pairs']==expected['selected_boards']['distinct_co_selected_option_pairs']
    return report
if __name__=='__main__':run('--record' in sys.argv)
