"""Full-geometry engineering stress test, *not* full physical crosstalk.
A locally straight surrogate is assigned even to opposed/oblique contacts.
In particular no momentum-mismatch suppression is allowed. Keep it separate
from measurements and from the incident-field, parallel-only calculation.
"""
from modal_xt import Green,WORK
from neighbours import *
from scipy.special import k0
import bisect,itertools
OUT=WORK/'exposure'
BINS=np.unique(np.round(np.r_[49.95,50.,np.arange(50.1,55.,.1),np.arange(55,70,.25),
                                      np.arange(70,106,.5),np.arange(106.,131.)],6))
FRACS=(0.,.001,.01,.1,1.)
def run_bins(e,count=180,edges=BINS,sector=False,error=(0.,0.)):
    """Enclose every K0 evaluation by angular intervals and radial shells.
    The directed displacement is r*u. For each kernel centre w, its distance
    to r*u increases with r>=49.95>||w||. Bound u.w within an angular bin.
    Return envelopes for this discrete convolution, not a Maxwell bound.
    """
    x=e.X.ravel();y=e.Y.ravel();p=np.hypot(x,y)
    assert max(p)<edges[0]
    rad=math.pi/count
    t=(np.arange(count//8)+.5)*2*rad if sector else np.arange(count)*2*rad
    a=np.cos(t)[:,None]*x+np.sin(t)[:,None]*y
    b=abs(np.cos(t)[:,None]*y-np.sin(t)[:,None]*x)
    upper=np.where(a>=p*math.cos(rad),p,a*math.cos(rad)+b*math.sin(rad))+1.e-12
    lower=np.where(-a>=p*math.cos(rad),-p,a*math.cos(rad)-b*math.sin(rad))-1.e-12
    assert np.all(upper>=lower)
    def norm3(B):
        d,l,f=B.T
        return (np.abs(d+f)+np.hypot(d-f,2*l))*.5
    W=e.auto.reshape(4,-1)
    signs=list(itertools.product((-1.,1.),repeat=3))
    raw=[]
    for i,r in enumerate(edges):
        q=edges[i+1] if i+1<len(edges) else None
        low_dist=np.sqrt(r*r-2*r*upper+p*p)
        high_dist=np.sqrt(q*q-2*q*lower+p*p) if q is not None else None
        A=k0(e.gamma[0]*low_dist)@np.abs(W[0])
        hi=k0(e.gamma[1]*low_dist)
        lo=k0(e.gamma[1]*high_dist) if high_dist is not None else np.zeros_like(hi)
        assert np.all(hi>=lo) and np.min(A)>0
        C=.5*(hi+lo)@W[1:].T
        R=.5*(hi-lo)@np.abs(W[1:]).T
        # The spectral norm is convex. Test every vertex of this interval
        # box, which also encloses dependence among the three entries.
        B=np.max([norm3(C+R*v) for v in signs],axis=0)
        if sector:
            assert count%8==0
            A+=error[0]*k0(e.gamma[0]*(r-max(p)))
            B+=error[1]*k0(e.gamma[1]*(r-max(p)))
        assert B.min()>0
        raw.append(dict(lower_um=float(r),upper_um=q,bin_count=count,
              fund_shell_per_um=max(A)*(1+1.e-11),odd_shell_per_um=max(B)*(1+1.e-11),
              fund_bin_centre_deg=t[np.argmax(A)]*180/math.pi,odd_bin_centre_deg=t[np.argmax(B)]*180/math.pi))
        if i%20==0:print(utc(),i,len(edges),round(r,3),flush=True)
    for i,z in enumerate(raw):
        for a in ('fund','odd'):
            z[a+'_per_um']=max(t[a+'_shell_per_um'] for t in raw[i:])
    return raw
def coefficient():
    OUT.mkdir(exist_ok=True,parents=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    e=Green(.25,49.)
    c=run_bins(e)
    small=run_bins(e,45)
    j=cread(WORK/'green_checks.csv')
    for r in j:
        if float(r['grid_um'])!=.25 or float(r['half_um'])!=49.:continue
        s=float(r['dy_um'])
        a=e.evaluate(0.,s)
        assert all(abs(a[k]/float(r[k])-1)<1.e-6 for k in ('k0_um_inv','kmax_odd_um_inv'))
    checks=[]
    rng=np.random.default_rng(345687)
    for i,y in enumerate(c):
        for typ in ['fund','odd']:
            y[typ+'_coarse_per_um']=small[i][typ+'_per_um']
        d=y['lower_um']
        probes=[(d,z) for z in (0,15,30,45,64,90,140,177,225,340)]
        probes.extend((rng.uniform(d,y['upper_um'] or 140.),rng.uniform(-180,180)) for _ in range(6))
        for r,z in probes:
            xx,yy=r*np.cos(np.deg2rad(z)),r*np.sin(np.deg2rad(z))
            v=e.evaluate(xx,yy)
            obs=dict(lower_um=d,separation_um=r,azimuth_deg=z)
            for typ,key in [('fund','k0_um_inv'),('odd','kmax_odd_um_inv')]:
                assert 0<v[key]<=y[typ+'_shell_per_um']<=y[typ+'_per_um']
                obs[typ+'_per_um']=v[key];obs[typ+'_ratio']=v[key]/y[typ+'_per_um']
            checks.append(obs)
    cwrite(OUT/'shells.csv',c);cwrite(OUT/'checks.csv',checks)
    np.savez_compressed(OUT/'kernel.npz',auto=e.auto,gamma=e.gamma,beta=e.beta,X=e.X,Y=e.Y)
    print(len(checks),'max fraction',max(r['odd_ratio'] for r in checks),'50 um',c[1],flush=True)
    return c
if __name__=='__main__' and '--kernels' in sys.argv:coefficient()


def compact(tag):
    f=BOARDS[tag] if tag in BOARDS else ROOT/'11_loss_aware_milp'/tag/'routes_ramp.json'
    rr=routes(f)
    lengths=np.array([sum(map(part_length,r['parts']))*1000 for r in rr])
    assert len(lengths)==1024 and lengths.min()>0
    path=S/'pairs'/tag/'events.csv.gz'
    def grab():
        with gzip.open(path,'rt',encoding='utf8') as stream:
            for v in csv.DictReader(stream):
                yield tuple(float(v[k]) for k in ('i','j','lo_um','source_i_extent_mm','source_j_extent_mm','directed_angle_deg','overlap_mm'))
    ev=np.array(list(grab()))
    i,j,d,a,b,theta,over=ev.T
    assert np.all(i<j) and i.min()>=1 and j.max()<=1024 and d.min()>=BINS[0] and d.max()<100.001
    n=np.zeros((1024,1024),dtype=np.int16)
    np.add.at(n,(i.astype(int)-1,j.astype(int)-1),1)
    with np.load(X/(tag+'_crosstalk.npz')) as data:
        assert np.array_equal(n+n.T,data['near_piece_counts'])
        assert np.array_equal(n+n.T>0,data['near_100um'])
    assert np.min([a,b])>=0
    heading=np.where((theta<1.e-6)&(over>1.e-9),1,np.where((theta>180-1.e-6)&(over>1.e-9),-1,0))
    np.savez_compressed(OUT/(tag+'_intervals.npz'),source_1based=i.astype('u2'),receiver_1based=j.astype('u2'),
        lower_um=d,extent_i_um=a*1000,extent_j_um=b*1000,parallel_sense=heading.astype('i1'),length_um=lengths)
def apply(data,g,coarse=False):
    i=data['source_1based'].astype(int)-1;j=data['receiver_1based'].astype(int)-1
    length=data['length_um'];d=data['lower_um']
    x=np.r_[i,j];y=np.r_[j,i]
    z=np.r_[data['extent_i_um'],data['extent_j_um']]
    code=np.r_[data['parallel_sense'],data['parallel_sense']]
    lo=np.searchsorted(BINS,d,'right')-1
    assert lo.min()>=0 and np.max(abs(BINS-np.array([float(r['lower_um']) for r in g])))<1.e-8
    k=np.r_[lo,lo]
    tail=np.flatnonzero(BINS==100).item()
    bins=np.full((1024,1024),tail,dtype='i2');np.minimum.at(bins,(x,y),k)
    fields=[];evidence={}
    for label in ('fund','odd'):
        C=np.array([float(r[label+('_coarse' if coarse else '')+'_per_um']) for r in g])
        assert np.all(C>0) and np.max(np.diff(C))<=0
        part=z*C[k]
        # Upper sum; a single nearest-receiver interaction per source
        # station. Intersect with an independent all-length enclosure.
        upper=np.broadcast_to(length[:,None]*C[tail],bins.shape).copy()
        np.add.at(upper,(x,y),part)
        A=np.minimum(upper,length[:,None]*C[bins])
        np.fill_diagonal(A,np.nan)
        assert np.nanmax(A)<1 and np.nanmin(A)>0
        fields.append(A*A)
        evidence[label]=dict(tail=length*C[tail],weights=part)
    return fields,dict(x=x,y=y,code=code,**evidence)
def summarize(tag):
    with np.load(OUT/(tag+'_intervals.npz'),allow_pickle=False) as f:
        data={k:f[k] for k in f.files}
    g=cread(OUT/'shells.csv')
    (F,O),metadata=apply(data,g)
    (R,S0),_=apply(data,g,True)
    with np.load(WORK/(tag+'_parallel.npz'),allow_pickle=False) as p:
        m=p['mask']
        for v,q in [(F,p['fund_power']),(O,p['odd_worst_axis_power'])]:
            assert np.all(q[m]<=v[m]*(1+1.e-8)),(tag,np.max(q[m]/v[m]))
    mask=~np.eye(1024,dtype=bool)
    assert np.array_equal(mask,np.isfinite(F)) and np.array_equal(mask,np.isfinite(O))
    np.savez_compressed(OUT/(tag+'_stress.npz'),fund_power=F,odd_power=O,scenario_mask=mask)
    out=[];rank=[];pairs=[]
    for f in FRACS:
        C=(1-f)*F+f*O;P=(1-f)*R+f*S0
        inbound=np.nansum(C,axis=0);coarse=np.nansum(P,axis=0)
        k=np.nanargmax(C)
        i,j=np.unravel_index(k,C.shape);q=int(np.argmax(inbound))
        src=np.nanargmax(C,axis=0)
        rec=dict(board=tag,fraction=f,source=int(i)+1,receiver=int(j)+1,max_pair_db=db(C[i,j]),max_inbound_db=db(inbound[q]),
          victim=q+1,largest_contributor=int(src[q])+1,p95_inbound_db=db(np.quantile(inbound,.95)),
          median_inbound_db=db(np.median(inbound)),coarse_inbound_max_db=db(max(coarse)),max_angular_change_db=max(abs(10*np.log10(inbound/coarse))),
          pair_mask_count=int(mask.sum()),port_resolved=False)
        out.append(rec)
        if f!=.01:continue
        print(tag,rec,flush=True)
        for b,a in enumerate(src):
            rank.append(dict(board=tag,receiver=b+1,max_source=int(a)+1,max_pair_db=db(C[a,b]),inbound_db=db(inbound[b]),
                    power_share=C[a,b]/inbound[b],coarse_inbound_db=db(coarse[b]),pure_fund_inbound_db=db(np.nansum(F[:,b])),
                    pure_odd_inbound_db=db(np.nansum(O[:,b]))))
        watches=[(637,75),(637,452),(741,713),(396,393),(178,391),(323,197),(367,196)]
        watched=[(u-1,v-1) for a,b in watches for u,v in [(a,b),(b,a)]]
        watched.extend((r-1,int(np.nanargmax(C[r-1]))) for r in (637,741,139))
        top=[np.unravel_index(t,C.shape) for t in np.argsort(np.where(mask,-C,np.inf).ravel())[:20]]
        for a,b in dict.fromkeys(top+watched):
            sub=(metadata['x']==a)&(metadata['y']==b)
            c=metadata['code'][sub];u=metadata['odd']['weights'][sub]
            parts=np.array([metadata['odd']['tail'][a],u[c==1].sum(),u[c==-1].sum(),u[c==0].sum()])
            pairs.append(dict(board=tag,source=int(a)+1,receiver=int(b)+1,events=int(sub.sum()),
                power_db=db(C[a,b]),fund_db=db(F[a,b]),odd_db=db(O[a,b]),uncapped_odd_amp=sum(parts),
                fraction_tail=parts[0]/sum(parts),fraction_forward=parts[1]/sum(parts),fraction_reverse=parts[2]/sum(parts),
                fraction_other=parts[3]/sum(parts),length_cap_active=math.sqrt(O[a,b])<sum(parts)*(1-1.e-10)))
    cwrite(OUT/(tag+'_inbound.csv'),rank)
    cwrite(OUT/(tag+'_pairs.csv'),pairs)
    cwrite(OUT/(tag+'_summary.csv'),out)
    return out
if __name__=='__main__' and '--kernels' not in sys.argv:
    for name in [x for x in sys.argv[1:] if not x.startswith('--')] or ['Z1778','Z2177']:
        if '--replay' not in sys.argv:compact(name)
        summarize(name)
    cwrite(OUT/'comparisons.csv',[r for p in sorted(OUT.glob('*_summary.csv')) for r in cread(p)])

