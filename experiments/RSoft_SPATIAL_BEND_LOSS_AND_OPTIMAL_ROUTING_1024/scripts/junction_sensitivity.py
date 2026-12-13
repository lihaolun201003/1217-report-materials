"""Local, curvature-resolved scalar sensitivity of the two through charges.
Primary arm in an orthogonal Frenet frame. Secondary arm reconstructed as
a circular tube (or line) in physical coordinates. This is NOT BeamPROP.
See event_trace for the frozen angle model. No nominal cost is altered here.
"""
from common import *
from planar import Config,Even
from event_trace import J,D,SCOPES,band
from functools import lru_cache
from collections import Counter,defaultdict
import psutil,argparse,traceback
OUT=D/'curvature_panel'
HOME=S/'junction4'
Q=S/'queues'/'junction4'
GEO=J/'geometry_inventory.csv'
GRIDS={'M':Config(.35,.5,28,9,lead=0.),'F':Config(.25,.25,28,9,lead=0.),
       'W':Config(.35,.5,35,11,lead=0.),'U':Config(.175,.175,28,9,lead=0.)}
def distance(s,x,ka,kb,th,gradient=False):
    # p=c_a(s)+x*N_a(s), ex across the core. Analytic k -> 0 limit.
    a=ka*s;ca=np.cos(a);sa=np.sin(a)
    u=s*np.sinc(a/np.pi)-x*sa;v=.5*ka*s*s*np.sinc(a/(2*np.pi))**2+x*ca
    nu,nv=-np.sin(th),np.cos(th)
    t=2*(nu*u+nv*v)-kb*(u*u+v*v)
    root=np.sqrt(1-kb*t)
    d=t/(1+root)
    if not gradient:return d
    du=(nu-kb*u)/root;dv=(nv-kb*v)/root
    ds=(du*ca+dv*sa)*(1-ka*x);dx=-du*sa+dv*ca
    return d,ds,dx
def cell_fraction(d,dy,dx,h):
    # Area of the linearized signed-distance strip inside one (s,x) cell.
    # CDF of the sum of uniforms. Use the axis-aligned limit near zero.
    a=np.maximum(dy,dx)*.5;b=np.minimum(dy,dx)*.5
    assert np.min(a)>0
    def cdf(t):
        z=np.abs(t)
        knee=np.maximum(a+b-z,0.)
        tail=np.where(z<=a-b,.5-z/(2*a),knee*knee/(8*a*np.maximum(b,1.e-16)))
        return np.where(t<0.,tail,1.-tail)
    out=cdf(h-d)-cdf(-h-d)
    assert out.min()>-1.e-10 and out.max()<1.+1.e-10
    return np.clip(out,0.,1.)
def union(e,L,ka,kb,th):
    cfg=e.cfg
    steps=round(2*L/cfg.ds)
    delta=2*L/steps
    s=((np.arange(steps)+.5)*delta-L)[:,None];x=e.x[None,:]
    d,ds,dx=distance(s,x,ka,kb,th,True)
    g=cell_fraction(d,abs(ds)*delta,abs(dx)*cfg.dx,cfg.core*.5)
    # The primary square is exactly grid-aligned at all tiers.
    assert abs(cfg.core*.5/cfg.dx-round(cfg.core*.5/cfg.dx))<1.e-9
    g[:,abs(e.x)<cfg.core*.5]=0.
    inc=1j*(e.k**2*(cfg.ni**2-cfg.no**2))*(1-ka*x)**2/(2*e.B)
    return delta,np.exp(g*inc*(delta*.5))
@lru_cache(maxsize=1)
def engine(tier):return Even(GRIDS[tier])
def signal(e,L,ka,kb,th):
    h,part=union(e,L,ka,kb,th)
    free=np.exp(1j*e.kin*h);half=np.exp(e.potential(ka)*(.5*h))
    ny=round(e.cfg.core*.5/e.cfg.dx)
    f=e.before.copy()
    for u in part:
        f*=half;f[:ny]*=u
        f=e.advance(f,free)
        f*=half;f[:ny]*=u
    v=e.measure(f)
    win=np.vdot(f,f).real
    assert v[-1]<=win+1.e-9 and win<=1.+1.e-9
    return [*v,win]
@lru_cache(maxsize=32768)
def case(tier,L,ka,kb=None,th=None):
    e=engine(tier)
    if kb is not None:return signal(e,L,ka,kb,th)
    n=round(2*L/e.cfg.ds)
    h=2*L/n
    free=np.exp(1j*e.kin*h);half=np.exp(e.potential(ka)*(.5*h))
    f=e.before.copy()
    for _ in range(n):
        f*=half
        f=e.advance(f,free)
        f*=half
    return [*e.measure(f),np.vdot(f,f).real]
def event(r,side,span=26.):
    other='b' if side=='a' else 'a'
    ka=float(r[side+'_kappa_native_mm_inv'])*.001
    kb=int(r['orientation_b_aligned'])*float(r[other+'_kappa_native_mm_inv'])*.001
    t=math.radians(float(r['theta_b_deg']))*(1 if side=='a' else -1)
    L=max(50.,span/np.tan(abs(t)))
    # Require all points in the full transverse window to have projections
    # inside both original primitives. The bound is conservative for arm B.
    a=float(r[side+'_available_um']);b=float(r[other+'_available_um'])
    z=np.hypot(L,35.)*(1+abs(ka)*35.)
    bmax=z if kb==0 else np.arcsin(z*abs(kb))/abs(kb)
    gap=min(abs(distance(np.array([-L,L]),0.,ka,kb,t)))
    status='in_domain'
    if ka==kb==0:status='line_line'
    elif L>a+1e-9:status='joint_primary'
    elif bmax>b+1e-9:status='joint_secondary'
    elif gap<17.:status='port_overlap'
    return dict(board=r['scheme'],event=int(r['event_id']),arm=side,source=int(r[side+'_route_id']),neighbor=int(r[other+'_route_id']),
        shape=r[side+'_kind']+'_'+r[other+'_kind'],bin=band(float(r['angle_deg'])),theta_deg=math.degrees(t),
        k1_um_inv=ka,k2_aligned_um_inv=kb,half_um=L,span=span,available1_um=a,available2_um=b,
        secondary_required_um=bmax,axis_to_core2_at_port_um=gap,status=status)
def quartet(q,tier):
    ka=q['k1_um_inv'];kb=q['k2_aligned_um_inv'];t=math.radians(q['theta_deg']);L=q['half_um']
    w=np.array([case(tier,L,ka,kb,t),case(tier,L,ka),case(tier,L,0.,0.,t),case(tier,L,0.)])
    assert np.all(np.isfinite(w)) and np.all(w>0) and np.all(w[:,0]<=w[:,1]+1e-10) and np.all(w[:,1]<=w[:,2]+1e-10)
    v=-10*np.log10(w[[0,2]]/w[[1,3]])
    r={**q,'tier':tier,'dx':GRIDS[tier].dx,'step':2*L/round(2*L/GRIDS[tier].ds),'box':GRIDS[tier].half}
    for i,k in enumerate([*SCOPES,'window']):
        r.update({k+'_arc_db':v[0,i],k+'_tangent_db':v[1,i],k+'_delta_db':v[0,i]-v[1,i]})
        r.update({k+'_'+a+'_power':b for a,b in zip(['arc','isolated','tangent','straight'],w[:,i])})
    return r
def inputs():
    return sorted([event(r,k) for r in cread(GEO) for k in 'ab'],key=lambda r:(abs(r['theta_deg']),r['board'],r['event'],r['arm']))
def test():
    allq=inputs();print(Counter(q['status'] for q in allq),Counter((q['bin'],q['status']) for q in allq if q['status']!='in_domain'))
    for q in [z for z in allq if z['event']==581 and z['board']=='G4']+[allq[17],allq[240],allq[580],allq[-3]]:
        if q['status']!='in_domain' and q['status']!='line_line':continue
        for tier in (['M','F'] if q['event']==581 else ['M']):
            tic=time.monotonic()
            r=quartet(q,tier)
            print(q['board'],q['event'],q['arm'],tier,round(time.monotonic()-tic,2),round(q['half_um'],3),
                    np.round([r[k+v+'_db'] for k in SCOPES for v in ('_arc','_tangent','_delta')],6),flush=True)
if __name__=='__main__' and '--test' in sys.argv:test()

def checks():
    # Validate the oblique area rule, signed normal and arc tangent by
    # independently projecting test points to the original secondary circle.
    rng=np.random.default_rng(87);results=[]
    for theta in (5.153763,-10.475314,18.,-60.,90.):
        t=math.radians(theta)
        for ka,kb in [(0.,0.),(-1/15000,0.),(0.,1/20000),(1/15000,-1/15000),(1/15000,1/15000)]:
            s=rng.uniform(-300,300,2048);x=rng.uniform(-30,30,len(s))
            d,ds,dx=distance(s,x,ka,kb,t,True)
            U=s if ka==0 else np.sin(ka*s)/ka
            V=np.zeros_like(s) if ka==0 else (1-np.cos(ka*s))/ka
            px=U-x*np.sin(ka*s);py=V+x*np.cos(ka*s)
            ex=(py*math.cos(t)-px*math.sin(t)) if kb==0 else (1/kb-np.sign(kb)*np.hypot(px+math.sin(t)/kb,py-math.cos(t)/kb))
            err=np.max(abs(d-ex));eps=.001
            g=np.column_stack([(distance(s+eps,x,ka,kb,t)-distance(s-eps,x,ka,kb,t))/(2*eps)-ds,
                              (distance(s,x+eps,ka,kb,t)-distance(s,x-eps,ka,kb,t))/(2*eps)-dx])
            assert err<1.e-8 and np.max(abs(g))<2.e-8
            results.append(dict(theta_deg=theta,k1=ka,k2=kb,tests=len(s),max_abs_d_um=err,max_derivative_err=np.max(abs(g))))
    cwrite(OUT/'geometry_checks.csv',results)
    for tier in GRIDS:
        cfg=GRIDS[tier]
        for theta in (0,5.153763,60.,90.):
            r=math.radians(theta);s=np.arange(-200,201)*cfg.ds
            x=np.arange(-140,141)*cfg.dx
            if theta in (0.,90.):
                # Sum projected cell widths on one aligned cut.
                h=cfg.dx if not theta else cfg.ds
                u=x if not theta else s
                w=cell_fraction(u,np.full_like(u,h),np.zeros_like(u),3.5)
                assert abs(np.sum(w)*h-7)<1e-8
            else:
                d,ds,dx=distance(s[:,None],x[None,:],0.,0.,r,True)
                w=cell_fraction(d,abs(ds)*cfg.ds,abs(dx)*cfg.dx,3.5)
                good=abs(s*np.sin(r))+3.5+cfg.ds<x[-1]*math.cos(r)
                assert np.max(abs(w[good].sum(axis=1)*cfg.dx*math.cos(r)-7.))<1e-9
def identity(q):return q['board'],q['event'],q['arm']
def plan(records):
    original=[r for r in records if r['status']=='in_domain']
    groups=defaultdict(list)
    for r in original:
        groups[r['board'],r['bin'],r['shape']].append(r)
    def stratified(n,shallow):
        use={identity(r) for r in original if abs(r['theta_deg'])<=shallow}
        for v in groups.values():
            for i in np.linspace(0,len(v)-1,min(len(v),n)).astype(int):use.add(identity(v[i]))
        return [r for r in original if identity(r) in use]
    fine=stratified(12,20.)
    wide=stratified(4,10.)
    extra=[r for r in original if r['event'] in ({581,423,778,662,535} if r['board']=='G4' else {101,417})]
    for r in extra:
        if r not in fine:fine.append(r)
        if r not in wide:wide.append(r)
    return [(t,r) for t,arr in [('M',original),('F',fine),('W',wide),('U',extra)] for r in arr]
def run():
    for p in (HOME,Q,OUT):p.mkdir(parents=True,exist_ok=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    checks()
    rows=inputs();assert len(rows)==5098
    cwrite(OUT/'applicability.csv',rows)
    todo=plan(rows);print(utc(),len(todo),Counter(t for t,q in todo),flush=True)
    code=uid([sha(Path(__file__)),sha(Path(__file__).with_name('field.py')),sha(Path(__file__).with_name('planar.py')),sha(GEO)])
    jwrite(Q/'plan.json',[[t,*identity(r)] for t,r in todo])
    last=0.;data=[]
    def mark(name,errors=None):
        jwrite(Q/'checkpoint.json',dict(utc=utc(),total=len(todo),completed=len(data),active=[name] if name else [],
             failed=errors or [],code=code))
    for t,q in todo:
        key='_'.join(map(str,[t,*identity(q)]));p=HOME/(key+'.json')
        if p.exists():
            a=jread(p)
            assert a['code']==code and a['key']==key
        else:
            if time.monotonic()-last>10:
                while True:
                    cpu=psutil.cpu_percent(interval=.4);mem=psutil.virtual_memory().available/2**30;free=shutil.disk_usage(S).free/2**30
                    with (Q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,free,len(data),len(todo),key])
                    mark(key)
                    if not (Q/'pause').exists() and cpu<94 and mem>1.46 and free>28:break
                    time.sleep(16)
                last=time.monotonic()
            begin=time.monotonic()
            try:r=quartet(q,t)
            except Exception:
                mark(None,[key])
                jwrite(HOME/(key+'.error.json'),dict(utc=utc(),problem=traceback.format_exc()))
                raise
            a=dict(code=code,key=key,run_utc=utc(),elapsed_s=time.monotonic()-begin,result=r)
            jwrite(p,a)
        data.append(a['result'])
        if len(data)%100==0 or len(data)==len(todo):
            print(utc(),key,len(data),len(todo),round(a['elapsed_s'],2),case.cache_info(),flush=True)
            mark(None)
    cwrite(OUT/'quartets.csv',data)
    mark(None)
if __name__=='__main__' and '--run' in sys.argv:run()
