"""Two-sided approach to all remaining historical junctions.
At s=0 the original primitive on either arm can change. One continuously
propagated field. The curved tube side is selected in the physical frame.
No interpolation of the archive labels or extrapolation of a single arc.
"""
from common import *
from event_positions import HERE,read_positions
from junction_sensitivity import case,engine,GRIDS,distance,cell_fraction
from event_trace import SCOPES,BUCKETS
from functools import lru_cache
import psutil,traceback
from collections import defaultdict,Counter
Q=S/'queues'/'event_joints'
H=S/'junction4'/'two_sided'
OO=HERE/'local'
@lru_cache(maxsize=256)
def joint_ref(tier,L,u,v):
    if u==v:return case(tier,L,u)
    e=engine(tier);n=round(L/e.cfg.ds);h=L/n
    f=e.before.copy();free=np.exp(1j*e.kin*h)
    for a in (u,v):
        half=np.exp(e.potential(a)*(.5*h))
        for j in range(n):
            f*=half;f=e.advance(f,free);f*=half
    return [*e.measure(f),np.vdot(f,f).real]
def secondary(tier,L,u,v,c,d,th):
    e=engine(tier)
    assert u!=v or c!=d
    # Use two disjoint half-tubes. For the secondary arm, the sign of
    # p dot T_B selects the near arc. It follows from the radial projection.
    n=round(L/e.cfg.ds);ds=L/n
    s=(np.arange(-n,n)[:,None]+.5)*ds
    x=e.x[None,:];ka=np.where(s<0.,u,v)
    z=ka*s
    X=s*np.sinc(z/np.pi)-x*np.sin(z)
    Y=.5*ka*s*s*np.sinc(z/(2*np.pi))**2+x*np.cos(z)
    t=X*math.cos(th)+Y*math.sin(th)
    kb=np.where(t<0.,c,d)
    rho,rs,rx=distance(s,x,ka,kb,th,True)
    h=cell_fraction(rho,abs(rs)*ds,abs(rx)*e.cfg.dx,3.5)
    h[:,abs(e.x)<3.5]=0.
    ny=round(3.5/e.cfg.dx)
    assert abs(ny*e.cfg.dx-3.5)<1.e-9
    h=np.exp(1j*(e.k**2*(e.cfg.ni**2-e.cfg.no**2))*(1-ka*x)**2/(2*e.B)*h*(.5*ds))
    f=e.before.copy();free=np.exp(1j*e.kin*ds)
    for k,arr in [(u,h[:n]),(v,h[n:])]:
        half=np.exp(e.potential(k)*(.5*ds))
        for row in arr:
            f*=half;f[:ny]*=row
            f=e.advance(f,free)
            f*=half;f[:ny]*=row
    return [*e.measure(f),np.vdot(f,f).real]
def params(q):
    # JSON distinguishes -0.0 from +0.0, Python equality and lru_cache do
    # not. Canonicalize only exact zeros, retaining every nonzero float bit.
    return tuple((float(q[k])*.001 or 0.) for k in ['k1_before','k1_after','k2_before','k2_after'])+(math.radians(float(q['folded_deg'])),float(q['half_um']))
@lru_cache(maxsize=65536)
def solve(tier,arg):
    u,v,c,d,th,L=arg
    if u==v and d==c:r=case(tier,L,u,c,th)
    else:r=secondary(tier,L,u,v,c,d,th)
    p=np.array([r,joint_ref(tier,L,u,v),case(tier,L,0.,0.,th),case(tier,L,0.)])
    assert np.all(np.isfinite(p)) and np.all(p>0) and np.max(p)<1.+1.e-9
    assert np.min(np.diff(p,axis=1))> -1e-9
    y=-10*np.log10(p[::2]/p[1::2])
    result=dict(tier=tier,signature=uid(arg))
    for i,s in enumerate([*SCOPES,'window']):
        result.update({s+'_delta_db':y[0,i]-y[1,i],s+'_arc_db':y[0,i],s+'_tangent_db':y[1,i]})
        result.update({s+'_'+k+'_power':z for k,z in zip(['arc','isolated','tangent','straight'],p[:,i])})
    return result
def key(r):return r['board'],int(r['event']),r['arm']
def plans():
    rows=list(read_positions())
    joint=[r for r in rows if r['status']=='two_sided']
    assert len(joint)==168 and all(float(r['half_um'])==50 for r in joint)
    simple=[r for r in rows if r['status']=='regular' and r['board'] in ['G5','G6','G7']]
    assert len(simple)==13258
    # Precision controls stratified by actual directed arrangement and angle.
    groups=defaultdict(list);pairs=set()
    for r in simple:
        u,v,c,d,th,L=params(r)
        assert u==v and c==d and (u!=0 or c!=0)
        assert min(float(r['primary_before_um']),float(r['primary_after_um']))>=L-1e-6
        groups[r['board'],r['bin'],bool(u),bool(c)].append(r)
        if abs(float(r['folded_deg']))<=20 or r['close_pair_2L']=='True':pairs.add(key(r))
    for g in groups.values():
        g.sort(key=lambda r:abs(float(r['folded_deg'])))
        pairs.update(key(g[i]) for i in np.linspace(0,len(g)-1,min(len(g),8)).astype(int))
    tasks=[]
    for tier,group in [('M',joint),('F',joint),('M',simple),('F',[r for r in simple if key(r) in pairs])]:
        for r in group:tasks.append((tier,key(r),params(r)))
    return tasks
def resource(n,total,tag,initial=False):
    while True:
        cpu=psutil.cpu_percent(interval=.45);mem=psutil.virtual_memory().available/2**30;disk=shutil.disk_usage(S).free/2**30
        with (Q/'resource.csv').open('a',newline='') as stream:csv.writer(stream).writerow([utc(),cpu,mem,disk,n,total,tag])
        if cpu<(84 if initial else 93) and mem>(1.94 if initial else 1.4) and disk>25 and not (Q/'pause').exists():return
        time.sleep(17)
def run():
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    for p in [Q,H,OO]:p.mkdir(exist_ok=True,parents=True)
    resource(0,0,'input',True)
    work=plans()
    digest=uid([sha(__file__),sha(Path(__file__).with_name('junction_sensitivity.py')),sha(HERE/'directed.csv.gz'),work])
    jwrite(Q/'plan.json',dict(identity=digest,tasks=work),None)
    print(utc(),len(work),Counter(t for t,k,w in work),'distinct',len(set((t,w) for t,k,w in work)),flush=True)
    rows=[];t0=0
    for i in range(0,len(work),64):
        p=H/(digest[:12]+f'_{i//64:04d}.json')
        group=work[i:i+64]
        if not p.exists():
            data=[]
            for t,(tag,e,a),arg in group:
                if time.monotonic()-t0>16:
                    resource(i+len(data),len(work),t+'_'+tag)
                    t0=time.monotonic()
                data.append(dict(board=tag,event=e,arm=a,**solve(t,arg)))
            jwrite(p,dict(identity=digest,rows=data,utc=utc()),None)
        info=jread(p)
        assert info['identity']==digest and len(info['rows'])==len(group)
        for r,(t,k,arg) in zip(info['rows'],group):
            assert r['tier']==t and key(r)==k and uid(arg)==r['signature']
        rows+=info['rows']
        jwrite(Q/'checkpoint.json',dict(utc=utc(),total=len(work),completed=len(rows),failed=[],active=['local'] if len(rows)<len(work) else []))
        if i%512==0 or len(rows)==len(work):print(utc(),len(rows),len(work),solve.cache_info(),flush=True)
    assert len(rows)==len(work)
    cwrite(OO/'quartets.csv',rows)
def sanity():
    jobs=plans()
    q=next(z for z in jobs if z[1]==('G4',424,'a'))
    v=q[2];r=solve('M',v)
    for t in ['M','F']:
        a=solve(t,v)
        b=solve(t,tuple(-x for x in v[:-1])+v[-1:])
        assert max(abs(a[k+'_db']-b[k+'_db']) for k in ['fund_delta','guided_delta'])<1e-10
        print(q[1],v,t,a['fund_delta_db'],a['guided_delta_db'])
    print(len(jobs),Counter(t for t,k,w in jobs),len(set((t,w) for t,k,w in jobs)))
if __name__=='__main__':
    if '--test' in sys.argv:sanity()
    elif '--run' in sys.argv:run()
