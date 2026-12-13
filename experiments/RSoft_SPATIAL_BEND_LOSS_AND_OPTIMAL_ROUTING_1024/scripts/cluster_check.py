"""Nonadditivity test for every overlapping pair of historical crossing windows.
Same grid, curved primary, entrance and exit for reference, A, B and A+B.
The two secondary strips form a union of like material even at triple overlap.
One-way, weak-guidance scalar FFT sensitivity only. No backward or side ports.
"""
from common import *
from event_positions import HERE, read_positions
from junction_sensitivity import engine, distance, cell_fraction, GRIDS
from event_trace import SCOPES
from collections import defaultdict
import psutil, traceback
Q=S/'queues'/'clusters'
HOME=S/'junction4'/'clusters'
OUT=HERE/'clusters'
def pairlist():
    g=defaultdict(list)
    for r in read_positions():g[r['board'],int(r['source'])].append(r)
    pairs=[]
    for (tag,rid),rows in sorted(g.items()):
        rows.sort(key=lambda r:float(r['primary_station_mm']))
        for a,b in zip(rows,rows[1:]):
            d=1000*(float(b['primary_station_mm'])-float(a['primary_station_mm']))
            if not (d<110 or (tag,rid,int(a['event']),int(b['event'])) in [('G4',417,341,342),('G6',118,208,217)]):continue
            assert len({r['primary_'+k] for r in (a,b) for k in ('first','last')})==1
            assert len({float(r['k1_'+k]) for r in (a,b) for k in ('before','after')})==1
            assert len({rid,int(a['neighbor']),int(b['neighbor'])})==3
            L,R=(float(x['half_um']) for x in (a,b))
            assert abs(float(a['primary_before_um'])+d-float(b['primary_before_um']))<1e-5
            assert abs(float(b['primary_after_um'])+d-float(a['primary_after_um']))<1e-5
            assert min(float(a['primary_before_um'])-L,float(b['primary_after_um'])-R)>30
            for r,extent in [(a,max(L,d+R)),(b,max(R,d+L))]:
                bound=math.hypot(extent+30.,35.)*1.02
                assert min(float(r['other_'+k+'_um']) for k in ('before','after'))>bound
            pairs.append((a,b,d))
    assert len(pairs)==10
    return pairs
def clip(poly,u,v,c):
    out=[]
    if not poly:return out
    x0,y0=poly[-1]
    d0=u*x0+v*y0+c
    for x,y in poly:
        d=u*x+v*y+c
        if (d<=0)!=(d0<=0):
            t=d0/(d0-d)
            out.append((x0+(x-x0)*t,y0+(y-y0)*t))
        if d<=0:out.append((x,y))
        x0,y0,d0=x,y,d
    return out
def intersection_area(arms):
    p=[(-.5,-.5),(.5,-.5),(.5,.5),(-.5,.5)]
    for rho,u,v in arms:
        p=clip(p,u,v,rho-3.5)
        p=clip(p,-u,-v,-rho-3.5)
    return .5*abs(sum(x*b-y*a for (x,y),(a,b) in zip(p,p[1:]+p[:1])))
def union(a,b):
    x,ga=a;y,gb=b
    total=x+y;both=(x>0)&(y>0)
    for i,j in np.argwhere(both & (x<1) & (y<1)):
        vals=[[z[i,j] for z in w] for w in (ga,gb)]
        total[i,j]-=intersection_area(vals)
    total=np.where((x==1)|(y==1),1,total)
    assert np.min(total-np.maximum(x,y))>-1.e-10 and np.max(total)<1+1.e-10
    return np.minimum(total,1.)
def fraction(s,x,ka,r,h,dx):
    u,v=(float(r['k2_'+k])*.001 for k in ('before','after'))
    t=math.radians(float(r['folded_deg']))
    if u==v:kb=u
    else:
        z=ka*s
        X=s*np.sinc(z/np.pi)-x*np.sin(z)
        Y=.5*ka*s*s*np.sinc(z/(2*np.pi))**2+x*np.cos(z)
        kb=np.where(X*math.cos(t)+Y*math.sin(t)<0.,u,v)
    rho,ds,dn=distance(s,x,ka,kb,t,True)
    area=cell_fraction(rho,abs(ds)*h,abs(dn)*dx,3.5)
    return area,(rho,ds*h,dn*dx)
def solve(pair,tier,extra):
    a,b,d=pair
    ka=float(a['k1_before'])*.001
    e=engine(tier)
    left=float(a['half_um'])+extra;right=float(b['half_um'])+extra
    length=left+d+right;n=round(length/e.cfg.ds);h=length/n
    s=(h*(np.arange(n)+.5)-left)[:,None];x=e.x[None,:]
    y=round(3.5/e.cfg.dx)
    assert abs(y*e.cfg.dx-3.5)<1.e-9
    A=fraction(s,x,ka,a,h,e.cfg.dx);B=fraction(s-d,x,ka,b,h,e.cfg.dx)
    both=union(A,B)
    additional=(A[0]+B[0]-both)[:,abs(e.x)>=3.5].sum()*h*e.cfg.dx
    k=1j*(e.k**2*(e.cfg.ni**2-e.cfg.no**2))*(1-ka*x)**2*h/(4*e.B)
    free=np.exp(1j*e.kin*h)
    half=np.exp(e.potential(ka)*(.5*h))
    def prop(w):
        w[:,abs(e.x)<3.5]=0.
        f=e.before.copy()
        for row in np.exp(k*w):
            f*=half;f[:y]*=row
            f=e.advance(f,free)
            f*=half;f[:y]*=row
        return [*e.measure(f),np.vdot(f,f).real]
    p=np.array([prop(z) for z in [np.zeros_like(both),A[0],B[0],both]])
    assert np.all(np.isfinite(p)) and np.all(p>0) and np.max(p)<=1.+1e-9 and np.min(np.diff(p,axis=1))>-1e-9
    v=-10*np.log10(p[1:]/p[0])
    res=dict(board=a['board'],source=a['source'],first=a['event'],second=b['event'],neighbor_a=a['neighbor'],neighbor_b=b['neighbor'],
        separation_um=d,overlap_original_um=float(a['half_um'])+float(b['half_um'])-d,extra_um=extra,
        tier=tier,length_um=length,dx_um=e.cfg.dx,step_um=h,half_um=e.cfg.half,secondary_overlap_area_outside_primary_um2=additional)
    for i,scope in enumerate([*SCOPES,'window']):
        res.update({scope+'_'+z+'_power':r for z,r in zip(('reference','a','b','joint'),p[:,i])})
        res.update({scope+'_'+z+'_db':r for z,r in zip(('a','b','joint'),v[:,i])})
        res[scope+'_nonadditive_db']=v[2,i]-v[0,i]-v[1,i]
    return res
def check():
    rng=np.random.default_rng(3)
    for theta in (0.,.1,.7,math.pi/2,2.9):
        for h in (.125,.35,.5):
            u=h*math.sin(theta);v=h*math.cos(theta)
            for rho in rng.uniform(3,4,500):
                a=intersection_area([(rho,u,v)])
                b=float(cell_fraction(np.array(rho),np.array(abs(u)),np.array(abs(v)),3.5))
                assert abs(a-b)<1.e-10
                assert abs(a-intersection_area([(rho,u,v),(-rho,-u,-v)]))<1.e-10
    assert abs(intersection_area([(3.5,.5,0.),(3.5,0.,.25)])-.25)<1.e-10
def run():
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    for p in (Q,HOME,OUT):p.mkdir(exist_ok=True,parents=True)
    check()
    pairs=pairlist()
    jobs=[(a,t,x) for t,x in [('M',0.),('F',0.),('W',0.),('M',30.),('F',30.),('U',0.)] for a in pairs]
    code=uid([sha(__file__),sha(Path(__file__).with_name('junction_sensitivity.py')),sha(HERE/'directed.csv.gz'),jobs])
    jwrite(Q/'plan.json',dict(count=len(jobs),code=code))
    data=[]
    def mark(key=None,errors=None):
        jwrite(Q/'checkpoint.json',dict(utc=utc(),completed=len(data),total=len(jobs),failed=errors or [],active=[key] if key else [],signature=code))
    for (a,b,d),t,x in jobs:
        key='_'.join([a['board'],a['source'],t,str(int(x))])
        p=HOME/(key+'.json')
        if p.is_file():
            m=jread(p)
            assert m['signature']==code
        else:
            mark(key)
            while True:
                cpu=psutil.cpu_percent(interval=.35);mem=psutil.virtual_memory().available/2**30;disk=shutil.disk_usage(S).free/2**30
                with (Q/'resource.csv').open('a',newline='') as g:csv.writer(g).writerow([utc(),cpu,mem,disk,len(data),key])
                if cpu<93 and mem>(1.74 if t=='U' else 1.47) and disk>30 and not (Q/'pause').exists():break
                time.sleep(15)
            t0=time.monotonic()
            try:res=solve((a,b,d),t,x)
            except Exception:
                mark(None,[key]);jwrite(HOME/(key+'.error.json'),dict(error=traceback.format_exc(),utc=utc()))
                raise
            m=dict(signature=code,utc=utc(),seconds=time.monotonic()-t0,result=res)
            jwrite(p,m)
        row=m['result']
        data.append(row)
        mark()
        print(utc(),key,len(data),round(m['seconds'],2),np.round([row[k+'_nonadditive_db'] for k in SCOPES],7),flush=True)
    cwrite(OUT/'paired_controls.csv',data)
if __name__=='__main__':
    if '--test' in sys.argv:
        check()
        for a in pairlist():
            t=time.monotonic()
            z=solve(a,'M',0)
            print(z['board'],z['source'],round(time.monotonic()-t,2),z['fund_nonadditive_db'])
    if '--run' in sys.argv:run()

