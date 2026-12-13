"""Pressure diagnostics from stored transfer coefficients. No field solver needed.

Uniform independent phases are integrated in linear power. The one-parameter
common phase is swept on a grid and the interpolation error is bounded with
analytic derivatives. Only variants of existing, already fixed routes enter.
"""
from phase_split import ORIGIN,read,FRONT,THRESHOLD,config
from common import *
import io,gzip,psutil,argparse
from statistics import mean
from collections import defaultdict
GRID=np.linspace(-30.,30.,1201)
MID=len(GRID)//2
STEP=GRID[1]-GRID[0]
SLOPES=[3.,30.]
COEF=10./math.log(10.)
SCOPE=['fund','guided']
def compress(name,items):
    p=ORIGIN/(name+'.csv.gz')
    tmp=p.with_suffix('.part'+str(os.getpid()))
    with tmp.open('wb') as f,gzip.GzipFile(fileobj=f,filename='',mode='wb',mtime=0) as raw,io.TextIOWrapper(raw,encoding='utf-8',newline='') as g:
        it=iter(items);head=next(it)
        w=csv.DictWriter(g,fieldnames=list(head));w.writeheader();w.writerow(head);w.writerows(it)
    replace_ready(tmp,p)
def qcontrol(k,ix,n):
    if not k:return
    while True:
        cpu=psutil.cpu_percent(.34)
        mem=psutil.virtual_memory().available/2**30
        free=shutil.disk_usage(S).free/2**30
        with (k/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,free,ix,n])
        if (k/'stop').exists():raise InterruptedError
        if mem>1.48 and cpu<91. and free>15 and not (k/'pause').exists():return
        time.sleep(17)
def split(a):
    E=np.array(a['real'])+1j*np.array(a['imag'])
    den=np.array(a['ref'])
    ls=np.array(a['lengths_um'])
    K=len(ls)
    assert np.all(ls>=THRESHOLD) and E.shape==(3,2**K)
    assert np.allclose(den,1.,atol=.001,rtol=0.)
    f=np.zeros(1)
    for L in ls:
        f=np.r_[f,f+math.radians(L/10000.)]
    t=np.abs(E)
    # sum_mn |E_m E_n| (w_m-w_n)^2 = 2 (M0 M2 - M1^2).
    b0=np.sum(t,axis=1);b1=t@f;b2=t@(f*f)
    m2=2.*np.maximum(0.,b0*b2-b1*b1)
    # Cauchy-Schwarz with positive weights |E_m E_n|
    m1=b0*np.sqrt(m2)
    def sums(x):return np.array([x[0],x.sum(axis=0)])/den.reshape((2,)+(1,)*(x.ndim-1))
    r1=sums(m1);r2=sums(m2)
    # Retain the full coefficient expansion, even the smallest terms.
    T=np.zeros((3,len(GRID)),complex)
    for i in range(0,T.shape[-1],len(GRID) if K<=6 else 128):
        j=min(len(GRID),i+(len(GRID) if K<=6 else 128))
        T[:,i:j]=E@np.exp((1j*f[:,None])*GRID[None,i:j])
    P=sums(np.abs(T)**2)
    Pmean=sums((t*t).sum(axis=1))
    # Direct +/-1 phase quadrature (Hadamard transform) as a second evaluation.
    b=E.copy()
    for _ in range(K):
        u=b[:,0::2];v=b[:,1::2]
        b=np.hstack([u+v,u-v])
    d=np.max(abs(Pmean-sums((abs(b)**2).mean(axis=1))))
    assert d<1.e-11 and np.max(abs(P[:,MID]-sums(abs(E.sum(axis=1))**2)))<1.e-11
    assert P.min()>.02 and P.max()<=1.0005
    assert np.min(P[1]*den[1]-P[0]*den[0])>-1.e-12
    lo=P.min(axis=1)-r2*STEP**2/8.
    assert min(lo)>.01
    # L=-10 log10 P, so the following bound the first and second derivatives.
    d1=COEF*r1/lo
    d2=COEF*(r2/lo+(r1/lo)**2)
    # Additional bounds for arbitrary simultaneous phases, via mode-wise triangles.
    w=sums(np.maximum(0.,2*t.max(axis=1)-b0)**2)
    u=sums(b0**2)
    assert min(w)>0
    assert np.all(Pmean<=u+1.e-11) and np.all(Pmean>=w-1.e-11)
    def loss(x):return -COEF*np.log(x)
    return dict(tr=loss(P),phase_integrated=loss(Pmean),slope_bound=d1,second_bound=d2,
             any_lo=loss(u),any_hi=loss(w),balance_err=d)
def extrema(y,ix):
    f,g=np.argmin(y),np.argmax(y)
    return dict(min_db=np.min(y),max_db=np.max(y),width_db=np.ptp(y),
                min_at_deg_per_cm=GRID[ix][f],max_at_deg_per_cm=GRID[ix][g])
def stat(x):
    return dict(mean_db=np.mean(x),p95_db=np.quantile(x,.95),worst_db=max(x),worst_route=np.argmax(x)+1)
def summary(prefix,d):
    return {prefix+'_'+k:v for k,v in d.items()}
def take(c,meta,lev,tag,solver,measured):
    rows=[];plots=[];stats=[]
    ids=[int(x['route_id']) for x in meta]
    assert ids==list(range(1,1025)),(tag,ids[:4])
    rr=[];t=time.monotonic()
    for j,q in enumerate(meta):
        if j%60==0 and time.monotonic()-t>14. and solver:
            qcontrol(solver,j,len(meta))
            t=time.monotonic()
        h=q['seq_key'];a=c[h];k=len(a['lengths_um'])
        # Fixed execution trace includes propagation, applied once to all comparisons.
        prop=.005*float(q['length_mm'])
        b=split(a)
        b['tr']+=prop;b['phase_integrated']+=prop;b['any_lo']+=prop;b['any_hi']+=prop
        rr.append(b)
        measured[0]=max(measured[0],a['zero_error'])
        if a['replay_err'] is not None:measured[1]=max(measured[1],a['replay_err'])
        measured[2]=max(measured[2],b['balance_err'])
        for m,s in enumerate(SCOPE):
            data=dict(level=lev,board=tag,scope=s,route_id=j+1,route_hash=q['route_hash'],seq_key=h,
              count=k,length_mm=q['length_mm'],modified_span_mm=sum(a['lengths_um'])/1000,
              nominal_db=b['tr'][m,MID],phase_averaged_power_db=b['phase_integrated'][m],
              power_average_minus_nominal_db=b['phase_integrated'][m]-b['tr'][m,MID],
              independent_outer_lo_db=b['any_lo'][m],independent_outer_hi_db=b['any_hi'][m],
              first_bound=b['slope_bound'][m],second_bound=b['second_bound'][m],interpolation_db=b['second_bound'][m]*STEP**2/8)
            for w in SLOPES:
                ix=abs(GRID)<w+1.e-9
                data.update(summary('d'+str(int(w)),extrema(b['tr'][m,ix],ix)))
            rows.append(data)
    output={}
    for m,s in enumerate(SCOPE):
        a=np.stack([r['tr'][m] for r in rr],axis=0)
        base=a[:,MID]
        avg=np.array([r['phase_integrated'][m] for r in rr])
        slopes=max(r['slope_bound'][m] for r in rr)
        interp=np.array([r['second_bound'][m] for r in rr])*STEP**2/8.
        meta0=dict(level=lev,board=tag,scope=s)
        mu=a.mean(axis=0);p95=np.quantile(a,.95,axis=0);mx=a.max(axis=0);worst=a.argmax(axis=0)+1
        output[s]=dict(a=a,avg=avg,errors=interp)
        for j,d in enumerate(GRID):
            plots.append(dict(**meta0,rate_deg_per_cm=round(d,7),mean_db=mu[j],p95_db=p95[j],max_db=mx[j],worst_id=worst[j],
                routes_shift_gt_005=np.sum(abs(a[:,j]-base)>.005)))
        for w in SLOPES:
            ix=abs(GRID)<w+1.e-9;k=a[:,ix]
            spans=np.ptp(k,axis=1)
            # Fixed winner suffices for this interval only when its grid
            # lead exceeds the curvature allowance on both competing curves.
            w0=int(np.argmax(base))
            g0=k[w0]-k-interp[w0]-interp[:,None]
            g0[w0]=np.inf
            i0,j0=np.unravel_index(np.argmin(g0),g0.shape)
            # The maximum over all routes can increase by at most max(interp).
            # For a possible crossing of two worst routes, use the endpoint
            # winners from each side as a lower bound on the entire segment.
            u=k.argmax(axis=0);z=np.arange(k.shape[1]-1)
            l=u[:-1];r=u[1:]
            left=k[l,z]-interp[l];left_end=k[l,z+1]-interp[l]
            right=k[r,z]-interp[r];right_end=k[r,z+1]-interp[r]
            d=(left-right)-(left_end-right_end)
            pos=np.where(abs(d)>1.e-14,(left-right)/np.where(abs(d)>1.e-14,d,1.),0.)
            pos=np.clip(pos,0.,1.)
            mid=np.maximum(left+(left_end-left)*pos,right+(right_end-right)*pos)
            floor=min(np.min(mid),np.min(np.maximum(left,right)),np.min(np.maximum(left_end,right_end)))-2.e-12
            row={**meta0,'range_deg_per_cm':w,'step':STEP,'n':len(base),
             'no_internal_gap':sum(len(c[x['seq_key']]['lengths_um'])==0 for x in meta),
             **summary('nominal',stat(base)),**summary('averaged_power',stat(avg)),
             'power_avg_mean_delta_db':np.mean(avg-base),'power_avg_mean_abs_delta_db':np.mean(abs(avg-base)),
             **summary('board_mean',extrema(mu[ix],ix)),**summary('board_p95',extrema(p95[ix],ix)),
             **summary('board_worst',extrema(mx[ix],ix)),
             'fixed_nominal_worst_proved':g0[i0,j0]>2.e-12,'fixed_worst_lower_margin_db':g0[i0,j0]-2.e-12,
             'limiting_other':int(i0)+1,'limiting_at':float(GRID[ix][j0]),
             'board_worst_min_floor_db':floor,'board_worst_max_ceiling_db':mx[ix].max()+interp.max()+2.e-12,
             'n_distinct_worst':len(set(worst[ix])),'max_witness_id':worst[ix][np.argmax(mx[ix])],
             'n_spans_gt_005':np.sum(spans>.005),'n_spans_gt_05':np.sum(spans>.05),
             'mean_span_db':np.mean(spans),'median_span_db':np.median(spans),'p95_span_db':np.quantile(spans,.95),
             'max_span_db':max(spans),'max_span_id':np.argmax(spans)+1,
             'mean_interpolation_db':float(interp.mean()),'maximum_route_interpolation_db':max(interp),
             'worst_or_p95_lipschitz_db':slopes*STEP/2}
            stats.append(row)
    return rows,plots,stats,output

def contrasts(lev,kept,tag,ref,pairs):
    rows=[];ids=sorted(pairs)
    for s in SCOPE:
        a=kept[tag][s];b=kept[ref][s]
        for rid in ids:
            if rid==0:
                d=a['a'].mean(axis=0)-b['a'].mean(axis=0)
                avg=a['avg'].mean()-b['avg'].mean()
                eps=a['errors'].mean()+b['errors'].mean()
            else:
                d=a['a'][rid-1]-b['a'][rid-1]
                avg=a['avg'][rid-1]-b['avg'][rid-1]
                eps=a['errors'][rid-1]+b['errors'][rid-1]
            for w in SLOPES:
                ix=abs(GRID)<w+1.e-9;r=d[ix]
                rows.append(dict(level=lev,scope=s,board=tag,reference=ref,route_id=rid,range_deg_per_cm=w,
                  nominal_delta_db=d[MID],phase_averaged_power_delta_db=avg,interpolation_db=eps,
                  **extrema(r,ix),always_below_proved=r.max()+eps<0,always_above_proved=r.min()-eps>0,
                  sign_switch_observed=r.min()<0<r.max()))
    return rows

def solve(lev,group,control=False):
    main=read(lev)
    keys=['Z1778','Z2177','Z2188']
    q=None
    if control:
        q=S/'queues'/('phase_window_'+lev+'_'+group)
        q.mkdir(exist_ok=True,parents=True)
        qcontrol(q,0,1024)
    cache=dict(main);tr=[];plots=[];stats=[];kept={};err=[0.,0.,0.]
    if group=='optimized':cache.update(read(lev,group))
    meta=cread(ORIGIN/(group+'_routes.csv'))
    tags=list(dict.fromkeys(a['board'] for a in meta))
    if group=='optimized':
        h=cread(ORIGIN/'history_routes.csv')
        assert [(a['route_id'],a['seq_key']) for a in meta if a['board']=='O0']==[(a['route_id'],a['seq_key']) for a in h if a['board']=='Z1778']
    for tag in tags:
        cases=sorted([a for a in meta if a['board']==tag],key=lambda x:int(x['route_id']))
        rows,sw,out,state=take(cache,cases,lev,tag,q,err)
        tr.extend(rows);plots.extend(sw);stats.extend(out)
        if tag in keys or group=='optimized':kept[tag]=state
        print(utc(),lev,tag,round(out[1]['board_mean_min_db'],6),round(out[1]['board_mean_max_db'],6),
            'worst',out[1]['max_witness_id'],'max span',round(out[1]['max_span_db'],5),'err',err,flush=True)
    if group=='history':
        pairs=[int(r['route_id']) for r in cread(ROOT/'01_geometry_extraction/matched_endpoints.csv')]
        assert len(pairs)==11
        a=contrasts(lev,kept,'Z2177','Z2188',pairs+[0])
    else:a=sum((contrasts(lev,kept,k,'O0',[0]) for k in tags if k!='O0'),[])
    k=lev+'_'+group
    compress(k+'_per_route',tr);compress(k+'_sweep',plots)
    cwrite(ORIGIN/(k+'_board.csv'),stats)
    cwrite(ORIGIN/(k+'_paired.csv'),a)
    jwrite(ORIGIN/(k+'_checks.json'),dict(program=sha(__file__),solver=config(lev),control_deg_per_cm=SLOPES,spacing=STEP,
       paths=len(meta),unique=len(set(x['seq_key'] for x in meta)),entries=len(cache),max_zero_power_diff=err[0],
       max_direct_phase_error=err[1],max_cubature_power_error=err[2],
       direct_phase_records=sum(r['replay_err'] is not None for r in cache.values())))
    read.cache_clear()
if __name__=='__main__':
    x=argparse.ArgumentParser()
    x.add_argument('--level',nargs='+',choices=['h28w','s28w'],default=['h28w','s28w'])
    x.add_argument('--optimized',action='store_true')
    x.add_argument('--control',action='store_true')
    a=x.parse_args()
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    for k in a.level:solve(k,'optimized' if a.optimized else 'history',a.control)
