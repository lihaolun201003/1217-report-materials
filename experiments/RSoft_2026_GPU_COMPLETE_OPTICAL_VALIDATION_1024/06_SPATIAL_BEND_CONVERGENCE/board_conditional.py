"""Conditional board contrasts with measured anchors and shared geometry errors.
This is a sensitivity calculation. No interval is a confidence limit or a convergence certificate.
"""
from aggregate import *
from record import atomic
from dataclasses import dataclass
import csv,gzip,io,json,hashlib,itertools
T=B/'reference_audit';D=T/'conditions'
FROZEN=V/'11_loss_aware_milp/continuous_per_route.csv.gz'
BOARDS=('O0','O1','O2')
PAIRS=(('O2','O0'),('O2','O1'),('O1','O0'))
LIMIT=.005
def routekey(r):return (r['geometry_sha'],r['seq_key'])
def token(x):return hashlib.sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()
def pq(x,p=.95):
    y=sorted(x);k=(len(y)-1)*p;i=int(k)
    return y[i]+(y[min(i+1,len(y)-1)]-y[i])*(k-i)
@dataclass(frozen=True)
class Route:
    k:tuple
    i:int
    pred:float
    added:float
    loss:float
    anchor:str
    @property
    def u(self):return not self.anchor
def verify(pred,seq):
    f=D/'replay.json';src=dict(archive_sha=sha(FROZEN),prediction_sha=sha(T/'predictions.csv'),
           sequences_sha=sha(T/'sequences.csv'),script=sha(Path(__file__)))
    if f.exists() and load(f)['source']==src:return load(f)
    err=defaultdict(list);seen=set()
    with gzip.open(FROZEN,'rt',encoding='utf-8-sig') as stream:
        for r in csv.DictReader(stream):
            b=r['board'];m=r['model']
            if b not in BOARDS or m not in ('dynamic_M','dynamic_F','dynamic_U'):continue
            grid=m[-1];i=int(r['route_id']);sc=r['scope']
            q=seq[b][i]
            assert r['route_hash']==q['geometry_sha'] and (b,grid,sc,i) not in seen
            seen.add((b,grid,sc,i))
            a=pred[q['seq_key'],'variable',grid]
            diff=float(a[sc+'_db'])+.000005*float(q['length_um'])-float(r['model_db'])
            err[grid].append(abs(diff))
    assert len(seen)==18432 and max(max(w) for w in err.values())<1.e-10
    info=dict(source=src,rows=len(seen),peak_replay_error_db={g:max(y) for g,y in err.items()})
    save(f,info);return info
def endpoints(a,e):
    vals=[z.loss for z in a]
    lo=[z.loss-z.u*e for z in a];hi=[z.loss+z.u*e for z in a]
    low=sorted(lo);high=sorted(hi);n=len(a);j=(n-1)*.95
    return dict(mean_db=math.fsum(vals)/n,mean_lo_db=math.fsum(lo)/n,mean_hi_db=math.fsum(hi)/n,
        p95_db=pq(vals),p95_lo_db=pq(lo),p95_hi_db=pq(hi),quantile_floor=low[math.floor(j)],
        quantile_ceil=high[math.ceil(j)],max_db=max(vals),max_lo_db=max(lo),max_hi_db=max(hi))
def maxgap(left,right,e):
    # To maximize the maximum difference, choose a left-row witness, set its unknown
    # residual high, and all others low. Its shared right twin follows it exactly.
    base=max(t.loss-e*t.u for t in right)
    same={t.k:t.loss+e*t.u for t in right}
    return max((t.loss+e*t.u-max(base,same.get(t.k,base)),t.i) for t in left)
def ordered(a,b,e):
    if not a:return True
    return all(x<=y+1.e-14 for x,y in zip(sorted(q.loss+q.u*e for q in a),sorted(q.loss-q.u*e for q in b)))
def compare(a,b,A,B,e):
    ax={q.k:q for q in a};bx={q.k:q for q in b}
    shared=ax.keys()&bx.keys()
    assert len(a)==len(b)==len(ax)==len(bx) and all(abs(ax[t].loss-bx[t].loss)<1.e-11 and ax[t].u==bx[t].u for t in shared)
    l=[v for v in a if v.k not in shared];r=[v for v in b if v.k not in shared]
    c=sum(q.u for q in l)+sum(q.u for q in r)
    n=len(a);mean=A['mean_db']-B['mean_db'];mrad=e*c/n
    hi,i=maxgap(a,b,e);rev,j=maxgap(b,a,e)
    p=A['p95_db']-B['p95_db'];low=A['p95_lo_db']-B['p95_hi_db'];up=A['p95_hi_db']-B['p95_lo_db']
    # A sufficient equality certificate for the interpolated 95th percentile:
    # both pivotal order statistics can only be shared rows, with equal offsets.
    qmin=min(A['quantile_floor'],B['quantile_floor'])
    qmax=max(A['quantile_ceil'],B['quantile_ceil'])
    def side(a):
        return (sum(v.loss+v.u*e<qmin for v in a),sum(v.loss-v.u*e>qmax for v in a))
    coincide=side(l)==side(r) and sum(side(l))==len(l)
    if coincide:low=up=0.
    elif ordered(l,r,e):up=min(0.,up)
    elif ordered(r,l,e):low=max(0.,low)
    delta=A['max_db']-B['max_db']
    assert -rev-1.e-10<=delta<=hi+1.e-10 and low-1.e-10<=p<=up+1.e-10
    return dict(shared_geometries=len(shared),changed_each=len(l),unknown_disjoint=c,
        mean_delta_db=mean,mean_lo_db=mean-mrad,mean_hi_db=mean+mrad,
        mean_sign_stable=abs(mean)>mrad+1.e-14,mean_tie_radius_db=abs(mean)*n/c if c else None,
        p95_delta_db=p,p95_lo_db=low,p95_hi_db=up,p95_shared_equal=coincide,
        p95_sign_stable=up<0 or low>0,max_delta_db=delta,max_lo_db=-rev,max_hi_db=hi,
        max_sign_stable=hi<-1e-14 or -rev>1e-14,max_low_right_witness=j,max_high_left_witness=i)
def projected(q,e):
    high=max(v.loss for v in q);current=max(q,key=lambda z:z.loss)
    nominal=next(z for z in q if z.i==610)
    rival=max((z for z in q if z.i!=610),key=lambda z:z.loss)
    alt=[v for v in q if v.i!=610 and nominal.u+v.u>0]
    tie=min(((nominal.loss-t.loss)/(nominal.u+t.u),t.i) for t in alt) if alt else None
    ceiling=max(v.loss-e*v.u for v in q)
    candidates=[z for z in q if z.loss+e*z.u>=ceiling-1.e-13]
    peak=dict(worst_id=current.i,worst_anchor=bool(current.anchor),n_candidates=len(candidates),
        max_anchored_id=max((v for v in q if v.anchor),key=lambda t:t.loss,default=None),
        route610_db=nominal.loss,route610_measured=bool(nominal.anchor),
        closest_other=rival.i,closest_other_db=rival.loss,route610_minus_other_db=nominal.loss-rival.loss,
        smallest_perturbation_to_unseat_610_db=0. if nominal.loss<=rival.loss else max(0,tie[0]) if tie else None,
        witness_at_tie=rival.i if nominal.loss<=rival.loss else tie[1] if tie else None,
        route610_sole_max_under_stress=nominal.loss-e*nominal.u>max(t.loss+e*t.u for t in q if t.i!=610))
    w=peak.pop('max_anchored_id')
    peak.update(known_worst_route=w.i if w else None,known_worst_loss=w.loss if w else None)
    return peak,[dict(route_id=v.i,nominal_db=v.loss,lower_db=v.loss-e*v.u,upper_db=v.loss+e*v.u,
            anchor=v.anchor,nominal_gap_db=high-v.loss,geometry_sha=v.k[0],seq_key=v.k[1]) for v in candidates]
def gzwrite(path,rows):
    def output(tmp):
        with tmp.open('wb') as fp,gzip.GzipFile(filename='',mode='wb',fileobj=fp,compresslevel=2,mtime=0) as z,io.TextIOWrapper(z,encoding='utf8',newline='') as g:
            wr=csv.DictWriter(g,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
    atomic(path,output)
def update():
    if not (T/'observations.csv').exists():return
    D.mkdir(exist_ok=True,parents=True)
    stamp=dict(observations=sha(T/'observations.csv'),proof=sha(T/'proof.json'),
               post=sha(Path(__file__)),ruler_post=sha(P/'ruler_post.py'))
    f=D/'status.json'
    if f.exists() and load(f)['source']==stamp and all((D/k).exists() for k in ('summary.csv','contrasts.csv','per_route.csv.gz','candidates.csv','empirical.csv')):return
    seq={b:{} for b in BOARDS}
    for x in read(T/'sequences.csv'):
        if x['board'] in BOARDS:seq[x['board']][int(x['route_id'])]=x
    assert all(len(q)==1024 and set(q)==set(range(1,1025)) for q in seq.values())
    pred={(r['seq_key'],r['model'],r['grid']):r for r in read(T/'predictions.csv')}
    proof=verify(pred,seq)
    valid=[z for z in read(T/'observations.csv') if z['metering_ok']=='True']
    summary=[];pairs=[];roster=[];peaks=[];emp=[]
    for model,grid,scope in itertools.product(('variable','fixed'),('M','F','U'),SC):
        group=dict(model=model,grid=grid,scope=scope)
        subset=[z for z in valid if all(z[k]==v for k,v in group.items())]
        anchor=defaultdict(list)
        for v in subset:
            if v['version']=='2026':anchor[routekey(v)].append(v)
        trusted={};conflict=0
        for k,v in anchor.items():
            if len({z['monitor_sha'] for z in v})>1 or len({z['ruler_sha'] for z in v})>1:
                conflict+=1
                continue
            trusted[k]=v[0]
        evidence={(v['version'],v['monitor_sha'],v['ruler_sha']):v for v in subset}
        best=max(evidence.values(),key=lambda r:abs(float(r['model_minus_native_db'])),default=None)
        emax=abs(float(best['model_minus_native_db'])) if best else 0.
        emp.append(dict(**group,observations=len(evidence),current=sum(x[0]=='2026' for x in evidence),
            conflicting_anchors=conflict,max_observed_db=emax if best else None,stress_db=max(emax,LIMIT),
            extreme_board=best['board'] if best else None,extreme_route=best['route_id'] if best else None,
            extreme_version=best['version'] if best else None,extreme_monitor=best['monitor_sha'] if best else None))
        data={}
        for board in BOARDS:
            a=[]
            for i,g in sorted(seq[board].items()):
                u=pred[g['seq_key'],model,grid]
                alpha=.000005*float(g['length_um']);raw=float(u[scope+'_db'])
                measured=trusted.get(routekey(g))
                current=float(measured['native_excess_db']) if measured else raw
                h=measured['monitor_sha'] if measured else ''
                a.append(Route(routekey(g),i,raw+alpha,alpha,current+alpha,h))
                roster.append(dict(**group,board=board,route_id=i,geometry_sha=g['geometry_sha'],seq_key=g['seq_key'],
                        length_um=g['length_um'],nominal_propagation_db=alpha,forecast_excess_db=raw,
                        measured_excess_db=current if h else None,forecast_total_db=raw+alpha,conditional_total_db=current+alpha,
                        scope_anchor_2026=bool(h),source_board=measured['board'] if h else None,
                        source_route=measured['route_id'] if h else None,source_sha=h))
            data[board]=a
        for scenario,e in [('reference_005',LIMIT),('max_seen',max(LIMIT,emax))]:
            curves={}
            tag=dict(**group,scenario=scenario,epsilon_db=e)
            for b,a in data.items():
                y=endpoints(a,e);curves[b]=y
                shape,candidates=projected(a,e)
                summary.append(dict(**tag,board=b,anchors=sum(bool(z.anchor) for z in a),
                    unmodified_mean_db=math.fsum(q.pred for q in a)/len(a),
                    unmodified_p95_db=pq(q.pred for q in a),unmodified_max_db=max(q.pred for q in a),
                    unmodified_peak=max(a,key=lambda q:q.pred).i,**y,**shape))
                peaks.extend(dict(**tag,board=b,**v) for v in candidates)
            for left,right in PAIRS:
                a,b=data[left],data[right]
                z=compare(a,b,curves[left],curves[right],e)
                pairs.append(dict(**tag,left=left,right=right,left_anchors=sum(not v.u for v in a),
                    right_anchors=sum(not v.u for v in b),unmodified_mean_delta_db=(math.fsum(v.pred for v in a)-math.fsum(v.pred for v in b))/len(a),
                    unmodified_max_delta_db=max(v.pred for v in a)-max(v.pred for v in b),**z))
    assert len(summary)==len(pairs)==72 and len(roster)==36864 and len(emp)==12
    gzwrite(D/'per_route.csv.gz',roster)
    for name,data in [('summary',summary),('contrasts',pairs),('candidates',peaks),('empirical',emp)]:table(D/(name+'.csv'),data)
    save(f,dict(source=stamp,observed_values_held_fixed=True,absolute_convergence=False,prior_replay=proof,
        rows=len(roster),pairs=len(pairs),sensitivity_scenarios=['reference_005','max_seen'],
        assumptions=['Only exact geometry-plus-sequence matches can share the same additive unknown in a paired comparison.',
        'Only 2026 readouts with verified metering on this grid anchor an otherwise unmodified forecast. Other grids are separate.',
        'The geometric length is charged once at 0.05 dB/cm. Numerical leads are excluded.',
        'Each unspecified error may vary within a symmetric interval. The maximum observed residual is a sensitivity scale across versions. It is not a statistical limit.',
        'Mean and maximum comparison intervals are sharp for these assumptions. P95 uses monotonic endpoint bounds, tightened by common pivot and order tests.',
        'Model, mesh, wavelength, uncollected modes and uncertain receivers are outside these intervals.']))
if __name__=='__main__':update()
