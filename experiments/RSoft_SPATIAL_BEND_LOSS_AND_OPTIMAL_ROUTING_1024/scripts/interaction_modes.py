"""Non-factorizing amplitude and its modal projections at three internal cuts.
Forward and transpose propagations retain all fields including the open region.
Neither of them is a launch of an isolated mode at an internal section.
"""
from common import *
from cluster_check import fraction,engine,read_positions,OUT,HERE
import psutil,traceback
HOME=S/'junction4'/'modal_pair'
Q=S/'queues'/'modal_pair'
TARGETS=[(699,535,542),(432,341,347),(417,341,342),(974,405,404)]
def inputs():
    use={(str(i),str(e)) for i,a,b in TARGETS for e in (a,b)}
    data={(r['source'],r['event']):r for r in read_positions() if r['board']=='G4' and (r['source'],r['event']) in use}
    assert len(data)==len(use)
    return {i:(data[str(i),str(a)],data[str(i),str(b)]) for i,a,b in TARGETS}
def compression(r):
    return {k+'_'+w:float(f(v)) for k,v in r.items() for w,f in [('real',np.real),('imag',np.imag)]}
def resid(e,ff,bb):
    # Kernel is complex symmetric. Each transverse kick/step is composed as
    # Vhalf, F^-1 D F, Vhalf. For the symmetric Fourier kinetic spectrum,
    # transpose reverses order, without conjugating the outgoing coefficients.
    f0,f1=ff.reshape(2,-1);b0,b1=bb.reshape(2,-1)
    C=bb.reshape(2,-1)@ff.reshape(2,-1).T
    product=C[1,0]*C[0,1]/C[0,0]
    diff=C[1,1]-product
    v=f1-C[0,1]/C[0,0]*f0
    w=b1-C[1,0]/C[0,0]*b0
    assert abs(w@v-diff)<2.e-11
    basis=e.mode.reshape(2,-1)
    r=basis@v;t=basis@w
    pieces=np.array([r[0]*t[0],r[1]*t[1],diff-r@t])
    # The exact symmetric decomposition of a difference of powers.
    shares=(pieces*np.conj(C[1,1]+product)).real
    assert abs(shares.sum()-(abs(C[1,1])**2-abs(product)**2))<2.e-11
    signed=-20*math.log10(abs(C[1,1]/product))
    coeff=pieces/product
    return dict(joint_db=-20*math.log10(abs(C[1,1]/C[0,0])),independent_db=-20*math.log10(abs(product/C[0,0])),
       nonadditive_db=signed,incident_norm_a=np.vdot(f1,f1).real,through_amplitude_abs=abs(C[1,1]),
       normalized_odd_abs=abs(coeff[1]),odd_relative_deg=np.angle(coeff[1],deg=True),
       power_excess=float(shares.sum()),power_fund=float(shares[0]),power_odd=float(shares[1]),power_rest=float(shares[2]),
       odd_component_only_db=-20*math.log10(abs(1.+coeff[1])),
       without_odd_db=-20*math.log10(abs(1.+coeff[0]+coeff[2])),
       **compression(dict(c00=C[0,0],c10=C[0,1],c01=C[1,0],c11=C[1,1],factorized=product,
                   residual=diff,projected_fund=pieces[0],projected_odd=pieces[1],rest=pieces[2],forward_odd=r[1],transpose_odd=t[1])))
def experiment(a,b,tier):
    ka=float(a['k1_before'])*.001
    e=engine(tier);cfg=e.cfg
    assert a['source']==b['source'] and a['primary_first']==b['primary_last']
    d=1000*(float(b['primary_station_mm'])-float(a['primary_station_mm']))
    assert 0.<d<2000. and all(q['status']=='regular' for q in (a,b))
    left=float(a['half_um']);right=float(b['half_um'])
    length=left+d+right;n=round(length/cfg.ds);h=length/n
    s=(h*(np.arange(n)+.5)-left)[:,None];x=e.x[None,:];y=round(3.5/cfg.dx)
    def arm(q,u):
        g=fraction(s-u,x,ka,q,h,cfg.dx)[0]
        g[:,abs(e.x)<3.5]=0.
        return g
    A=arm(a,0.);B=arm(b,d)
    ia=np.flatnonzero(A.max(axis=1)>1.e-14)[-1]+1
    ib=np.flatnonzero(B.max(axis=1)>1.e-14)[0]
    assert ib>ia+6,(a['source'],ia,ib)
    cuts=np.rint(ia+(ib-ia)*np.array([.25,.5,.75])).astype(int)
    src=1j*(e.k**2*(cfg.ni**2-cfg.no**2))*(1-ka*x)**2*h/(4*e.B)
    free=np.exp(1j*e.kin*h);half=np.exp(e.potential(ka)*(.5*h))
    def split(G,reverse=False):
        indices=range(n-1,cuts[0]-1,-1) if reverse else range(cuts[-1])
        out={}
        f=[e.before.copy(),e.before.copy()]
        for i in indices:
            kick=np.exp(src[0]*G[i])
            for j,field in enumerate(f):
                field*=half
                if j:field[:y]*=kick
                field=e.advance(field,free)
                field*=half
                if j:field[:y]*=kick
                f[j]=field
            station=i if reverse else i+1
            if station in cuts:out[station]=np.stack(f,axis=0)
        return out
    F=split(A);R=split(B,True)
    meta=dict(board='G4',route=int(a['source']),first=int(a['event']),second=int(b['event']),tier=tier,step_um=h,
              separation_um=d,open_interval_start_um=ia*h-left,open_interval_end_um=ib*h-left,curvature_mm_inv=ka*1000)
    panel=[dict(**meta,cut_um=i*h-left,position=label,**resid(e,F[i],R[i])) for i,label in zip(cuts,['early','center','late'])]
    assert np.ptp([r['nonadditive_db'] for r in panel])<1.e-9
    # Sensitivity only. Insert additional unperturbed primary between A and B.
    # This varies the separation; it does not describe an alternate board.
    mid=cuts[1];z=F[mid].copy();trace=[]
    for delay in range(0,601,2):
        if delay:
            for k in [0,1]:z[k]=e.propagate(z[k],2.,e.potential(ka))
        v=resid(e,z,R[mid])
        trace.append(dict(route=meta['route'],tier=tier,extra_um=delay,**{k:v[k] for k in [
           'nonadditive_db','without_odd_db','odd_component_only_db','power_excess','power_fund','power_odd','power_rest',
           'odd_relative_deg','normalized_odd_abs','forward_odd_real','forward_odd_imag']}))
    assert abs(trace[0]['nonadditive_db']-panel[1]['nonadditive_db'])<1.e-9
    return panel,trace
def collect(rows,trace,strict):
    source={}
    for p in [OUT/'paired_controls.csv',OUT/'tail_controls.csv']:
        if not p.exists():continue
        for v in cread(p):
            if v['board']=='G4' and float(v['extra_um'])==0.:
                source[int(v['source']),int(v['first']),int(v['second']),v['tier']]=v
    metrics=[]
    for i,a,b in TARGETS:
        for t in ['M','F']:
            q=[v for v in rows if v['route']==i and v['tier']==t]
            if not q:continue
            assert len(q)==3
            u=q[1]
            prev=source.get((i,a,b,t))
            if strict:assert prev is not None
            err=None
            if prev:
                y=float(prev['fund_nonadditive_db'])
                err=abs(y-u['nonadditive_db'])
                assert err<1.e-9,(i,t,err)
            z=[v for v in trace if v['route']==i and v['tier']==t]
            assert len(z)==301
            metrics.append(dict(route=i,tier=t,separation_um=u['separation_um'],joint_db=u['joint_db'],independent_db=u['independent_db'],
                nonadditive_db=u['nonadditive_db'],direct_replay_error_db=err,cut_nonadditivity_span_db=np.ptp([v['nonadditive_db'] for v in q]),
                power_excess=u['power_excess'],odd_contribution=u['power_odd'],rest=u['power_rest'],fund=u['power_fund'],
                min_odd_power_effect=min(v['power_odd'] for v in q),max_odd_power_effect=max(v['power_odd'] for v in q),
                odd_relative_deg=u['odd_relative_deg'],without_odd_db=u['without_odd_db'],
                delay_stress_min_db=min(v['nonadditive_db'] for v in z),delay_stress_max_db=max(v['nonadditive_db'] for v in z)))
    if strict:
        assert len(metrics)==8
        cwrite(OUT/'modal_summary.csv',metrics);cwrite(OUT/'modal_cuts.csv',rows);cwrite(OUT/'separation_stress.csv',trace)
    for v in metrics:print('joint',v['route'],v['tier'],np.round([v[k] for k in ['nonadditive_db','power_excess','odd_contribution','rest','without_odd_db']],7),flush=True)
def run(do,strict):
    for p in [HOME,Q,OUT]:p.mkdir(exist_ok=True,parents=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    pair=inputs()
    plan=[(i,t) for t in ['M','F'] for i in pair]
    token=uid([sha(__file__),sha(HERE/'directed.csv.gz'),*[sha(Path(__file__).with_name(f+'.py')) for f in ('cluster_check','junction_sensitivity','planar','field')]])
    if do:jwrite(Q/'plan.json',dict(cases=plan,code=token))
    data=[];tr=[]
    for i,t in plan:
        name=f'{i}_{t}';p=HOME/(name+'.json')
        if not p.exists() and do:
            while True:
                cpu=psutil.cpu_percent(interval=.5);mem=psutil.virtual_memory().available/2**30;disk=shutil.disk_usage(S).free/2**30
                with (Q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,disk,name])
                if cpu<89 and mem>(1.84 if t=='F' else 1.68) and disk>30 and not (Q/'pause').exists():break
                time.sleep(15)
            tic=time.monotonic()
            try:obs,w=experiment(*pair[i],t)
            except Exception:
                jwrite(HOME/(name+'.error.json'),dict(utc=utc(),error=traceback.format_exc()));raise
            jwrite(p,dict(utc=utc(),code=token,elapsed_s=time.monotonic()-tic,observations=obs,stress=w))
            print(utc(),name,round(time.monotonic()-tic,2),obs[1]['nonadditive_db'],obs[1]['power_excess'],obs[1]['power_odd'],flush=True)
        if not p.exists():continue
        z=jread(p);assert z['code']==token
        data+=z['observations'];tr+=z['stress']
        if do:jwrite(Q/'checkpoint.json',dict(utc=utc(),completed=len(data)//3,total=len(plan),failed=[],active=[]))
    collect(data,tr,strict)
if __name__=='__main__':run('--run' in sys.argv,'--final' in sys.argv)

