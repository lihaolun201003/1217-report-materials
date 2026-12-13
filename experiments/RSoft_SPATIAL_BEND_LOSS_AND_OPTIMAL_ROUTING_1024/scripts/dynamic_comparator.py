"""One prespecified update to the beat-only emulation of the numerical solver.
Triggered by Z1778 #116; no physical parameter fitting. Scale the real
straight-guide BPM phase by the linearized reference-k ratio for its current
modal composition. Propagate the full complex field. Never reset modal content.
"""
from common import *
from prospective import routes_to_test,compiled,calibrate,WORK,LEVEL,BASE,ME
from collections import Counter
import psutil
TARGET=BASE/'variable_reference'
PRED=TARGET/'predictions.csv'
DECL=TARGET/'lock.json'
N=1.50375562;K=2*np.pi*N/1.31
def stable():
    paths=[Path(__file__),WORK,BASE/'declaration.json',ME/'straight_beat/calibration.csv',ME/'straight_beat/fraction/predictions.json',
           *[Path(__file__).with_name(v+'.py') for v in ('sem','modal_proxy','prospective')]]
    return {p.relative_to(ROOT).as_posix():sha(p) for p in paths}
def run(s,fn,cal,seq):
    names=list(fn);delta=np.array([2*np.pi/cal[g]['beat_um'] for g in names])
    origin=s.start[:,None]*np.ones(len(names))
    def norm(x):return (abs(x)**2).sum(axis=0)
    snapshots=[];gain=0.
    def step(x,L,kx,ky,monitor=True):
        nonlocal gain
        k,(a,b)=s.transform(kx,ky);w,U,W=s.get(k)
        z=np.column_stack([fn[g](w) for g in names])
        if k==(0.,0.):
            p=abs(s.modes@x)**2
            f=p[1:].sum(axis=0)/p.sum(axis=0)
            assert np.min(f)>=0. and np.max(f)<=1.
            corr=(K-.1*delta)/(K-f*delta)
            z.real*=corr
            if monitor:snapshots.append((L,f,corr))
        y=(U@(np.exp(1j*L*z)*(W@x[a])))[b]
        gain=max(gain,max(norm(y)-norm(x)))
        return y
    v=step(origin,s.c.lead,0.,0.)
    for L,kx,ky in seq:v=step(v,L,kx,ky)
    v=step(v,s.c.lead,0.,0.)
    r=step(origin,2*s.c.lead+sum(q[0] for q in seq),0.,0.,False)
    assert gain<1e-7
    a,b=[abs(s.modes@q)**2 for q in [v,r]]
    assert b[0].min()>.997 and a[0].min()>0 and np.max(a.sum(axis=0)-norm(v))<1.e-8
    return {g:dict(fund_db=-10*np.log10(a[0,j]/b[0,j]),guided_db=-10*np.log10(a[:,j].sum()/b[:,j].sum()),
             snapshots=[[L,p[j],c[j]] for L,p,c in snapshots],max_gain=gain) for j,g in enumerate(names)}
def lock():
    if DECL.exists():
        a=jread(DECL)
        assert a['frozen_inputs']==stable() and a['predictions']==sha(PRED)
        return
    before=utc()
    base=stable();queue=list(routes_to_test());out=[];seen=[]
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    cal=calibrate(['M','F','U']);s,fn=compiled(cal,LEVEL)
    old={(r['board'],int(r['route_id']),r['tier']):r for r in cread(WORK)}
    for e,tiers in queue:
        ans=run(s,fn,cal,e['sequence'])
        for g,data in ans.items():
            r=old[e['tag'],e['id'],g]
            assert r['seq_key']==e['seq_key'] and r['requested_native']==tiers.get(g,'')
            out.append(dict(board=e['tag'],route_id=e['id'],seq_key=e['seq_key'],route_hash=e['route_hash'],
                            tier=g,requested_native=r['requested_native'],old_fund_db=float(r['fund_db']),
                            old_guided_db=float(r['guided_db']),**data))
    assert len(out)==51 and sum(bool(r['requested_native']) for r in out)==26
    cwrite(PRED,out)
    for r in out:
        tier=r['requested_native'];name='L'+r['board']+'_'+str(r['route_id'])
        if tier and list((S/'beam_mode'/name/tier).glob('*/success.json')):seen.append([name,tier])
    mixtures=[p.relative_to(S).as_posix() for p in sorted((S/'fraction_probe').glob('*/*/attempt-*/execution.json'))]
    stamp=dict(start=before,utc=utc(),frozen_inputs=base,predictions=sha(PRED),preexisting=seen,completed_mixture_runs=mixtures,
       rule='Change straight phase only using predicted incident guided odd fraction, at fixed evolution for each straight section.',
       note='Post-hoc algorithm motivated by #116 M after the earlier #610 and #16 M errors. Other uncompleted terminal labels used for prospective comparison. No change to either original lock or v3.')
    jwrite(DECL,stamp)
    print(stamp['utc'],len(out),'states. Completed labels',seen,len(mixtures),'mixes',flush=True)
if __name__=='__main__':lock()
