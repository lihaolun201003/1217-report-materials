"""Reduced scalar model calibrated to a measured *straight* modal beat only.

Estimate phase sensitivity of the numerical comparator independently of
spatial data. Pass the full retained complex state, including leaky states,
through every join. Only the terminal measurement projects onto guide modes.
This predicts the response of a numerical experiment; it is not the released
finite lookup or a physical precision claim.
"""
from sem import CONFIGS,Solver
from common import *
from sem_check import anchors
from collections import Counter
import psutil,argparse
OUT=ROOT/'07_loss_model_fitting'/'propagator'
REF=ROOT/'06_physical_mechanism'/'straight_beat'
Q=S/'queues'/'modal_proxy'
G=ROOT/'01_geometry_extraction'
SW=ROOT/'04_parameter_sweep'
def calibrate(names):
    data=cread(REF/'calibration.csv')
    calibration={}
    for t in names:
        q=[r for r in data if r['tier']==t]
        assert sorted(r['axis'] for r in q)==['X','Y']
        rate=-mean([float(r['rate_rad_um']) for r in q])
        assert len({r['monitor_sha256'] for r in q})==1 and rate>0
        calibration[t]=dict(beat_um=2*np.pi/rate,dz=float(q[0]['dz']),native_sha256=q[0]['monitor_sha256'])
    return calibration

def compiled(cal,level,write=False):
    s=Solver(CONFIGS[level],cache=True,save_min=1000000)
    k0=s.beta
    fns={};out=[]
    for tier,t in cal.items():
        step=t['dz']
        def cn(w,H=step):
            return 2*np.arctan(w*H/2)/H
        target=2*np.pi/t['beat_um']
        c=cn(k0);scale=target/(c[0]-mean(c[1:]))
        assert .96<=scale<=1.04
        def phase(w,r=scale,fun=cn):
            q=fun(w)
            # Correct phase only. The transverse basis, matched lead, coupling,
            # core profile and absorber strength were not fitted on device data.
            return r*q.real+1j*q.imag
        test=phase(k0)
        assert abs(test[0]-test[1]-target)<1.e-10
        fns[tier]=phase
        out.append(dict(tier=tier,level=level,**t,scale=scale,raw_beat_um=s.info['beat_um'],
                        cn_beat_um=2*np.pi/(c[0]-c[1]),fit_beat_um=2*np.pi/(test[0]-test[1]).real))
    if write:cwrite(OUT/(level+'_calibration.csv'),out)
    return s,fns

def propagate(s,fn,seq):
    names=list(fn)
    def apply(v,L,ax=0.,ay=0.):
        k,(a,b)=s.transform(ax,ay);w,U,W=s.get(k)
        q=np.column_stack([fn[z](w) for z in names])
        assert np.min(q.imag)>-1.e-10
        return (U@(np.exp(1j*L*q)*(W@v[a])))[b]
    def norm(v):return (abs(v)**2).sum(axis=0)
    lead=s.c.lead
    start=np.repeat(s.start[:,None],len(names),axis=1)
    field=apply(start,lead)
    t=2*lead
    err=0.
    for L,a,b in seq:
        before=norm(field)
        field=apply(field,L,a,b)
        t+=L
        err=max(err,max(norm(field)-before))
    field=apply(field,lead)
    ref=apply(start,t)
    p=abs(s.modes@field)**2;q=abs(s.modes@ref)**2
    assert np.min(q[0])>.997 and np.min(p[0])>0 and err<1.e-7
    assert np.max(p.sum(axis=0)-norm(field))<1.e-9
    return {z:dict(fund_db=-10*np.log10(p[0,i]/q[0,i]),guided_db=-10*np.log10(p[:,i].sum()/q[:,i].sum()),
        window_db=-10*np.log10(norm(field)[i]/norm(ref)[i]),ref_fund=q[0,i],step_gain=err,
        length_um=t-2*lead) for i,z in enumerate(names)}

def jobs():
    cases={k:r['sequence'] for k,r in jread(G/'centerlines.json').items() if r['kind']!='traditional'}
    for name in ['initial','adaptive']:
        cases.update({k:r['sequence'] for k,r in jread(SW/(name+'.json')).items()})
    assert len(cases)==359
    return {**anchors(),**cases}
def main(a):
    Q.mkdir(parents=True,exist_ok=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    if a.wait:
        while True:
            if (Q/'stop').exists():return
            if (REF/'calibration.csv').exists() and set(a.tiers).issubset(r['tier'] for r in cread(REF/'calibration.csv')):break
            time.sleep(40)
    cal=calibrate(a.tiers)
    jobs0=jobs()
    total=len(a.levels)*len(jobs0)
    done=0
    for level in a.levels:
        rows=[];s=None
        defs=dict(level=level,calibration=cal,implementation=sha(__file__),config=CONFIGS[level].slug(),sem=sha(Path(__file__).with_name('sem.py')))
        for h,x in jobs0.items():
            code=uid([defs,h,x])
            f=S/'modal_proxy'/level/(code+'.json')
            if f.exists():
                z=jread(f);assert z['id']==h and z['hash']==code
            elif a.run:
                while True:
                    cpu=psutil.cpu_percent(interval=.19)
                    mem=psutil.virtual_memory().available/2**30
                    with (Q/'resource.csv').open('a',newline='') as g:csv.writer(g).writerow([utc(),cpu,mem,done,level,h])
                    if (Q/'stop').exists():return
                    if cpu<89 and mem>(1.6 if level=='s16w' else 1.78) and not (Q/'pause').exists():break
                    time.sleep(10)
                if s is None:s,methods=compiled(cal,level,True)
                tick=time.monotonic()
                data=propagate(s,methods,x)
                z=dict(id=h,hash=code,seq_hash=uid(x),settings=defs,values=data,elapsed_s=time.monotonic()-tick)
                jwrite(f,z)
            else:
                if a.final:raise AssertionError(h)
                continue
            done+=1
            rows.extend([dict(id=h,seq_hash=uid(x),tier=k,level=level,**u,elapsed_s=z['elapsed_s'],record_id=code) for k,u in z['values'].items()])
            if done%10==0 or h==list(jobs0)[-1]:
                print(utc(),level,done,total,h,round(z['elapsed_s'],3),flush=True)
                cwrite(OUT/(level+'_response.csv'),rows)
                jwrite(Q/'checkpoint.json',dict(utc=utc(),total=total,completed=done,active=[],failed=[]))
        if a.final:assert len(rows)==len(jobs0)*len(cal)
        jwrite(OUT/(level+'_configuration.json'),defs)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['run','wait','final']:p.add_argument('--'+k,action='store_true')
    p.add_argument('--levels',nargs='+',default=['s16w','s24w'])
    p.add_argument('--tiers',nargs='+',default=['M','F','U'])
    main(p.parse_args())

