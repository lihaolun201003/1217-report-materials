"""Launch-state sensitivity through complete equal-pose E, F, D and Dhalf devices.

A read-only link to the calibrated historical scalar eigenbasis is allowed.
Every factor is checked against the active transverse operator at runtime and
the first column must reproduce its archived pure fundamental propagation.
"""
from kbar_sem import S,P,R,V,B,sha,queue,load,save,table
from record import read
from pathlib import Path
from datetime import datetime,timezone
from functools import lru_cache
import sys,json,math
Z=B/'modal_pose';SRC=V/'04_parameter_sweep';M=('h28w','s28w')
WEIGHTS=(0.,.001,.005,.01,.02,.05)
def make():
    from prepare_kbar import frozen
    from common import uid
    from sem_check import CONFIGS,encode
    src=['initial.json','adaptive.json','controlled_D.json','controlled_domain.csv','controlled_contrasts.csv',
         'D_feasibility.csv','coherent_h28w.csv','coherent_s28w.csv']
    Z.mkdir(exist_ok=True)
    if (Z/'plan.json').exists():return load(Z/'plan.json')
    arch={k:{q['id']:q for q in read(SRC/('coherent_'+k+'.csv'))} for k in M}
    domain={q['id']:q for q in read(SRC/'controlled_domain.csv')}
    initial=load(SRC/'initial.json');adaptive=load(SRC/'adaptive.json');D=load(SRC/'controlled_D.json')
    dev=initial|adaptive|D
    assert len(dev)==244 and all(dev.keys()==s.keys() for s in arch.values())
    labels={k:encode(CONFIGS[k]) for k in M}
    for k in M:
        ctrl=S/'spectral/controls'/(k+'.json');assert load(ctrl)['identity']==labels[k]
    groups={}
    for name,v in dev.items():
        pair=v['pair'];tag=name[13:];sig='s'+pair
        assert name==sig+tag
        x=dev[sig+'E'];p=x['stats']
        gaps=[math.dist(v['stats'][k],p[k]) for k in ('start_mm','end_mm','t_in','t_out')]
        assert max(gaps)<1.e-8
        case=groups.setdefault(pair,dict(pair=pair,angle_deg=x['theta'],height_um=x['height'],R_mm=x['R'],
             F_run_mm=dev[sig+'F']['run_mm'],F_ratio=dev[sig+'F']['peak_to_through_angle_ratio'],
             origin='initial' if sig+'E' in initial else 'adaptive',arms={}))
        q=dict(name=name,tag=tag,geometry_sha=uid(v),sequence=v['sequence'],sequence_sha=uid(v['sequence']),
             length_mm=v['stats']['length_mm'],pose_max_error=max(gaps),
             local=domain[name]['meets_local_router_conditions']=='True' if tag in ('E','F') else True,archives={})
        for k in M:
            u=arch[k][name];identity=uid([v['sequence'],labels[k]])
            assert u['identity']==identity
            f=S/'spectral/controlled'/k/(identity[:24]+'.json');z=load(f)
            assert sha(f)==u['sample_sha'] and z['id']==identity
            for sc in ('fund','guided'):assert float(u[sc+'_db'])==z['info'][sc+'_db']
            q['archives'][k]=dict(key=identity,sha=u['sample_sha'],fund_db=z['info']['fund_db'],guided_db=z['info']['guided_db'])
        case['arms'][tag]=q
    assert len(groups)==93
    for q in groups.values():
        assert set(q['arms']) in ({'E','F'},{'E','F','D','Dhalf'})
        q['dual_local']=all(q['arms'][t]['local'] for t in ('E','F'))
    assert sum(v['dual_local'] for v in groups.values())==50
    ref=load(B/'terminal_models/28/diagnostics.json')
    assert ref['minimum_overlap']>.998 and ref['max_off_diagonal']<.001
    q=dict(sources={k:sha(SRC/k) for k in src},identities=labels,arms=len(dev),
         sem=sha(V/'scripts/sem.py'),root=sha(V/'scripts/sem_forward.py'),
         labels=groups,weight=list(WEIGHTS),checks=dict(replay_error_db=1.e-6,threshold_db=.005,ratio_bound_tol=1.e-8),
         alignment=sha(B/'terminal_models/28/overlaps.csv'),recorded=datetime.now(timezone.utc).isoformat(),
         principle='Same complex incident vector in both arms. Fixed fraction in the 2-D odd subspace. Compare fundamental and sum of three guided modes independently.',
         objective='F minus E and other paired total dB differences, including 0.005 dB/mm once per arm excluding the leads. Straight separately deembedded per arm with the same modal state.',
         inclusion='Retain all 93 signed pairs. Separately mark 50 dual-local-feasible instances and the sign-mirror groups. No board clearance implied.',
         prior='Only the pure fundamental column was archived. No measured endpoint is used to set witness states.')
    frozen(Z/'plan.json',q)
    return q
def prepare():
    from prepare_kbar import frozen
    q=make()
    ordered=sorted(q['labels'],key=lambda x:(not q['labels'][x]['dual_local'],q['labels'][x]['arms']['E']['length_mm'],x))
    jobs=[]
    for i in range(0,len(ordered),8):
        key=f'batch{i//8:02d}';d=Z/key;d.mkdir(parents=True,exist_ok=True)
        frozen(d/'input.json',dict(anchor=sha(Z/'plan.json'),batch=key,selected=ordered[i:i+8],
                calculation=sha(Path(__file__)),extrema=sha(P/'pose_extrema.py')))
        jobs.append(dict(id='bfit_pose_'+key,lane='num',threads=1,group='efmodal',limit=1,ram=335,timeout=3600,
              cwd=d.relative_to(R).as_posix(),cmd=['python','-B','../../../06_SPATIAL_BEND_CONVERGENCE/pose_operator.py','run'],
              priority=11.82 if i==0 else 19.51+i*.0001,deps=['bfit_pose_batch00'] if i else [],
              expects=['operators.npz','replay.csv','extrema.csv','cache.csv','diagnostics.json']))
    queue(B/'78_modal_pose.queue.jsonl',jobs)
def run():
    d=Path.cwd();assert d.parent==Z
    batch=load(d/'input.json');assert batch['calculation']==sha(Path(__file__)) and batch['anchor']==sha(Z/'plan.json')
    p=load(Z/'plan.json');assert p['sem']==sha(V/'scripts/sem.py') and p['root']==sha(V/'scripts/sem_forward.py')
    assert batch['extrema']==sha(P/'pose_extrema.py')
    sys.path.insert(0,str(V/'scripts'))
    import sem
    from sem_check import CONFIGS,encode
    from sem_forward import root
    from common import uid
    import numpy as np
    from pose_extrema import compute
    sem.CACHE=d/'private_cache'
    c=CONFIGS['s28w'];model=sem.Solver(c,cache=False)
    assert not model.cache and model.work.is_relative_to(d)
    assert all(encode(CONFIGS[k])==p['identities'][k] and c.slug()==CONFIGS[k].slug() for k in M)
    raw=S/'spectral/factors'/c.slug()
    align=B/'terminal_models/28/overlaps.csv';assert sha(align)==p['alignment']
    gauge=np.array([complex(float(q['real']),float(q['imag'])) for q in read(align) if q['sem_mode']==q['native_mode']])
    gauge=gauge/abs(gauge);n=model.n
    basis=model.modes.T*gauge
    checks={};samples=[];matrices={};forecasts=[];probes=[]
    @lru_cache(maxsize=4)
    def factor(key):
        f=raw/(uid(key)[:24]+'.npz')
        with np.load(f,allow_pickle=False) as arr:
            assert tuple(arr['k'])==key
            w,V,U=[arr[k] for k in ('w','V','inv')];info=json.loads(str(arr['info']))
        assert info['eval_residual']<1.e-8 and info['inv_residual']<1.e-7 and info['attenuation_min']>-2.e-12
        if key not in checks:
            H=model.hamiltonian(*key)
            rng=np.random.default_rng(int(uid(key)[:8],16))
            x=rng.normal(size=(n*n,2))+1j*rng.normal(size=(n*n,2))
            x/=np.linalg.norm(x,axis=0)
            er=float(np.linalg.norm(H@(V@x)-V@(w[:,None]*x)))
            iv=float(max(np.linalg.norm(U@(V@x)-x),np.linalg.norm(V@(U@x)-x)))
            assert max(er,iv)<1.e-8
            checks[key]=dict(key=uid(key),path=str(f),sha=sha(f),operator_probe=er,inverse_probe=iv,**info)
        return w,root(w,model.B),V,U
    def apply(L,kx,ky,v):
        key,(a,b)=model.transform(kx,ky)
        lo,hi,U,inv=factor(key)
        modes=inv@v[a,:]
        waves=np.concatenate([np.repeat(x[:,None],3,axis=1) for x in (hi,lo)],axis=1)
        new=(U@(np.exp(1j*waves*L)*modes))[b,:]
        return new
    input_vectors=np.column_stack([basis,basis])
    start=apply(c.lead,0.,0.,input_vectors)
    for label in batch['selected']:
        g=p['labels'][label];banks={}
        for arm,z in g['arms'].items():
            name=z['name'];seq=z['sequence'];L=sum(float(v[0]) for v in seq)
            assert abs(L*.001-z['length_mm'])<1.e-8 and uid(seq)==z['sequence_sha']
            f=start.copy();gain=0.
            for item in [*seq,[100.,0.,0.]]:
                last=f;f=apply(*item,f)
                for sl in (slice(0,3),slice(3,6)):
                    drift=f[:,sl].conj().T@f[:,sl]-last[:,sl].conj().T@last[:,sl]
                    gain=max(gain,float(np.linalg.eigvalsh(drift)[-1]))
            assert gain<1.e-7
            ruler=apply(L+2*c.lead,0.,0.,input_vectors)
            for k,sl in zip(M,[slice(0,3),slice(3,6)]):
                model_exit=f[:,sl];ref=ruler[:,sl]
                T=basis.conj().T@model_exit;U=basis.conj().T@ref
                straight_error=max(np.max(abs(U-np.diag(np.diag(U)))),abs(U[1,1]-U[2,2]))
                assert straight_error<1.e-8 and np.linalg.norm(T,2)<=1+1.e-7
                old=z['archives'][k]
                archive=S/'spectral/controlled'/k/(old['key'][:24]+'.json')
                assert sha(archive)==old['sha']
                legacy=load(archive)['info']
                error=max(abs(legacy[sc+'_db']+10*math.log10(float(np.linalg.norm(T[:i,0])**2/np.linalg.norm(U[:i,0])**2))) for i,sc in [(1,'fund'),(3,'guided')])
                assert error<p['checks']['replay_error_db'],(name,k,error)
                samples.append(dict(pair=label,name=name,method=k,arm=arm,source_sha=old['sha'],length_mm=z['length_mm'],
                   replay_db=error,straight_isotropy=straight_error,max_gain=gain,operator_norm=np.linalg.norm(T,2),
                   total_transmission_fund=float(abs(T[0,0])**2),total_transmission_guided=float(np.linalg.norm(T[:,0])**2),
                   reference_fund=float(abs(U[0,0])**2),reference_odd=float(abs(U[1,1])**2),
                   condition=float(np.linalg.cond(T)),local=z['local']))
                matrices[name+'_'+k]=np.stack([T,U])
                banks[k,arm]=(T,U,z['length_mm'])
        predictions,witness=compute(g,banks,p['weight']);forecasts.extend(predictions);probes.extend(witness)
        print(label,len(checks),len(forecasts),flush=True)
    np.savez_compressed(d/'operators.npz',**matrices)
    table(d/'replay.csv',samples);table(d/'extrema.csv',forecasts);table(d/'cache.csv',checks.values())
    save(d/'diagnostics.json',dict(code=sha(Path(__file__)),extrema=sha(P/'pose_extrema.py'),plan=batch['anchor'],
        selected=batch['selected'],cases=len(samples),forecasts=len(forecasts),factors=len(checks),
        largest_replay_db=max(z['replay_db'] for z in samples),max_kkt=max(probes),
        max_inversion=max(z['inverse_probe'] for z in checks.values()),max_gain=max(z['max_gain'] for z in samples),
        max_action=max(z['operator_probe'] for z in checks.values()),operator_sha=sha(d/'operators.npz')))
if __name__=='__main__':
    if sys.argv[1:]==['queue']:prepare()
    elif sys.argv[1:]==['run']:run()
    else:raise SystemExit('queue|run')
