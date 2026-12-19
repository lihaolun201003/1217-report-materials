"""Independent spectral grid checks for the frozen mixed-state E/F tests."""
from aggregate import *
from prepare_migration import queue
import sys,json
Z=B/'modal_pose';N=Z/'native'
def prepare():
    from prepare_kbar import frozen
    from sem_check import CONFIGS,encode
    tests=load(N/'protocol.json');assert tests['parent']==sha(Z/'plan.json')
    jobs=[]
    for n in (24,32):
        d=Z/f'refine{n}v2';d.mkdir(exist_ok=True)
        tag='s'+str(n)+'w'
        frozen(d/'input.json',dict(dim=n,protocol=sha(N/'protocol.json'),calculation=sha(Path(__file__)),
            gauge=sha(B/'terminal_models'/str(n)/'overlaps.csv'),formula=sha(P/'pose_extrema.py'),
            config=encode(CONFIGS[tag]),scope='All named matched E, F arms and two straight references. Check same launch vectors across 24, 28 and 32.'))
        jobs.append(dict(id='bfit_efm_refine_v2_'+str(n),lane='num',threads=1,group='efmodal',limit=1,ram=565,timeout=1800,
              cwd=d.relative_to(R).as_posix(),cmd=['python','-B','../../../06_SPATIAL_BEND_CONVERGENCE/pose_refine_v2.py','run'],
              priority=14.11+(n-24)*.0001,deps=['bfit_pose_batch00'],
              expects=['operators.npz','kernel.csv','predictions.csv','diagnostics.json']))
    queue(B/'81_efmix_grids_v2.queue.jsonl',jobs)
def run():
    d=Path.cwd();q=load(d/'input.json')
    assert d.parent==Z and q['protocol']==sha(N/'protocol.json') and q['calculation']==sha(Path(__file__))
    assert q['formula']==sha(P/'pose_extrema.py')
    tests=load(N/'protocol.json');assert tests['parent']==sha(Z/'plan.json')
    p=load(Z/'plan.json');assert p['sem']==sha(V/'scripts/sem.py') and p['root']==sha(V/'scripts/sem_forward.py')
    sys.path.insert(0,str(V/'scripts'))
    import sem
    from sem_check import CONFIGS,encode
    from sem_forward import root
    from common import uid
    import numpy as np
    from pose_extrema import direct
    sem.CACHE=d/'private_cache';n=q['dim']
    c=CONFIGS[f's{n}w'];model=sem.Solver(c,cache=False)
    assert not model.cache and model.work.is_relative_to(d)
    assert encode(c)==q['config'] and c.lead==100
    f=B/'terminal_models'/str(n)/'overlaps.csv';assert sha(f)==q['gauge']
    gauge=np.array([complex(float(x['real']),float(x['imag'])) for x in read(f) if x['sem_mode']==x['native_mode']])
    assert np.all(abs(gauge)>.998)
    gauge/=abs(gauge);basis=model.modes.T*gauge
    names=['pure','minus','plus'];amps={k:np.asarray([complex(*pair) for pair in tests['launch'][k]['vector']]) for k in names}
    trials=np.column_stack([amps[k] for k in ('minus','plus')])
    W=np.column_stack([basis,basis@trials])
    modes=(f'h{n}w',f's{n}w');groups=[slice(0,5),slice(5,10)]
    def apply(L,kx,ky,v):
        key,(a,b)=model.transform(kx,ky)
        lo,U,inv=model.get(key);hi=root(lo,model.B)
        modes=inv@v[a,:]
        waves=np.concatenate([np.repeat(x[:,None],5,axis=1) for x in (hi,lo)],axis=1)
        new=(U@(np.exp(1j*waves*L)*modes))[b,:]
        for sl in groups:
            drift=new[:,sl].conj().T@new[:,sl]-v[:,sl].conj().T@v[:,sl]
            assert np.linalg.eigvalsh(drift)[-1]<1e-7
        return new
    source=np.column_stack([W,W]);start=apply(c.lead,0.,0.,source)
    bank={};out=[];linear=[];alignment=[]
    for pair in sorted(set(tests['tests']['minus']+tests['tests']['plus'])):
        g=p['labels'][pair];assert g['dual_local']
        for arm in ('E','F'):
            z=g['arms'][arm];seq=z['sequence'];L=sum(v[0] for v in seq)
            assert abs(L*.001-z['length_mm'])<1.e-8 and uid(seq)==z['sequence_sha']
            v=start.copy()
            for item in [*seq,[100.,0.,0.]]:v=apply(*item,v)
            w=apply(L+2*c.lead,0.,0.,source)
            for method,sl in zip(modes,groups):
                f1,f0=v[:,sl],w[:,sl]
                for f in (f1,f0):
                    linear.append(float(np.linalg.norm(f[:,:3]@trials-f[:,3:])))
                Pmodal=basis.conj().T
                T=Pmodal@f1[:,:3];U=Pmodal@f0[:,:3]
                alignment.append(float(max(np.max(abs(U-np.diag(np.diag(U)))),abs(U[1,1]-U[2,2]))))
                assert np.linalg.norm(T,2)<=1+1.e-7
                bank[z['name']+'_'+method]=np.stack([T,U])
        for name in names:
            if name!='pure' and pair not in tests['tests'][name]:continue
            u=amps[name]
            for method in modes:
                for sc in SC:
                    def measure(arm):
                        a=g['arms'][arm]
                        T,U=bank[a['name']+'_'+method]
                        return direct((T,U,a['length_mm']),sc,u)
                    e=measure('E');f=measure('F');delta=f-e
                    out.append(dict(pair=pair,method=method,dim=n,scope=sc,launch=name,E_total_db=e,F_total_db=f,
                        F_minus_E_total_db=delta,predicted='E_lower' if delta>EPS else ('F_lower' if delta < -EPS else 'unresolved'),
                        input_sha=tests['launch'][name]['incident_sha256']))
    assert max(linear+alignment)<1.e-8
    np.savez(d/'operators.npz',**bank)
    table(d/'predictions.csv',out);table(d/'kernel.csv',model.events)
    save(d/'diagnostics.json',dict(code=q['calculation'],protocol=q['protocol'],count=len(out),kernel_count=len(model.events),
           max_linear_error=max(linear),max_straight_defect=max(alignment),operator_sha=sha(d/'operators.npz'),
           max_eigenvalue_residual=max(v['eval_residual'] for v in model.events),
           max_inverse_residual=max(v['inv_residual'] for v in model.events)))
if __name__=='__main__':
    if 'run' in sys.argv:run()
    else:
        sys.path.insert(0,str(V/'scripts'))
        prepare()
