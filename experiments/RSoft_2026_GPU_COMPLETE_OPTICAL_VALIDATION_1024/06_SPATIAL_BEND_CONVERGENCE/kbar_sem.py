"""Crossed straight/bend denominator experiments in a shared scalar Galerkin basis.

The historical s/h models use the identical transverse operators, carrying all
complex coefficients at joins. New interventions scale only the real spatial
generator in each chosen section. A fixed carrier contributes a global phase
which cancels from every readout and from within-section modal differences.
"""
from pathlib import Path
import sys,os,json,math
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):os.environ[name]='1'
sys.dont_write_bytecode=True
from prepare_migration import P,R,S,V,sha,queue
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import table,load,save
B=R/'07_COMPLETE_ROUTE_PROPAGATION'
D=P/'kbar/sem'
BASE=S/'spectral'
def source_paths():
    a={'209':P/'jobs/device_128d3afc96369b0500a8_F','421':P/'jobs/device_6ea50494bf4209ca7a7e_F'}
    a.update({'118':B/'jobs/whole_Z1778_118_M'})
    a.update({k+'_610':B/'jobs'/('whole_'+k+'_610_M') for k in ['O0','O1','O2']})
    return a
def registry(n):
    sys.path.insert(0,str(V/'scripts'))
    from sem_check import encode,CONFIGS
    from common import uid
    levels=[f'{prefix}{n}w' for prefix in ('s','h')]
    proof={};inputs={};output=[];modal=[]
    for lev in levels:
        file=BASE/'controls'/(lev+'.json');q=load(file);c=CONFIGS[lev]
        assert q['identity']==encode(c) and q['source']==sha(V/'scripts/sem.py')
        assert len(q['records'])==18 and all(v['passed_reference'] for v in q['records'])
        if lev!='s32w':assert len(q['symmetries'])==7
        code=q['guide'];assert code['nxy']==n and code['residual']<1e-9
        proof[lev]=dict(sha=sha(file),identity=q['identity'],guide=code)
        modal.append(dict(level=lev,dim=n,control_hash=sha(file),identity=q['identity'],symmetry_cases=len(q['symmetries']),**code))
    h=proof[levels[1]]['guide'];s=proof[levels[0]]['guide']
    nmatch=(h['equivalent_neff0']+h['equivalent_neff1'])/2
    assert abs(s['beat_um']*(nmatch/1.5)-h['beat_um'])<1.e-9
    for key,d in source_paths().items():
        q=load(d/'case.json');seq=q['sequence'];seq_key=uid(seq)
        assert q['sequence_sha256']==seq_key and q['basis_sha256']
        inputs[key]=dict(sequence=seq,sequence_sha=seq_key,source=d.relative_to(R).as_posix(),
                    case_hash=sha(d/'case.json'),archives={})
        for lev in levels:
            file=BASE/'results'/lev/(seq_key[:24]+'.json')
            if not file.exists():continue
            z=load(file);assert z['identity']==proof[lev]['identity'] and z['seq_key']==seq_key
            r=z['result'];assert abs(r['length_um']-sum(a[0] for a in seq))<1.e-6
            assert r['maximum_step_gain']<1.e-7
            for sc in ('fund','guided'):
                assert abs(r[sc+'_db']+10*math.log10(r[sc]/r['ref_'+sc]))<1e-9
            inputs[key]['archives'][lev]=sha(file)
            output.append(dict(name=key,level=lev,dim=n,solver='paraxial' if lev.startswith('s') else 'scalar_forward_root',
                source_sha=sha(file),seq_key=seq_key,identity=z['identity'],source=str(file),control_sha=proof[lev]['sha'],
                length_mm=r['length_um']*.001,propagation_db=r['length_um']*.000005,
                fund_total_db=r['fund_db']+r['length_um']*.000005,guided_total_db=r['guided_db']+r['length_um']*.000005,**r))
    return inputs,proof,nmatch,output,modal
def prepare():
    from prepare_kbar import frozen
    jobs=[];replay=[];modal=[]
    lock=load(P/'kbar/predictions.json')
    for i,n in enumerate((24,28,32)):
        d=D/str(n);d.mkdir(parents=True,exist_ok=True)
        inputs,proof,nm,r,g=registry(n);replay.extend(r);modal.extend(g)
        body=dict(n=n,source=inputs,control=proof,nref=dict(lock['nref'],matched=nm),
            crossing={'LL':['low','low'],'LH':['low','high'],'HL':['high','low'],'HH':['high','high'],
                      'mean':['matched','matched'],'root':['root','root']},
            axis='first letter for straight, second for bend, L=low denominator, H=high',
            script_hash=sha(Path(__file__)),sem_hash=sha(V/'scripts/sem.py'),forward_hash=sha(V/'scripts/sem_forward.py'),
            lock=sha(P/'kbar/predictions.json'),legacy_replay_tolerance_db=1.e-6,threshold_db=.005)
        frozen(d/'input.json',body)
        jobs.append(dict(id='bfit_kbar_sem_'+str(n),lane='num',cmd=['python','-B','../../../kbar_sem.py','run'],
             group='kbar05sem',limit=1,priority=11.211+.001*i,threads=1,ram={24:385,28:575,32:845}[n],timeout=3600,
             cwd=d.relative_to(R).as_posix(),deps=[] if not i else ['bfit_kbar_sem_24'],
             expects=['results.csv','sections.csv','controls.csv','diagnostics.json']))
    table(B/'route_reference_models.csv',replay)
    table(P/'kbar/sem_guide_benchmarks.csv',modal)
    queue(P/'73_kbar_sem.queue.jsonl',jobs)
def run():
    d=Path.cwd();assert d.parent==D
    query=load(d/'input.json');n=query['n']
    assert query['script_hash']==sha(Path(__file__))
    assert query['sem_hash']==sha(V/'scripts/sem.py') and query['forward_hash']==sha(V/'scripts/sem_forward.py')
    assert query['lock']==sha(P/'kbar/predictions.json')
    sys.path.insert(0,str(V/'scripts'))
    import sem
    sem.CACHE=d/'private_cache'
    from sem_check import encode,CONFIGS
    from sem_forward import root
    import numpy as np
    targets={q:query['nref'][q] for q in ('low','high','matched')}
    c=CONFIGS[f's{n}w']
    assert c.no==targets['low'] and c.ni==1.5065
    class Scale(sem.Solver):
        def __init__(self,factor):
            self.factor=factor
            super().__init__(c,cache=False)
        def hamiltonian(self,kx,ky,damp=True):
            A=super().hamiltonian(kx,ky,damp)
            if not damp or self.factor==1.:return A
            return A.real*self.factor+1j*A.imag
    models={k:Scale(c.no/v) for k,v in targets.items()}
    low=models['low'];h=low.B
    assert all(not v.cache and v.work.is_relative_to(d) and np.max(abs(v.modes-low.modes))<1e-9 for v in models.values())
    pure=low.beta;forward=root(pure,h)
    nm=(2*h+forward[0]+forward[1])/(2*low.k0)
    assert abs(nm-targets['matched'])<1.e-12
    assert abs((pure[0]-pure[1])*c.no/nm-(forward[0]-forward[1]))<1.e-11
    for lev,p in query['control'].items():
        assert p['identity']==encode(CONFIGS[lev]) and p['sha']==sha(BASE/'controls'/(lev+'.json'))
        evals=forward if lev.startswith('h') else pure
        assert max(abs(evals[j]-p['guide']['beta'+str(j)]) for j in (0,1))<1.e-11
    # Reuse the physical modal basis and the same canonical permutations
    # for every realization, including interventions at consecutive joins.
    class Hybrid(sem.Solver):
        def get(self,k):
            family=self.selector[0 if k==(0.,0.) else 1]
            origin=models['low' if family=='root' else family]
            w,X,Y=origin.get(k)
            return (root(w,h) if family=='root' else w),X,Y
    driver=Hybrid(c,cache=False)
    checks=[]
    for tag,model in models.items():
        a=driver.start+.015*(driver.modes[1]+1j*driver.modes[2])
        v,e=model.apply(421.25,0,1./15000.,a)
        ym,_=model.apply(421.25,0,-1./15000.,a.reshape(n,n)[::-1,:].ravel())
        mirror=float(np.linalg.norm(ym-v.reshape(n,n)[::-1,:].ravel()))
        first,_=model.apply(115.,0,1./15000.,a)
        last,_=model.apply(306.25,0,1./15000.,first)
        compose=float(np.linalg.norm(v-last));assert max(mirror,compose)<1.e-8
        checks.append(dict(reference=tag,d4_mirror=mirror,composition=compose,
            gram_error=float(np.max(abs(model.modes@model.modes.T-np.eye(3))))))
    results=[];segments=[];replays=[]
    for name,request in query['source'].items():
        assert request['case_hash']==sha(R/request['source']/'case.json')
        for variant,pair in query['crossing'].items():
            driver.selector=pair;driver._head=None
            seq=request['sequence'];r=driver.run(seq,detail=True)
            previous=None;err=None
            if variant in ('LL','root'):
                level=('s' if variant=='LL' else 'h')+str(n)+'w'
                if level in request['archives']:
                    file=BASE/'results'/level/(request['sequence_sha'][:24]+'.json')
                    assert sha(file)==request['archives'][level]
                    hist=load(file)['result']
                    err=max(abs(hist[z+'_db']-r[z+'_db']) for z in ('fund','guided','window'))
                    assert err<query['legacy_replay_tolerance_db'],(name,level,err)
                    replays.append(err);previous=sha(file)
            head=dict(name=name,dim=n,case=variant,straight=pair[0],bend=pair[1],seq_key=request['sequence_sha'])
            length=r['length_um']*.001
            results.append(dict(**head,length_mm=length,propagation_db=.005*length,reference_index_matched=nm,
                 fund_total_db=r['fund_db']+.005*length,guided_total_db=r['guided_db']+.005*length,
                 archive_hash=previous,replay_max_error_db=err,
                 **{k:v for k,v in r.items() if k not in ('trace','out','ref','elapsed_s')}))
            for i,z in enumerate(r['trace']):
                g=seq[i-1] if 1<=i<=len(seq) else [c.lead,0.,0.]
                amp=np.asarray(z[6:9])+1j*np.asarray(z[9:12])
                assert abs(abs(amp[0])**2-z[1])<1.e-10
                segments.append(dict(**head,segment=i-1,length_um=g[0],kx=g[1],ky=g[2],z_um=z[0],fund=z[1],guided=z[2],
                         window=z[3],oddX=z[4],oddY=z[5],rel_X_deg=np.angle(amp[1]/amp[0],deg=True) if z[4]>1.e-10 else None,
                         rel_Y_deg=np.angle(amp[2]/amp[0],deg=True) if z[5]>1.e-10 else None))
        print(name,n,'checked',flush=True)
    assert len(replays)>=2 and len(results)==36
    events=[dict(reference=k,**e) for k,m in models.items() for e in m.events]
    table(d/'results.csv',results);table(d/'sections.csv',segments);table(d/'controls.csv',checks)
    save(d/'diagnostics.json',dict(number=len(results),replayed=len(replays),max_error_db=max(replays),
        matched_nref=float(nm),lock=query['lock'],input_sha=sha(d/'input.json'),driver_sha=sha(Path(__file__)),
        operators_n=len(events),max_eval_residual=float(max(q['eval_residual'] for q in events)),
        max_inverse_residual=float(max(q['inv_residual'] for q in events)),min_attenuation=float(min(q['attenuation_min'] for q in events))))
if __name__=='__main__':
    if sys.argv[1:]==['queue']:prepare()
    elif sys.argv[1:]==['run']:run()
    else:raise SystemExit('queue|run')
