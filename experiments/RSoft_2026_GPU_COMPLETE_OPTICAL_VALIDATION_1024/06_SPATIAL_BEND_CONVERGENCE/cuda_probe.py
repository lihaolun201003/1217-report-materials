"""Backend verification, with archived sequential SciPy CPU fields as the witness."""
import sys,os,time
from pathlib import Path
from prepare_migration import P,R,V,sha,queue
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import save,load
C=P/'cuda'
CASES={'209_add':('mech_209_F_add',10.649),'421_dx':('mech_421_F_dx',10.651)}
def prepare():
    from prepare_kbar import frozen
    jobs=[]
    for label,(source,priority) in CASES.items():
        out=C/('check_'+label);out.mkdir(parents=True,exist_ok=True)
        parent=P/'numeric'/source;task=load(parent/'task.json')
        assert task['state']=='COMPLETED' and task['rc']==0
        obj,=load(parent/'complete.json')['items']
        x,=load(parent/'input.json')['items']
        trace='trace_'+x['key']+'.npz'
        assert x['key']==obj['key'] and x['trace'] and obj['sha256']==task['outputs'][obj['path']]
        names=['input.json','complete.json','task.json',trace,obj['path']]
        names_sha={k:sha(parent/k) for k in names}
        assert all(names_sha[k]==task['outputs'][k] for k in ('complete.json',trace,obj['path']))
        assert names_sha['input.json']==task['inputs']['input.json']
        q=dict(label=label,source=parent.relative_to(R).as_posix(),host=task['id'],input_key=x['key'],trace=trace,answer=obj['path'],
             source_sha=names_sha,code=sha(Path(__file__)),kernel=sha(P/'cuda_bpm.py'),
             purpose='Validate full-domain FFT backend and timing against complete CPU trajectories. No new device data point.',
             gates=dict(db=1.e-8,complex_amplitude=1.e-8,power=1.e-8,profile=1.e-8,terminal_l2=1.e-8,
                 output_phase_deg=1.e-5,reference_amplitude=1.e-8,minimum_phase_power=1.e-6))
        frozen(out/'input.json',q)
        jobs.append(dict(id='bfit_cuda_check_'+label,lane='gpu',cmd=['python','-B','../../cuda_probe.py','run'],
             cwd=out.relative_to(R).as_posix(),priority=priority,threads=1,ram=1150,vram=950,timeout=3600,
             deps=[task['id']],expects=['answer.json','device.json','trajectory.npz','receipt.json'],
             gpu_limit=2,group='cudaBPM',limit=1,precision_requested='complex128',model='split-step Fourier',native=False))
    queue(P/'83_cuda_check.queue.jsonl',jobs)
def run():
    t0=time.monotonic();d=Path.cwd();assert d.parent==C
    body=load(d/'input.json')
    assert body['code']==sha(Path(__file__)) and body['kernel']==sha(P/'cuda_bpm.py')
    host=R/body['source']
    assert all(sha(host/k)==value for k,value in body['source_sha'].items())
    raw=load(host/'input.json');job,=raw['items']
    assert all(sha(V/'scripts'/k)==v for k,v in raw['source'].items())
    cpu=load(host/body['answer']);assert cpu['verified'] and cpu['key']==job['key']==body['input_key']
    from cuda_bpm import propagate
    import numpy as np
    result,archive,device=propagate(job['cfg'],job['seq'],profiles=True,extra=body['label'])
    save(d/'answer.json',result);save(d/'device.json',device)
    np.savez_compressed(d/'trajectory.npz',**archive)
    expected=cpu['raw'];g=body['gates'];errors={}
    with np.load(host/body['trace'],allow_pickle=False) as obs:
        X,Y=archive['trace'],obs['trace']
        assert np.array_equal(archive['x_um'],obs['x_um']) and np.array_equal(X[:,:2],Y[:,:2])
        assert np.array_equal(archive['s_um'],obs['s_um'])
        errors['terminal_l2']=float(np.linalg.norm(archive['field']-obs['field']))
        errors['profile']=float(np.max(abs(archive['profile']-obs['profile'])))
        errors['power']=float(np.max(abs(X[:,2:6]-Y[:,2:6])))
        A=X[:,6:9]+1j*X[:,9:12];B=Y[:,6:9]+1j*Y[:,9:12]
        errors['complex_amplitude']=float(np.max(abs(A-B)))
        use=abs(B)**2>=g['minimum_phase_power']
        errors['output_phase_deg']=float(np.max(abs(np.angle(A[use]*B[use].conj(),deg=True))))
    errors['db']=max(abs(result[sc+'_db']-expected[sc+'_db']) for sc in ('fund','guided','window'))
    errors['reference_amplitude']=float(np.max(abs(np.array(result['reference']['amps'])-np.array(expected['reference']['amps']))))
    for name in ['sample','reference']:
        a,b=result[name],expected[name]
        assert a['steps']==b['steps'] and abs(a['length_um']-b['length_um'])<1e-9
        errors['power']=max(errors['power'],*(abs(a[k]-b[k]) for k in ('fund','guided','odd_x','odd_y','window')))
    ok=all(v<=g[k] for k,v in errors.items())
    task=load(host/'task.json');elapsed=time.monotonic()-t0
    receipt=dict(status='PASS' if ok else 'UNCONVERGED',independent=True,backend='CUDA',actual_complex='complex128',
            source_sha=body['source_sha'],host=body['host'],fields_compared=True,stations=len(X),paired_steps=2*device['steps'],
            phase_comparisons=int(use.sum()),limits=g,errors=errors,host_elapsed_s=task['elapsed'],host_compute_s=cpu['elapsed_s'],
            device_propagation_s=device['wall_propagation_s'],device_process_lower_bound_s=elapsed,
            provisional_speedup_upper=task['elapsed']/elapsed,
            outputs={k:sha(d/k) for k in ('input.json','device.json','answer.json','trajectory.npz')})
    save(d/'receipt.json',receipt)
    assert ok,errors
if __name__=='__main__':
    if 'run' in sys.argv:run()
    else:prepare()
