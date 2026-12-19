"""Matched O1 and O2 route 26 split-step tests on either side of the kinetic phase wrap.
Release only through the project dispatcher. No native inputs are modified.
"""
from pathlib import Path
import os,sys,time,gc,math,json
from cuda_route import make,qualification,sha,queue,load,save,table,read,P,B,R,V,J,REQUIRED
from cuda_pack import D as PACK
D=B/'cuda_step';ID='bfit_cuda_step_';SOURCE=B/'contrast_O1_O2'
SPECS=(('50',50),('40',40),('35',35),('30',30))
FILES=('answer.json','device.json','trajectory.npz')
def inputs(name,count):
    from common import uid
    sides={}
    for board in ('O2','O1'):
        tag=board+'_26_M'
        q=make(tag)
        assert q['cfg']['dx']==.25 and q['cfg']['half']==24 and q['cfg']['ds']==1.
        q['original_key']=q['identity'];q['cfg']['ds']=25./count
        q['identity']=uid([q['seq'],q['cfg']]);q['source_grid']='M';q['grid']='step_'+name
        sides[board]=q
    x,y=sides.values()
    assert abs(x['nominal_z_um']-y['nominal_z_um'])<1.e-6 and x['source']['basis']==y['source']['basis']
    assert len(x['seq'])==len(y['seq']) and all(math.dist(a[1:],b[1:])<1e-12 for a,b in zip(x['seq'],y['seq']))
    assert all(max(abs(a[1]),abs(a[2]))<1.e-12 or abs(a[0]-b[0])<1.e-6 for a,b in zip(x['seq'],y['seq']))
    return dict(id=ID+name,code=sha(Path(__file__)),period=count,arms=sides,protocol=sha(PACK/'protocol.json'),
                controls=sha(J/'qualification.json'),prior=sha(SOURCE/'plan.csv'))
def prepare():
    from prepare_kbar import frozen
    if (D/'protocol.json').exists():
        print('Already frozen',sha(D/'protocol.json'));return
    D.mkdir(parents=True,exist_ok=True);rows=[];jobs=[]
    registered=read(PACK/'index.csv')+read(J/'index.csv')
    used={x['physical_key'] for x in registered}
    guard=qualification()
    ref=[q for q in read(PACK/'index.csv') if q['route_id']=='26']
    assert len(ref)==2 and {q['board'] for q in ref}=={'O1','O2'}
    assert len({q['id'] for q in ref})==1
    for i,(name,count) in enumerate(SPECS):
        d=D/name;d.mkdir(exist_ok=True);q=inputs(name,count)
        frozen(d/'input.json',q)
        priority=round(12.8+.19*i,5)
        for b,item in q['arms'].items():
            assert item['identity'] not in used and item['original_key'] in used
            used.add(item['identity']);cfg=item['cfg'];k=2*math.pi*cfg['no']/cfg['wave'];h=cfg['ds']
            rows.append(dict(id=q['id'],board=b,route_id=26,step_um=h,period=count,priority=priority,
              physical_key=item['identity'],geometry=item['source']['geometry'],sequence=item['source']['sequence'],
              predicted_max_kinetic_phase_rad=4*h/(k*cfg['dx']**2),nominal_um=item['nominal_z_um'],
              input_sha=sha(d/'input.json'),m_control=ref[0]['id'],m_key=item['original_key']))
        jobs.append(dict(id=q['id'],lane='gpu',cmd=['python','-B','../../../06_SPATIAL_BEND_CONVERGENCE/cuda_step.py','run'],
             cwd=d.relative_to(R).as_posix(),priority=priority,threads=1,ram=1200,vram=950,timeout=3600,
             deps=['bfit_cuda_check_'+z for z in REQUIRED]+['bfit_cuda_pack_00'],
             expects=['receipt.json']+[s+'_'+f for s in ('O2','O1') for f in FILES],
             gpu_limit=2,group='cudaBPM',limit=1,precision_requested='complex128',model='split-step Fourier',native=False))
    table(D/'index.csv',rows);queue(B/'88_cuda_steps.pending.jsonl',jobs)
    frozen(D/'protocol.json',dict(source=sha(Path(__file__)),script=sha(P/'cuda_bpm.py'),qualification=guard,
            prior=sha(PACK/'protocol.json'),index=sha(D/'index.csv'),queue=sha(B/'88_cuda_steps.pending.jsonl'),
            controls=ref,steps=[25./count for name,count in SPECS]+[1.],
            scope='Isolated scalar 7 um square cores. Full paired fields on a 192 x 192 grid at dx=dy=0.25 um with the same outer 8 um taper. Only the maximum axial step is changed.',
            reference='Every propagation has its own pure even straight with identical lead, segment ends, step pattern and terminal sample.',
            motivation='The O1 and O2 versions of 26 keep the same total length and curvature sequence but redistribute straight lengths. Local propagation and bend costs cancel.',
            hypothesis='The largest magnitude of the finite-difference free kinetic symbol is 4/(k0*n0*dx^2). A single split step exp(i*K*ds) admits a near-resonant extra Fourier shell when (|K|max + beta_f)*ds exceeds 2*pi. Presence of that shell alone cannot identify the magnitude or prove causation.',
            diagnostics='Read raw and normalized losses, reference drift, terminal complex fields, spectra around the one-cycle shell, end-plane variations and phase-aligned adjacent differences. Use the finest tested step as a numerical comparator only.'))
    (B/'88_cuda_steps.pending.jsonl').replace(B/'88_cuda_steps.queue.jsonl')
    print('committed',len(jobs),'pairs')
def run():
    d=Path.cwd();assert d.parent==D
    q=load(d/'input.json');p=load(D/'protocol.json')
    assert q==inputs(d.name,q['period']) and p['source']==sha(Path(__file__)) and p['script']==sha(P/'cuda_bpm.py')
    assert p['qualification']==qualification() and p['queue']==sha(B/'88_cuda_steps.queue.jsonl') and p['index']==sha(D/'index.csv')
    assert sha(d/'input.json')==next(v['input_sha'] for v in read(D/'index.csv') if v['id']==q['id'])
    from cuda_bpm import propagate,digest
    import numpy as np,torch
    from field import Config,basis
    import postbeam as pb
    results=[];modes_expected=set();begin=basis.cache_info().hits
    for b in ('O2','O1'):
        item=q['arms'][b];start=time.monotonic();cfg=item['cfg'];pfx=b+'_'
        print('BEGIN',b,cfg['ds'],flush=True)
        result,trace,device=propagate(cfg,item['seq'],profiles=False,extra=b+'_26_step_'+d.name)
        x,_,modes,_,_,_=basis(Config(**cfg))
        assert device['source']==item['kernel'] and device['definition']==item['formula']
        assert device['mode_sha']==digest(modes) and device['period']==q['period'] and device['dtype']=='complex128'
        assert np.array_equal(trace['x_um'],x) and not device['tf32'] and device['graph']
        assert np.array_equal(trace['trace'][:,:2],trace['reference'][:,:2]) and np.all(np.diff(trace['s_um'])>0)
        assert abs(trace['trace'][0,2]-1)<1.e-9 and abs(trace['reference'][0,2]-1)<1.e-9
        assert all(abs(result[tag]['length_um']-item['nominal_z_um'])<1.e-6 for tag in ('sample','reference'))
        modes_expected.add(device['mode_sha']);pb.BASIS=R/item['source']['native_dir']
        proj,area,gram=pb.ortho_projector(tuple(x),tuple(x))
        overlap=proj@modes.reshape(3,-1).T/np.sqrt(area);diag=np.diag(overlap)
        mix=float(np.max(abs(overlap-np.diag(diag))))
        assert min(abs(diag))>.995 and mix<.001
        trace.update(gauge_to_native=diag/abs(diag),modal_overlap=overlap)
        result.update(length_mm=(item['nominal_z_um']-200)*.001,propagation_db=(item['nominal_z_um']-200)*.000005,
                      minimum_basis_overlap=float(min(abs(diag))),max_basis_mix=mix,gram_deviation=float(gram))
        save(d/(pfx+'answer.json'),result);save(d/'device.json',device)
        (d/'device.json').replace(d/(pfx+'device.json'))
        np.savez_compressed(d/(pfx+'trajectory.npz'),**trace)
        results.append(dict(board=b,geometry=item['source']['geometry'],sequence=item['source']['sequence'],
             physical_key=item['identity'],elapsed=time.monotonic()-start,arms=2,samples=len(trace['s_um']),
             n_steps=device['steps'],terminal_um=trace['s_um'][-1],compute_s=device['wall_propagation_s']))
        print('END',b,'wall_s',round(results[-1]['elapsed'],3),flush=True)
        del trace,result;gc.collect()
    assert len(modes_expected)==1 and basis.cache_info().hits-begin>=3
    save(d/'receipt.json',dict(id=q['id'],status='PARTIALLY_VALIDATED',dtype='complex128',native=False,
         input_sha=sha(d/'input.json'),protocol=sha(D/'protocol.json'),source=sha(Path(__file__)),
         outputs={b+'_'+f:sha(d/(b+'_'+f)) for b in ('O2','O1') for f in FILES},arms=results,
         hits=basis.cache_info().hits-begin,peak_pool_mib=torch.cuda.max_memory_reserved()/2**20,
         peak_live_mib=torch.cuda.max_memory_allocated()/2**20))
if __name__=='__main__':
    if 'run' in sys.argv:run()
    elif '--prepare' in sys.argv:prepare()
