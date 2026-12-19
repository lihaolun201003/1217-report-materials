"""Full-route CUDA split-step validation with exact per-device and per-ruler fractional steps.
The native mesh is matched in pitch and nominal width only. The boundary,
discrete field basis and carrier law remain independent of BeamPROP.
"""
from pathlib import Path
import sys,time,json,os
from prepare_migration import P,R,V,S,sha,queue
B=R/'07_COMPLETE_ROUTE_PROPAGATION';C=P/'cuda';J=B/'cuda'
sys.path.insert(0,str(R/'17_AUTOMATION'));sys.path.insert(0,str(V/'scripts'))
from record import read,load,save,table
PHASE1=['Z1778_118_M','Z1778_118_U','Z2177_897_F','Z2188_897_F',
        'O0_610_M','O2_610_M','O1_610_M','Z1778_118_F','O0_610_F','O2_610_F','O1_610_F']
REQUIRED=('209_add','421_dx')
def qualification():
    out={}
    for tag in REQUIRED:
        d=C/('check_'+tag);manifest=load(d/'task.json');receipt=load(d/'receipt.json')
        assert manifest['state']=='COMPLETED' and manifest['rc']==0 and receipt['status']=='PASS'
        assert sha(d/'receipt.json')==manifest['outputs']['receipt.json']
        assert all(sha(d/k)==v for k,v in receipt['outputs'].items())
        assert sha(P/'cuda_bpm.py')==load(d/'input.json')['kernel']
        assert all(v<=receipt['limits'][k] for k,v in receipt['errors'].items())
        assert manifest['id']=='bfit_cuda_check_'+tag and receipt['actual_complex']=='complex128'
        out[tag]=dict(receipt=sha(d/'receipt.json'),manifest=sha(d/'task.json'),input_sha=sha(d/'input.json'))
    return out
def make(label):
    from common import uid
    d=B/'jobs'/('whole_'+label);c=load(d/'case.json')
    assert c['id']=='bpm_whole_'+label and c['group']=='whole'
    assert sha(d/'design.ind')==c['design_sha256'] and uid(c['sequence'])==c['sequence_sha256']
    assert all(sha(d/k)==v for k,v in c['basis_sha256'].items())
    r=c['settings'];cfg=dict(dx=r['dx'],ds=r['dz'],half=r['pad'],cap=8.,damp=.09,lead=100.,
        core=7.,ni=1.5065,no=1.5,wave=1.31,law='metric')
    assert abs(sum(v[0] for v in c['sequence'])+200.-r['length_um'])<1.e-6
    source=dict(native_dir=d.relative_to(R).as_posix(),case_sha=sha(d/'case.json'),basis=c['basis_sha256'],
       design_sha=sha(d/'design.ind'),geometry=c['details']['route_sha256'],sequence=c['sequence_sha256'])
    return dict(label=label,grid=c['tier'],cfg=cfg,seq=c['sequence'],identity=uid([c['sequence'],cfg]),
        nominal_z_um=r['length_um'],source=source,code=sha(Path(__file__)),kernel=sha(P/'cuda_bpm.py'),
        formula=sha(V/'scripts/field.py'),overlap=sha(V/'scripts/postbeam.py'))
def prepare():
    from prepare_kbar import frozen
    J.mkdir(exist_ok=True)
    tasks=[];index=[];ids=set()
    for i,label in enumerate(PHASE1):
        d=J/label;d.mkdir(exist_ok=True)
        q=make(label);assert q['identity'] not in ids
        ids.add(q['identity'])
        frozen(d/'input.json',q)
        priority=round(11.79+i*.0001,6)
        k='bfit_cuda_route_'+label
        tasks.append(dict(id=k,lane='gpu',cmd=['python','-B','../../../06_SPATIAL_BEND_CONVERGENCE/cuda_route.py','run'],
             cwd=d.relative_to(R).as_posix(),priority=priority,threads=1,ram=1150,vram=950,timeout=5400,
             deps=['bfit_cuda_check_'+v for v in REQUIRED],expects=['answer.json','device.json','trajectory.npz','receipt.json'],
             gpu_limit=2,group='cudaBPM',limit=1,precision_requested='complex128',model='split-step Fourier',native=False))
        g=q['cfg'];n=round(2*g['half']/g['dx'])
        index.append(dict(id=k,label=label,grid=q['grid'],priority=priority,nominal_z_um=q['nominal_z_um'],
                 pitch_um=g['dx'],step_um=g['ds'],width_um=2*g['half'],transverse_cells=n*n,
                 approx_steps_both_arms=round(2*q['nominal_z_um']/g['ds']),input_sha=sha(d/'input.json'),
                 physical_key=q['identity'],geometry=q['source']['geometry'],sequence=q['source']['sequence']))
    frozen(J/'protocol.json',dict(program=sha(Path(__file__)),kernel=sha(P/'cuda_bpm.py'),rows=index,checks=list(REQUIRED),
         scope='Nominal pitch and window matched to the native grids. Transport a full scalar square-core field without section resets. Independent of native BeamPROP.',
         ruler='Pure even input, equal length after every segment and identical partial steps, same transverse mesh and absorber, zero curvature throughout.',
         limits='Metric potential quadratic in transverse bend offset, constant denominator 1.5, polynomial outer 8 um absorber. Native phase steering and STBC differ. Compare both length rounding and loss.',
         grid='Native M and F pitch 0.25, spacing 1 or 0.5, width 48. U pitch 0.20, spacing 0.5, width 52. Internal samples are end aligned in the continuous geometry, not rescaled.',
         criterion='Absolute difference at most 0.005 dB per observable, report propagation separately, inspect cumulative phase and endpoint row.'))
    table(J/'index.csv',index)
    pending=B/'84_cuda_routes.pending.jsonl';active=B/'84_cuda_routes.queue.jsonl'
    if active.is_file():queue(active,tasks);return
    queue(pending,tasks)
    if '--activate' in sys.argv:
        receipts=qualification()
        frozen(J/'qualification.json',dict(protocol=sha(J/'protocol.json'),receipts=receipts,staged_sha=sha(pending)))
        pending.replace(active)
def run():
    d=Path.cwd();assert d.parent==J
    guard=load(J/'qualification.json')
    assert guard['protocol']==sha(J/'protocol.json') and guard['receipts']==qualification()
    assert guard['staged_sha']==sha(B/'84_cuda_routes.queue.jsonl')
    q=load(d/'input.json');assert q==make(d.name)
    assert sha(d/'input.json')==next(v['input_sha'] for v in load(J/'protocol.json')['rows'] if v['label']==q['label'])
    from cuda_bpm import propagate,digest
    from field import Config,basis
    import numpy as np
    import postbeam as pb
    result,trace,device=propagate(q['cfg'],q['seq'],profiles=False,extra=d.name)
    x,_,modes,_,_,_=basis(Config(**q['cfg']))
    assert np.array_equal(trace['x_um'],x) and device['mode_sha']==digest(modes)
    pb.BASIS=R/q['source']['native_dir']
    projector,area,gram=pb.ortho_projector(tuple(x),tuple(x))
    overlap=projector@modes.reshape(3,-1).T/np.sqrt(area)
    diag=np.diag(overlap);gauge=diag/abs(diag)
    cross=float(np.max(abs(overlap-np.diag(diag))))
    assert min(abs(diag))>.995 and cross<.001
    assert all(abs(result[tag]['length_um']-q['nominal_z_um'])<1.e-6 for tag in ('sample','reference'))
    assert max(abs(result[sc+'_db']) for sc in ('fund','guided','window'))<200
    assert abs(trace['trace'][0,2]-1)<1e-9 and abs(trace['reference'][0,2]-1)<1e-9
    assert np.array_equal(trace['trace'][:,:2],trace['reference'][:,:2])
    assert np.all(np.diff(trace['s_um'])>0)
    trace.update(gauge_to_native=gauge,modal_overlap=overlap)
    result.update(length_mm=(q['nominal_z_um']-200)*.001,propagation_db=(q['nominal_z_um']-200)*.000005,
                  minimum_basis_overlap=float(min(abs(diag))),max_basis_mix=cross,gram_deviation=float(gram))
    save(d/'answer.json',result);save(d/'device.json',device)
    np.savez_compressed(d/'trajectory.npz',**trace)
    receipt=dict(status='PARTIALLY_VALIDATED',independent=True,native=False,backend='CUDA',actual_complex='complex128',
            probes=guard['receipts'],physical_key=q['identity'],geometry=q['source']['geometry'],sequence=q['source']['sequence'],
            source_sha=q['source']['case_sha'],input_sha=sha(d/'input.json'),kernel=q['kernel'],code=q['code'],
            propagation_definition=q['formula'],qualification_sha=sha(J/'qualification.json'),stations=len(trace['s_um']),
            paired_steps=2*device['steps'],nominal_z_um=q['nominal_z_um'],end_z_um=result['sample']['length_um'],
            outputs={k:sha(d/k) for k in ('input.json','device.json','answer.json','trajectory.npz')})
    save(d/'receipt.json',receipt)
if __name__=='__main__':
    if 'run' in sys.argv:run()
    else:prepare()
