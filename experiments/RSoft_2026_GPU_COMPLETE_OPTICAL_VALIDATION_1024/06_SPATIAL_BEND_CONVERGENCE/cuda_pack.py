"""Two distinct full-length isolated routes per CUDA process. Each route carries its own matched straight.
Kernel and definition are the already qualified ones. The process reuses only the identical basis
and FFT-plan cache. No optical field, state or partial propagation is shared across route labels.
"""
from pathlib import Path
import sys,os,json,time,math,gc
from cuda_route import qualification,make,sha,queue,save,load,read,table,R,P,B,C,J,REQUIRED,V
D=B/'cuda_pack';N=B/'contrast_O1_O2'
STEPS=('A','B');FILES=('answer.json','device.json','trajectory.npz','arm.json')
GROUPS=('86_cuda_pair_probe','87_cuda_pair_routes')
def planning():
    pairs=read(N/'plan.csv')
    changed={(r['board'],int(r['route_id'])):r['task_id'].removeprefix('bpm_whole_') for r in pairs}
    plans=[]
    for route in (9,614,611,615,568,664,668,3,26,171,415):
        plans.append([('O2_'+str(route)+'_M',changed['O2',route],'changed'),('O1_'+str(route)+'_M',changed['O1',route],'changed')])
    assert {q[1] for row in plans for q in row}=={src for (b,i),src in changed.items() if i!=610}
    primary={int(r['route_id']):r['task_id'].removeprefix('bpm_whole_') for r in read(B/'resume_O2/routes.csv') if r['stage']=='selection'}
    primary[643]='O2_643_M'
    for l,r in ((643,609),(209,421),(833,974),(178,391),(323,197),(741,713),(387,396),(681,707),(519,18),(800,727),(756,678)):
        plans.append([('O2_'+str(i)+'_M',primary[i],'tail' if i==643 else 'sample') for i in (l,r)])
    assert {v[1] for a in plans[11:] for v in a}==set(primary.values())-{'O2_610_M'}
    assert len(plans)==22 and len({q[0] for row in plans for q in row})==44
    return plans
def prepare():
    from prepare_kbar import frozen
    D.mkdir(parents=True,exist_ok=True)
    if (D/'protocol.json').exists():
        print('Batch frozen',sha(D/'protocol.json'));return
    guard=load(J/'qualification.json');assert guard['receipts']==qualification()
    prior={z['physical_key'] for z in read(J/'index.csv')}
    roster={(v['board'],int(v['route_id'])):v for v in read(B/'reference_audit/sequences.csv')}
    index=[];jobs=[];paired=[];keyset=set();same=set()
    for i,row in enumerate(planning()):
        job=f'bfit_cuda_pack_{i:02d}';d=D/f'{i:02d}';d.mkdir(exist_ok=True)
        priority=10.714 if i==0 else round(12.6+.19*(i-1),5)
        arms={}
        for side,(label,source,cohort) in zip(STEPS,row):
            q=make(source);b,z,g=label.split('_')
            assert g==q['grid']=='M' and q['identity'] not in keyset|prior
            x=roster[b,int(z)]
            assert q['source']['geometry']==x['geometry_sha'] and q['source']['sequence']==x['seq_key']
            assert abs(q['nominal_z_um']-200-float(x['length_um']))<1e-7
            keyset.add(q['identity']);same.add(json.dumps([q['cfg'],q['source']['basis']],sort_keys=True))
            arms[side]=dict(label=label,cohort=cohort,definition=q)
            index.append(dict(id=job,arm=side,cohort=cohort,label=label,native_label=source,
                board=b,route_id=z,grid=g,priority=priority,physical_key=q['identity'],geometry=x['geometry_sha'],
                sequence=x['seq_key'],native_case=q['source']['case_sha'],nominal_um=q['nominal_z_um'],
                estimated_steps_device=math.ceil(q['nominal_z_um'])))
        m=dict(id=job,arms=arms,code=sha(Path(__file__)),qualification=sha(J/'qualification.json'),
              reference=sha(J/'protocol.json'),source_plan=sha(N/'plan.csv'),history=sha(B/'O2_selection.csv'))
        frozen(d/'input.json',m)
        pair=[w for w in index if w['id']==job]
        paired.append(dict(id=job,priority=priority,A=pair[0]['label'],B=pair[1]['label'],input_sha=sha(d/'input.json'),
                approximate_paired_steps=sum(2*x['estimated_steps_device'] for x in pair)))
        jobs.append(dict(id=job,lane='gpu',cmd=['python','-B','../../../06_SPATIAL_BEND_CONVERGENCE/cuda_pack.py','run'],
             cwd=d.relative_to(R).as_posix(),priority=priority,threads=1,ram=1200,vram=950,timeout=3600,
             deps=['bfit_cuda_check_'+z for z in REQUIRED]+(['bfit_cuda_pack_00'] if i else []),
             expects=['receipt.json']+[s+'_'+f for s in STEPS for f in FILES],
             gpu_limit=2,group='cudaBPM',limit=1,precision_requested='complex128',model='split-step Fourier',native=False))
    assert len(same)==1 and len(keyset)==44 and len(jobs)==22
    table(D/'index.csv',index);table(D/'groups.csv',paired)
    for stem,a in zip(GROUPS,(jobs[:1],jobs[1:])):queue(B/(stem+'.pending.jsonl'),a)
    frozen(D/'protocol.json',dict(pairs=paired,roster=sha(D/'index.csv'),source=sha(Path(__file__)),
         probes=guard['receipts'],pilot=sha(B/(GROUPS[0]+'.pending.jsonl')),staged=sha(B/(GROUPS[1]+'.pending.jsonl')),
         model='Independent scalar metric-potential complex128 propagation with a fixed carrier of 1.5. Each route and its equal-coordinate straight have identical noninteger step ends and 100 um leads.',
         selection='22 changed arms apart from the two pilot #610 M, remaining 21 frozen primary routes and #643.',
         comparison='Each device and reference starts from a new normalized even eigenmode. Two routes share one operating-system process. No optical state is passed between them.',
         precision='Both trajectory and terminal fields are complex double. Guard uses the two completed CPU versus CUDA trajectory checks.',
         scope='Native M pitch and width. Independent absorbing edge and propagation method. Not a BeamPROP result or a vector crosstalk estimate.'))
    (B/(GROUPS[0]+'.pending.jsonl')).replace(B/(GROUPS[0]+'.queue.jsonl'))
    print('pilot committed',len(index),len(paired))
def verify(d,m):
    f=load(d/'receipt.json');q=load(d/'input.json')
    assert m['state']=='COMPLETED' and m['rc']==0 and not m['missing'] and m['id']==q['id']==f['id']
    assert f['actual_dtype']=='complex128' and f['independent'] and not f['native']
    assert f['code']==sha(Path(__file__))==q['code']
    assert m['outputs']['receipt.json']==sha(d/'receipt.json') and m['inputs']['input.json']==f['input_sha']==sha(d/'input.json')
    assert f['protocol']==sha(D/'protocol.json')
    assert all(m['outputs'][k]==v==sha(d/k) for k,v in f['outputs'].items())
    assert f['reused_mode_shape'] and f['basis_hits_added']>=3 and f['arm_count']==2
    assert f['peak_pool_mib']<900 and f['peak_live_mib']<900
    assert f['arms'][0]['identity']!=f['arms'][1]['identity']
    for side,a in zip(STEPS,f['arms']):
        job=q['arms'][side]['definition'];cfg=job['cfg']
        assert job['identity']==a['identity'] and a['steps']>=job['nominal_z_um']/cfg['ds']-1e-7
        assert abs(a['end_z_um']-job['nominal_z_um'])<1.e-6
        assert a['label']==q['arms'][side]['label'] and a['minimum_overlap']>.995
    return f,q
def release():
    from prepare_kbar import frozen
    pilot=D/'00';m=load(pilot/'task.json');a,q=verify(pilot,m)
    assert m['max_rss_mib']<1200 and all(z['clock_seconds']<360 for z in a['arms'])
    assert (B/(GROUPS[0]+'.queue.jsonl')).exists()
    src=B/(GROUPS[1]+'.pending.jsonl');dst=B/(GROUPS[1]+'.queue.jsonl')
    assert load(D/'protocol.json')['staged']==sha(src if src.exists() else dst)
    frozen(D/'release.json',dict(pilot=sha(pilot/'task.json'),receipt=sha(pilot/'receipt.json'),
         total_s=m['elapsed'],wall_propagation_s=sum(z['compute_s'] for z in a['arms']),
         host_peak_rss_mib=m['max_rss_mib'],peak_tensor_pool_mib=a['peak_pool_mib'],
         cache_mode_hits=a['basis_hits_added'],remaining_groups=21,remaining_arms=42,
         caveat='The elapsed time includes setup, the two split-step propagations with a simultaneous same-length straight each, serialization and queue overhead.'))
    if src.exists():src.replace(dst)
def run():
    d=Path.cwd();assert d.parent==D
    inp=load(d/'input.json');plan=load(D/'protocol.json')
    assert inp['code']==plan['source']==sha(Path(__file__))
    assert plan['probes']==qualification() and sha(J/'qualification.json')==inp['qualification']
    assert inp['source_plan']==sha(N/'plan.csv') and inp['history']==sha(B/'O2_selection.csv')
    i=int(d.name);assert plan['pairs'][i]['input_sha']==sha(d/'input.json')
    assert sha(B/(GROUPS[0 if i==0 else 1]+'.queue.jsonl'))==plan['pilot' if i==0 else 'staged']
    if i:
        assert load(D/'release.json')['receipt']==sha(D/'00/receipt.json')
    from cuda_bpm import propagate,digest
    import numpy as np,torch
    from field import basis,Config
    import postbeam as pb
    arms=[];mode=[];profile=[];start_hits=basis.cache_info().hits
    for side in STEPS:
        t=time.monotonic();item=inp['arms'][side];q=item['definition'];label=item['label']
        assert make(q['label'])==q
        print('BEGIN',side,label,flush=True)
        if arms:assert q['cfg']==inp['arms']['A']['definition']['cfg'] and q['source']['basis']==inp['arms']['A']['definition']['source']['basis']
        result,trace,device=propagate(q['cfg'],q['seq'],profiles=False,extra=label)
        x,_,modes,_,_,_=basis(Config(**q['cfg']))
        assert np.array_equal(trace['x_um'],x) and device['mode_sha']==digest(modes)
        mode.append(device['mode_sha'])
        assert device['source']==q['kernel'] and device['definition']==q['formula']
        assert device['graph'] and not device['tf32'] and device['dtype']=='complex128'
        pb.BASIS=R/q['source']['native_dir']
        projector,area,gram=pb.ortho_projector(tuple(x),tuple(x))
        overlap=projector@modes.reshape(3,-1).T/np.sqrt(area)
        diag=np.diag(overlap);gauge=diag/abs(diag)
        cross=float(np.max(abs(overlap-np.diag(diag))))
        assert min(abs(diag))>.995 and cross<.001
        assert all(abs(result[tag]['length_um']-q['nominal_z_um'])<1.e-6 for tag in ('sample','reference'))
        assert abs(trace['trace'][0,2]-1)<1.e-9 and abs(trace['reference'][0,2]-1)<1.e-9
        assert np.array_equal(trace['trace'][:,:2],trace['reference'][:,:2])
        assert np.all(np.diff(trace['s_um'])>0)
        trace.update(gauge_to_native=gauge,modal_overlap=overlap)
        result.update(length_mm=(q['nominal_z_um']-200)*.001,propagation_db=(q['nominal_z_um']-200)*.000005,
                  minimum_basis_overlap=float(min(abs(diag))),max_basis_mix=cross,gram_deviation=float(gram))
        p=side+'_';save(d/(p+'answer.json'),result);save(d/'device.json',device)
        (d/'device.json').replace(d/(p+'device.json'))
        np.savez_compressed(d/(p+'trajectory.npz'),**trace)
        a=dict(side=side,label=label,cohort=item['cohort'],identity=q['identity'],native_case=q['source']['case_sha'],
             geometry=q['source']['geometry'],sequence=q['source']['sequence'],mode_digest=mode[-1],
             minimum_overlap=result['minimum_basis_overlap'],steps=device['steps'],paired_steps=2*device['steps'],
             samples=len(trace['s_um']),end_z_um=result['sample']['length_um'],setup_s=device['setup_s'],
             compute_s=device['wall_propagation_s'],event_s=device['gpu_event_s'],
             clock_seconds=time.monotonic()-t,setup_hits=basis.cache_info().hits-start_hits,
             outputs={p+f:sha(d/(p+f)) for f in FILES[:-1]})
        save(d/(p+'arm.json'),a);arms.append(a)
        print('END',side,label,'elapsed',round(a['clock_seconds'],2),flush=True)
        del trace,result
        gc.collect()
    assert len(set(mode))==1 and basis.cache_info().hits-start_hits>=3
    save(d/'receipt.json',dict(id=inp['id'],status='PARTIALLY_VALIDATED',actual_dtype='complex128',native=False,independent=True,
        code=sha(Path(__file__)),input_sha=sha(d/'input.json'),protocol=sha(D/'protocol.json'),arms=arms,
        arm_count=len(arms),reused_mode_shape=len(set(mode))==1,basis_hits_added=basis.cache_info().hits-start_hits,
        peak_pool_mib=torch.cuda.max_memory_reserved()/2**20,peak_live_mib=torch.cuda.max_memory_allocated()/2**20,
        outputs={s+'_'+f:sha(d/(s+'_'+f)) for s in STEPS for f in FILES}))
if __name__=='__main__':
    if 'run' in sys.argv:run()
    elif '--prepare' in sys.argv:prepare()
    elif '--release' in sys.argv:release()
