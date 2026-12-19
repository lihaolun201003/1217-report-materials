"""Locked independent scalar mesh comparisons on actual routes.
A single route and its own equal-arclength reference per dispatcher allocation.
"""
from pathlib import Path
import sys,os,math,json,time
from cuda_route import make,qualification,sha,queue,load,save,table,read,P,B,R,V,J,REQUIRED
from cuda_pack import D as PACK
from cuda_step import D as STEP
D=B/'cuda_grid';NAME='bfit_cuda_grid_'
GRIDS={'M':(.25,1.,24.),'F':(.25,.5,24.),'U':(.20,.50,26.),'F25':(.25,.25,24.),
       'X20':(.20,.25,24.),'U25':(.20,.25,26.),'U375':(.20,.375,26.),
       'X16':(.16,.25,24.),'W30':(.20,.25,30.)}
MAIN=('Z1778_118','O2_610','O2_26')
OTHER=('O1_26','Z2188_897','O2_391','O2_833')
CONTRASTS=(('F','F25','step'),('U','U375','step'),('U375','U25','step'),
           ('F25','X20','pitch'),('X20','X16','pitch'),('X20','U25','window'),
           ('U25','W30','window'))
def native_name(route):
    if route=='Z2188_897':return route+'_F'
    return route+'_M'
def definition(route,grid):
    from common import uid
    q=make(native_name(route));dx,h,w=GRIDS[grid]
    assert int(w)==w
    q['grid']=grid;q['cfg'].update(dx=dx,ds=h,half=int(w))
    q['label']=route+'_'+grid;q['identity']=uid([q['seq'],q['cfg']]);q['producer']=sha(Path(__file__))
    assert abs(2*w/dx-round(2*w/dx))<1.e-9 and q['cfg']['cap']==8
    q.update(route=route,explicit_profiles=True,approved_sha=sha(J/'qualification.json'))
    return q
def prior():
    lookup={}
    for file,root in [(J/'index.csv',J),(PACK/'index.csv',PACK),(STEP/'index.csv',STEP)]:
        for r in read(file):
            k=r['physical_key']
            if root==J:
                folder=root/r['label'];prefix=''
            elif root==PACK:
                folder=root/r['id'].split('_')[-1];prefix=r['arm']+'_'
            else:
                folder=root/r['id'].split('_')[-1];prefix=r['board']+'_'
            assert k not in lookup
            lookup[k]=dict(id=r['id'],prefix=prefix,cwd=folder.relative_to(R).as_posix(),input_sha=sha(folder/'input.json'))
    return lookup
def prepare():
    from prepare_kbar import frozen
    if (D/'protocol.json').exists():
        print('Already frozen',sha(D/'protocol.json'));return
    D.mkdir(parents=True,exist_ok=True)
    keys=prior();rows=[];jobs=[];seen=set();ids=[]
    plan=[(route,grid) for grid in ('F','U','U25','X20','F25','U375','X16','W30','M') for route in MAIN]
    plan.extend((route,grid) for grid in ('F','U','U25','M') for route in OTHER if (route,grid)!=('Z2188_897','M'))
    for route,g in plan:
        q=definition(route,g);cfg=q['cfg'];key=q['identity'];board,i=route.split('_')
        assert key not in seen
        seen.add(key)
        just=key not in keys
        priority=None
        if just:
            d=D/q['label'];d.mkdir(exist_ok=True)
            frozen(d/'input.json',q)
            priority=round(13.2+.095*len(jobs),5)
            e=dict(id=NAME+q['label'],prefix='',cwd=d.relative_to(R).as_posix(),input_sha=sha(d/'input.json'))
            jobs.append(dict(id=e['id'],lane='gpu',cmd=['python','-B','../../../06_SPATIAL_BEND_CONVERGENCE/cuda_grid.py','run'],
                cwd=e['cwd'],priority=priority,threads=1,ram=1450,vram=1150,timeout=7200,
                deps=['bfit_cuda_check_'+v for v in REQUIRED]+['bfit_cuda_pack_00'],
                expects=['answer.json','device.json','trajectory.npz','modes.npz','receipt.json'],
                gpu_limit=2,group='cudaBPM',limit=1,precision_requested='complex128',model='split-step Fourier mesh control',native=False))
            ids.append(e['id'])
        else:e=keys[key]
        n=round(2*cfg['half']/cfg['dx']);nst=math.ceil(q['nominal_z_um']/cfg['ds'])
        rows.append(dict(**e,board=board,route_id=i,route=route,label=q['label'],grid=g,designated=route in MAIN,
               new_case=just,priority=priority,physical_key=key,geometry=q['source']['geometry'],sequence=q['source']['sequence'],
               nominal_um=q['nominal_z_um'],n=n,dx_um=cfg['dx'],ds_um=cfg['ds'],half_um=cfg['half'],cap_um=cfg['cap'],
               m_equivalent_steps=nst*(n/192.)**2*math.log2(n)/math.log2(192),approximate_steps_either_arm=nst))
    assert len(rows)==len(seen)==42 and len(jobs)==30
    checks=[]
    for a,b,dimension in CONTRASTS:
        before=GRIDS[a];after=GRIDS[b]
        assert [i for i,(v,w) in enumerate(zip(before,after)) if v!=w]==[dict(pitch=0,step=1,window=2)[dimension]]
        checks.append(dict(coarse=a,fine=b,dimension=dimension,before=before,after=after))
    table(D/'index.csv',rows)
    pending=B/'90_cuda_grid.pending.jsonl';queue(pending,jobs)
    frozen(D/'protocol.json',dict(code=sha(Path(__file__)),kernel=sha(P/'cuda_bpm.py'),operator=sha(V/'scripts/field.py'),
          controls=qualification(),jobs=ids,queue=sha(pending),index=sha(D/'index.csv'),created=time.time(),
          grids=GRIDS,primary=MAIN,other=OTHER,single_factor=checks,new_jobs=len(jobs),prior_reused=len(rows)-len(jobs),
          labels='M, F and U match nominal native pitches and widths. Other labels denote numerical tests and are not native grid identifiers.',
          center='Intensity centroid in the moving transverse frame in micrometers. Use direct marginal profiles at common physical interfaces when both jobs stored them. Compare all end planes directly. Three-mode reconstructed centroids are separate.',
          field='Keep complex endpoint fields, relative phases, modal powers, both marginal intensities and their sampled z coordinates. Same shift and step pattern for the paired straight.',
          single_factor_note='Pitch, step and clear transverse half-width are varied one parameter at a time. The outer 8 um taper remains fixed. Distinguish native STBC and mode projection.',
          checks=dict(user_loss_tolerance_db=.005,modal_power_scale=1-10**(-.005/10),
                    center_stress_um=[.02,.05,.10],primary_center_comparison_um=.05,
                    absolute_passive_growth_limit=5.e-9,low_mode_floor=1.e-6),
          limitations='The modal scale is 0.005 dB at unit power. The middle centroid sensitivity is one quarter of 0.20 um, and the other two are stress tests. These screens are additional diagnostics, not device acceptance rules or substitutes for convergence.',
          candidate='The 0.20 um, 0.25 um, half-window 26 um point is a candidate, pending its immediate pitch, window and step comparisons and true-route evidence. A carrier wrap warning is kept separate from observed errors.',
          resource=dict(group='cudaBPM',limit=1,host_mib=1450,vram_mib=1150,gpu_limit=2)))
    print('grid tasks',len(jobs),'reused',len(rows)-len(jobs),'weighted steps',round(sum(v['m_equivalent_steps'] for v in rows if v['new_case'])))
    pending.replace(B/'90_cuda_grid.queue.jsonl')
def run():
    d=Path.cwd();assert d.parent==D
    q=load(d/'input.json');plan=load(D/'protocol.json')
    assert plan['queue']==sha(B/'90_cuda_grid.queue.jsonl') and plan['index']==sha(D/'index.csv')
    assert plan['controls']==qualification() and plan['kernel']==q['kernel']==sha(P/'cuda_bpm.py')
    assert plan['code']==sha(Path(__file__)) and q==definition(q['route'],q['grid']) and d.name==q['label']
    state=next(r for r in read(D/'index.csv') if r['label']==q['label'])
    assert state['physical_key']==q['identity'] and state['input_sha']==sha(d/'input.json')
    from cuda_bpm import propagate,digest
    import numpy as np
    import postbeam as pb
    from field import Config,basis
    result,a,device=propagate(q['cfg'],q['seq'],profiles=True,extra=q['label'])
    x,n2,modes,_,_,_=basis(Config(**q['cfg']))
    assert device['dtype']=='complex128' and not device['tf32'] and device['graph'] and device['mode_sha']==digest(modes)
    assert max(abs(result[k]['length_um']-q['nominal_z_um']) for k in ('sample','reference'))<1.e-6
    assert np.array_equal(x,a['x_um']) and np.array_equal(a['trace'][:,:2],a['reference'][:,:2])
    assert np.all(np.diff(a['s_um'])>0)
    profile=a['profile'];N=len(x)
    assert profile.shape==(len(a['s_um']),2,N) and profile.dtype==np.float64 and profile.min()>=0.
    dx=q['cfg']['dx']
    assert np.max(abs(profile.sum(axis=2)*dx-a['trace'][:,5,None]))<1.e-9
    terminal=abs(a['field'])**2
    assert np.max(abs(profile[-1]*dx-np.stack((terminal.sum(axis=0),terminal.sum(axis=1)))))<1.e-10
    pb.BASIS=R/q['source']['native_dir'];proj,area,gram=pb.ortho_projector(tuple(x),tuple(x))
    overlap=proj@modes.reshape(3,-1).T/np.sqrt(area);diag=np.diag(overlap)
    mix=float(np.max(abs(overlap-np.diag(diag))))
    assert min(abs(diag))>.995 and mix<.001
    a.update(gauge_to_native=diag/abs(diag),modal_overlap=overlap)
    result.update(length_mm=(q['nominal_z_um']-200)*.001,propagation_db=(q['nominal_z_um']-200)*.000005,
                  minimum_basis_overlap=float(min(abs(diag))),max_basis_mix=mix,gram_deviation=float(gram))
    save(d/'answer.json',result);save(d/'device.json',device)
    np.savez_compressed(d/'trajectory.npz',**a)
    np.savez_compressed(d/'modes.npz',x_um=x,modes=modes,n2=n2)
    save(d/'receipt.json',dict(id=NAME+q['label'],status='PARTIALLY_VALIDATED',input_sha=sha(d/'input.json'),
           backend='CUDA',dtype='complex128',native=False,physical_key=q['identity'],protocol=sha(D/'protocol.json'),
           kernel=q['kernel'],source=sha(Path(__file__)),case_sha=q['source']['case_sha'],mode_sha=device['mode_sha'],
           geometry=q['source']['geometry'],sequence=q['source']['sequence'],paired_steps=2*device['steps'],
           stations=len(a['s_um']),max_profile_mismatch=float(np.max(abs(profile.sum(axis=2)*dx-a['trace'][:,5,None]))),
           outputs={f:sha(d/f) for f in ['answer.json','device.json','trajectory.npz','modes.npz']}))
if __name__=='__main__':
    if 'run' in sys.argv:run()
    elif '--prepare' in sys.argv:prepare()
