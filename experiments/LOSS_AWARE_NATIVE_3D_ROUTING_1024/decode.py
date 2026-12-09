"""Attempt every proposed height change, retaining each net on failure."""
import random, time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from study import *
from proxy import SA,SEEDS,active
from refine import flats
from finish import metrics,pack_table,per_route,sensitivity
from validate import materialize,inspect_geometry
from four_side_1024.fanout1024.xyzrouter.g5 import model as M,candidates as C
from four_side_1024.fanout1024.xyzrouter.g6 import geometry as G
from four_side_1024.d56.index import D56Index
from vbr import geometry as vg
DEC=ROOT/'03_simulated_annealing/native_decoding'
def candidates(r,z,seed):
    yield 'reheight',C.reheight_any(r,z)
    pose=G.dissect_route(r)
    if pose is None:return
    target=G.body_pose(pose,z,pose['lead_s'],pose['lead_t'])
    frame,specs,_=G.enumerate_specs(pose,r,pose=target)
    if frame is not None:
        for family,_,body in G.build_bodies(frame,specs,max_build=2,rng=random.Random(seed),self_check=True):
            yield family,G.assemble_lifted(r,pose,z,pose['lead_s'],pose['lead_t'],body,pose=target)
def run(task):
    name,mode,seed=task
    dest=DEC/f'{name}_{mode}_{seed}'
    if (dest/'result.json').exists():return
    dest.mkdir(parents=True,exist_ok=True)
    orig=read(geom_path(name))['routes']
    if mode=='original_E0':
        labels=read(SA/'original_E0'/f'{name}_{seed}.json')['assignment']
        layers=read(FROZEN/'layer_planes.json')['body_planes']
        assignment=[float(layers[str(labels[str(r['route_id'])])]) if str(r['route_id']) in labels else r['target_z_mm'] for r in sorted(orig,key=lambda q:q['route_id'])]
    else:
        assignment=read(SA/f'{name}_{mode}_{seed}.json')['z']
    w=M.World(orig,5)
    ix=defaultdict(lambda:D56Index(width=.05,gap=.03,sagitta=.0005,min_cross_angle_deg=5,crossing_policy='strict'))
    for r in orig:
        for z,k,p in flats(r):ix[z].add(k,p)
    order=[r['route_id'] for r in orig if active(r)]
    random.Random(seed).shuffle(order)
    accepted={};hist=[];started=time.perf_counter()
    for i in order:
        r=w.routes[i];z=assignment[i-1]
        if abs(r['target_z_mm']-z)<1e-9:continue
        if max(abs(z-r['start_z_mm']),abs(z-r['end_z_mm']))>.450000001:
            hist.append(dict(route_id=i,target_z_mm=z,retained=1,trials='original_label_exceeds_transition_reach'))
            continue
        old=flats(r);exclude=tuple(k for _,k,p in old)
        attempts=[]
        for kind,new in candidates(r,z,seed*10000+i):
            if not new:attempts.append('no_candidate');continue
            if abs(new['target_z_mm']-z)>1e-7:attempts.append('wrong_height');continue
            errors=M.structure_issues(new)
            if any(x['kind']!='arc_radius' or name!='variable_radius' or x['radius']<15 for x in errors):attempts.append('structure');continue
            if any(vg.chain_errors(p['primitives'],radius_min=15,board=150) for p in new['parts'] if p['kind']=='flat'):attempts.append('shape');continue
            nparts=flats(new)
            if any(not ix[pz].evaluate(p,exclude=exclude).valid for pz,k,p in nparts):attempts.append('strict_D56');continue
            chk=w.route_issues(i,new,include_3d=True)
            if chk['issues'] or any(e['angle_deg']<5 for e in chk['crossings']):
                attempts.append('3D_or_planar_legality');continue
            for pz,k,p in old:ix[pz].remove(k)
            for pz,k,p in nparts:ix[pz].add(k,p)
            w.set_route(i,new);accepted[i]=new;attempts.append('accepted_'+kind);break
        hist.append(dict(route_id=i,target_z_mm=z,retained=int(i not in accepted),trials='|'.join(attempts)))
    table(dest/'proposals.csv',hist)
    b,events=full_board(list(w.routes.values()),name)
    sm=metrics(list(w.routes.values()),b,events)
    materialize(name,[dict(id=i,route=r) for i,r in accepted.items()],dest)
    pack_table(dest/'per_route_loss.csv.gz',per_route(b));pack_table(dest/'crossing_events.csv.gz',events)
    save(dest/'sensitivity.json',sensitivity(b,events))
    save(dest/'metrics.json',sm)
    result=dict(start=name,mode=mode,seed=seed,requested=len(hist),realized=len(accepted),retained=len(hist)-len(accepted),seconds=time.perf_counter()-started,score=sm['mean_db'],crossing_db=sm['crossing_db'])
    save(dest/'result.json',result)
    print(dest.name,result['requested'],result['realized'],result['score'],flush=True)
def verify(task):
    name,mode,seed=task
    dest=DEC/f'{name}_{mode}_{seed}'
    if not (dest/'validation.json').exists():inspect_geometry(name,dest,5)
if __name__=='__main__':
    cases=[(n,m,s) for n in ['G4','variable_radius','G6'] for m in ['E0','E1','E2'] for s in SEEDS]
    if '--original' in sys.argv:cases=[(n,'original_E0',s) for n in ['G4','variable_radius','G6'] for s in SEEDS]
    with ProcessPoolExecutor(max_workers=2) as p:list(p.map(verify if '--verify' in sys.argv else run,cases))


