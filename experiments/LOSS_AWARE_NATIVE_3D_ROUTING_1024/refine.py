"""Sequential native XYZ rip-up and loss-based re-routing after the matched trials."""
import random,time,itertools
from types import SimpleNamespace
from study import *
from bank import proposals
from proxy import active,SA
from finish import collection,board_data,per_route,metrics,sensitivity
from validate import inspect_geometry,materialize
from four_side_1024.fanout1024.xyzrouter.g5 import model as M
from four_side_1024.fanout1024.xyzrouter.route_builder import route_signature
from four_side_1024.d56.index import D56Index,prepare
from vbr import geometry as vg,patterns
REF=ROOT/'04_joint_geometry_optimization/refinement'
def flats(r):
    return [(round(p['z_mm'],9),r['route_id']*10+j,prepare(p['primitives'])) for j,p in enumerate(r['parts']) if p['kind']=='flat']
def radius_options(r):
    p=r['parts'][2]['primitives']
    if len(p)<2:return
    pat=patterns.decompose(p)
    if not pat:return
    # The exact decomposition contains the seed's solved straight lengths;
    # rescale the curved groups while satisfying both landing poses.
    from four_side_1024.fanout1024.xyzrouter.g6 import geometry as G
    pose=G.dissect_route(r)
    if not pose:return
    for rad in [17.5,25.,40.]:
        lengths,_=patterns.solve_pattern(pat[0],pose['A'],pose['dA'],pose['B'],pose['arrival'],rad,preference=pat[1])
        if lengths is None:continue
        alt=patterns.render(pat[0],pose['A'],pose['dA'],lengths,rad)
        if alt and not vg.chain_errors(alt,pose['A'],pose['dA'],pose['B'],pose['arrival'],radius_min=15,board=150):
            yield 'radius_rescale',G.with_body(r,pose,alt)
def run(name,gate=5):
    dest=REF/(name+'_theta'+str(gate))
    dest.mkdir(parents=True,exist_ok=True)
    if (dest/'validation.json').is_file():return
    seed=20261209
    control=min((r for r in collection() if r['start']==name and r['mode']==('C' if gate==45 else 'B') and r['status']=='searched'),key=lambda r:r['mean_db'])
    initial=board_data(control); seed_routes={r['route_id']:r for r in read(geom_path(name))['routes']}
    checkpoint=dest/'checkpoint.json'
    done=0; trace=[]; commits=[]
    if checkpoint.exists():
        cp=read(checkpoint); done=cp['processed']; trace=cp['trace']; commits=cp['commits']
        picked={r['route_id']:r for r in cp['overrides']}
        initial=[picked.get(r['route_id'],r) for r in initial]
    w=M.World(initial,5)
    indexes={}
    for r in initial:
        for z,k,p in flats(r):
            if z not in indexes:indexes[z]=D56Index(width=.05,gap=.03,sagitta=.0005,min_cross_angle_deg=5,crossing_policy='strict')
            indexes[z].add(k,p)
    donors={k:{r['route_id']:r for r in doc['routes']} for k,doc in source_boards().items()}
    targets=[read(p)['z'] for p in sorted(SA.glob(name+'_E*.json'))]
    ids=[i for i,r in seed_routes.items() if active(r)]
    random.Random(seed).shuffle(ids)
    start=time.perf_counter()
    b,ev=full_board(initial,name); tracked=float(b[:,:4].sum())
    for num,i in enumerate(ids):
        if num<done:continue
        rng=random.Random(seed+i)
        old=w.routes[i]; oldparts=flats(old)
        curr=w.route_issues(i,include_3d=False)
        if curr['issues']:continue
        old_ev=curr['crossings']
        actual=sum(intrinsic(old)[:3])+2*sum(cross(e['angle_deg'])[0] for e in old_ev)
        # The single native directional event in G4 is kept intact in this
        # follow-up. Both of its original route IDs are nonmodifiable manual U
        # routes if excluded by active(); otherwise skip this specific pair.
        if name=='G4' and i in (723,743):continue
        old_ev2=[dict(structure='line_line' if e['kind_a']==e['kind_b']=='line' else 'curved',angle_deg=e['angle_deg'],x_mm=e['x'],y_mm=e['y']) for e in old_ev]
        seen={route_signature(old)}
        best=None; best_delta=-1e-8
        opts=proposals(name,old,donors,targets,rng,old_ev2)
        if name=='variable_radius':opts=itertools.chain(opts,radius_options(old))
        for kind,new in opts:
            rec=dict(route_id=i,step=num+1,kind=kind,status='no_geometry')
            trace.append(rec)
            if not new:continue
            sg=route_signature(new)
            if sg in seen:rec['status']='duplicate';continue
            seen.add(sg)
            if any(x for x in M.structure_issues(new) if not (x['kind']=='arc_radius' and name=='variable_radius' and x['radius']>=15)):
                rec['status']='invalid_structure';continue
            if any(abs(p['z1']-p['z0'])>.450000001 for p in new['parts'] if p['kind']=='transition'):
                rec['status']='transition_reach';continue
            out=w.route_issues(i,new,include_3d=False)
            if out['issues']:rec['status']='same_plane_conflict';continue
            angles=[e['angle_deg'] for e in out['crossings']]
            if angles and min(angles)<gate:rec['status']='angle_or_model_domain';continue
            delta=sum(intrinsic(new)[:3])+2*sum(cross(x)[0] for x in angles)-actual
            rec.update(status='scored',delta_sum_db=delta,delta_events=len(angles)-len(old_ev))
            if delta>=best_delta:continue
            newparts=flats(new)
            excluded=tuple(k for _,k,_ in oldparts)
            invalid=any(not indexes[z].evaluate(p,exclude=excluded).valid for z,k,p in newparts)
            if invalid:rec['status']='strict_D56';continue
            if w._route_3d_issues(i,M.RouteChain(new),None):rec['status']='3D_clearance';continue
            best=(new,newparts,rec);best_delta=delta
        if best:
            new,newparts,rec=best
            for z,k,p in oldparts:indexes[z].remove(k)
            w.set_route(i,new)
            for z,k,p in newparts:indexes[z].add(k,p)
            tracked+=best_delta
            commits.append(dict(**rec,mean_db=tracked/1024))
        if (num+1)%64==0 or num+1==len(ids):
            b,events=full_board(list(w.routes.values()),name)
            error=abs(b[:,:4].sum()-tracked)
            if error>2e-5:raise ValueError(('incremental drift',error))
            save(checkpoint,dict(processed=num+1,trace=trace,commits=commits,overrides=[w.routes[j] for j in set(m['route_id'] for m in commits)],start_run=control['run']))
            print(name,gate,num+1,len(commits),tracked/1024,flush=True)
    final=list(w.routes.values()); b,events=full_board(final,name)
    sm=metrics(final,b,events)
    materialize(name,[dict(id=r['route_id'],route=r) for r in final if r!=seed_routes[r['route_id']]],dest)
    table(dest/'proposals.csv',trace);table(dest/'accepted.csv',commits)
    table(dest/'per_route_loss.csv',per_route(b));table(dest/'crossing_events.csv',events)
    save(dest/'metrics.json',sm);save(dest/'sensitivity.json',sensitivity(b,events))
    save(dest/'search.json',dict(seed=seed,initial=control['run'],start_mean_db=control['mean_db'],processed=len(ids),proposals=len(trace),physical_evaluations=sum('delta_sum_db' in r for r in trace),accepted=len(commits),time_s=time.perf_counter()-start))
    inspect_geometry(name,dest,gate)
if __name__=='__main__':
    import itertools
    for name in sys.argv[1:] or ['variable_radius','G4','G6']:run(name,45 if name=='G6' else 5)

