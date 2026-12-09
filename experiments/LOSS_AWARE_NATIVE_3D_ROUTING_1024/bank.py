"""Build a bounded shared neighbourhood of compatible native 3-D alternatives."""
from types import SimpleNamespace
from collections import defaultdict
import copy, random, time
from study import *
from proxy import active, SA, SEEDS
from four_side_1024.fanout1024.xyzrouter.g5 import model as M, candidates as C
from four_side_1024.fanout1024.xyzrouter.g6 import geometry as G
from four_side_1024.fanout1024.xyzrouter.route_builder import route_signature
from vbr import geometry as vg
BANK=ROOT/'04_joint_geometry_optimization'
def proposals(name,r,donors,targets,rng,old_events):
    rid=int(r['route_id'])
    pose=G.dissect_route(r)
    if not pose:return
    for other,board in donors.items():
        d=board[rid]
        if other==name or not active(d):continue
        # G7 freezes fanout, ports, body height and all non-body parts.
        if name=='G7':
            d=G.with_body(r,pose,d['parts'][2]['primitives'])
        if d and (name=='variable_radius' or all(p['radius']<=15.00000001 for p in arcs(d))):
            yield 'replay_body_'+other,d
    if name!='G7':
        domain=[float(z) for z in read(VAR/'experiment_config.json')['height_model']['body_planes_mm'].values() if 1e-8<abs(z-r['start_z_mm'])<=.450000001 and 1e-8<abs(z-r['end_z_mm'])<=.450000001 and z!=r['target_z_mm']]
        nominations=[z[rid-1] for z in targets if z[rid-1] in domain]
        priority=sorted(domain,key=lambda z:sum(legacy.s_bend_loss(round(abs(z-r[q])*1000),'fund')['value'] for q in ('start_z_mm','end_z_mm')))
        choices=list(dict.fromkeys([*rng.sample(nominations,min(4,len(nominations))),*priority[:2],*rng.sample(domain,min(2,len(domain)))]))
        for z in choices:
            yield 'native_reheight',C.reheight_any(r,z)
        lines=[e for e in old_events if e['structure']!='arc_arc']
        for e in sorted(lines,key=lambda e:float(e['angle_deg']))[:2]:
            span=C.line_span(r,2,[float(e['x_mm']),float(e['y_mm'])])
            if span:
                lo=max(span['s_start']+.3,span['s']-5)
                hi=min(span['s_end']-.3,span['s']+5)
                if hi-lo>5:
                    for z in sorted(domain,key=lambda z:abs(z-r['target_z_mm']))[:2]:
                        yield 'local_excursion',C.excursion_on_line(r,2,lo,hi,z)
    for label,cand in list(C.corridor_variants(r,[.25,-.25,1.,-1.],limit_per_route=3)):
        yield 'corridor_'+str(label),cand
    frame,specs,error=G.enumerate_specs(pose,r)
    if frame is not None:
        for fam,_,body in G.build_bodies(frame,specs,max_build=3,rng=rng,self_check=True):
            yield 'multi_arc_'+fam,G.with_body(r,pose,body)
def signature(events):
    return sorted((int(e['route_b']),round(e['z'],6),round(e['x'],5),round(e['y'],5),round(e['angle_deg'],4)) for e in events)
def build(name,limit=160):
    assert read(ROOT/'00_baseline_audit/gate.json')['passed']
    start=time.perf_counter()
    donors={k:{int(r['route_id']):r for r in doc['routes']} for k,doc in source_boards().items()}
    R=donors[name]
    original=M.World(list(R.values()),5)
    mixed=M.World(list(R.values()),5)
    ev=rows(geom_path(name).parent/'crossing_events.csv')
    base=np.load(geom_path(name).parent/'budget.npy')
    by=defaultdict(list)
    for e in ev:
        for side in ('a','b'):by[int(e['route_'+side])].append(e)
    rng=random.Random(211)
    supported=[i for i,r in R.items() if active(r)]
    rng.shuffle(supported)
    ranked=sorted(supported,key=lambda i:-base[i-1,:4].sum())
    ids=list(dict.fromkeys([*ranked[:limit//3],*supported]))[:limit]
    targets=[read(p)['z'] for p in sorted(SA.glob(name+'_E*.json'))]
    chosen={}; changes=[]; trace=[]; working=set()
    for ordinal,i in enumerate(ids):
        r=R[i]
        # Check changed-to-original interactions before selecting a new binary variable.
        old_local=original.route_issues(i,include_3d=False)['crossings']
        if len(old_local)!=len(by[i]):continue
        if any(e['route_b'] in working for e in old_local):continue
        incumbent=mixed.route_issues(i,include_3d=False)
        if signature(old_local)!=signature(incumbent['crossings']):continue
        seen={route_signature(r)}
        options=[]
        for kind,new in proposals(name,r,donors,targets,rng,by[i]):
            rec=dict(route_id=i,family=kind,status='construction_failed')
            trace.append(rec)
            if not new:continue
            sig=route_signature(new)
            if sig in seen:rec['status']='duplicate';continue
            seen.add(sig)
            issues=[x for x in M.structure_issues(new) if not (name=='variable_radius' and x['kind']=='arc_radius' and x['radius']>=15)]
            if issues:rec['status']='structure_'+issues[0]['kind'];continue
            if any(abs(p['z1']-p['z0'])>.450000001 for p in new['parts'] if p['kind']=='transition'):
                rec['status']='transition_reach';continue

            if (r['source_endpoint'],r['target_endpoint'])!=(new['source_endpoint'],new['target_endpoint']):raise AssertionError()
            out=original.route_issues(i,route=new,include_3d=False)
            if out['issues']:rec['status']='planar_'+out['issues'][0]['kind'];continue
            events=out['crossings']
            if any(e['angle_deg']<5 for e in events):rec['status']='angle_outside_model';continue
            if any(e['route_b'] in working for e in events):rec['status']='interacting_neighbourhood';continue
            local=original._route_3d_issues(i,M.RouteChain(new),None)
            if local:rec['status']=local[0]['kind'];continue
            out=mixed.route_issues(i,route=new,include_3d=True)
            if out['issues'] or signature(out['crossings'])!=signature(events):
                rec['status']='joint_interaction';continue
            # Preserve each inherited frozen group. Replacements from other boards are
            # restricted to standard routes of the identical net and source interface.
            if r.get('manual_group') or r['start_z_mm']!=new['start_z_mm'] or r['end_z_mm']!=new['end_z_mm']:
                raise AssertionError('frozen contract')
            change=np.zeros(1024)
            newterms=intrinsic(new)
            change[i-1]=sum(newterms[:3])-sum(base[i-1,:3])
            for e in by[i]:
                change[int(e['route_a'])-1]-=float(e['loss_a_db'])
                change[int(e['route_b'])-1]-=float(e['loss_b_db'])
            for e in events:
                val=cross(e['angle_deg'])[0]
                change[i-1]+=val
                change[e['route_b']-1]+=val
            # If the actual directed G4 pair is touched, use the full geometry evaluator
            # for that exceptional proposal below, outside the symmetric local shortcut.
            if name=='G4' and i in (723,743) and any(e['route_b'] in (723,743) for e in events):
                trial=[new if j==i else q for j,q in R.items()]
                revised,_=full_board(trial,name)
                change=revised[:,:4].sum(1)-base[:,:4].sum(1)
            old_angles=[float(e['angle_deg']) for e in by[i]]
            new_angles=[e['angle_deg'] for e in events]
            rec.update(status='feasible',delta_events=len(events)-len(old_angles),delta_sum_db=change.sum(),target_z=new['target_z_mm'])
            item=dict(id=i,kind=kind,route=new,changes={str(k+1):float(change[k]) for k in np.flatnonzero(abs(change)>1e-12)},old_angles=old_angles,new_angles=new_angles)
            options.append((item,rec))
        if options:
            # Retain trade-offs across the shared candidate bank, including worse moves.
            if ordinal%5==0 and name in ('G6','G7'):
                rank=lambda t:(sum(a<45 for a in t[0]['new_angles']),t[1]['delta_sum_db'])
            elif ordinal%5==1:rank=lambda t:(t[1]['delta_events'],t[1]['delta_sum_db'])
            elif ordinal%5==2:rank=lambda t:(-int(t[1]['delta_events']>0),t[1]['delta_sum_db'])
            else:rank=lambda t:(t[1]['delta_sum_db'],t[1]['delta_events'])
            item,rec=min(options,key=rank)
            rec['selected']=True
            mixed.set_route(i,item['route']);working.add(i);changes.append(item)
        if ordinal%25==0:print(name,ordinal,len(changes),len(trace),flush=True)
    final=[mixed.routes[i] for i in sorted(R)]
    revised,events=full_board(final,name)
    expected=base[:,:4].sum(1)
    for m in changes:
        for k,d in m['changes'].items():expected[int(k)-1]+=d
    err=float(max(abs(expected-revised[:,:4].sum(1))))
    if err>2e-6:raise ValueError(('joint replay mismatch',err))
    table(BANK/(name+'_proposals.csv'),trace)
    save(BANK/(name+'_bank.json'),dict(start=name,seed=211,eligible=len(supported),sampled=len(ids),proposals=len(trace),selected=len(changes),elapsed_s=time.perf_counter()-start,all_enabled_raw_error_db=err,moves=changes))
    print(name,'DONE',len(changes),err,flush=True)
if __name__=='__main__':
    for name in sys.argv[1:] or ['G4','variable_radius','G6','G7']:build(name)


