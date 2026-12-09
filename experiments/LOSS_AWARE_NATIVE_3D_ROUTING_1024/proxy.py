"""Unconstrained label search on the frozen native height domains."""
import time
from study import *
from vbr.layer_assign import _crosses_batch
from four_side_1024.fanout1024.xyzrouter.g5 import model, candidates
from scipy.stats import spearmanr
from collections import defaultdict
GRAPH=ROOT/'02_weighted_conflict_graph'
SA=ROOT/'03_simulated_annealing'
SEEDS=(17,41,83)
def graph(routes):
    starts=np.array([r['parts'][0]['primitives'][0]['p0'] for r in routes])
    ends=np.array([r['parts'][-1]['primitives'][-1]['p1'] for r in routes])
    u=ends-starts
    u/=np.linalg.norm(u,axis=1)[:,None]
    theta=np.degrees(np.arccos(np.clip(abs(u@u.T),0,1)))
    edges=np.array([_crosses_batch(a,b,starts,ends) for a,b in zip(starts,ends)])
    assert np.array_equal(edges,edges.T)
    return theta,edges
def active(r):
    return not r.get('manual_group') and r.get('n_transitions')==2 and len(r['parts'])==5
def run(name,steps=6000):
    assert read(ROOT/'00_baseline_audit/gate.json')['passed']
    routes=sorted(read(geom_path(name))['routes'],key=lambda r:int(r['route_id']))
    events=rows(geom_path(name).parent/'crossing_events.csv')
    theta,edges=graph(routes)
    h=np.array([round(r['target_z_mm'],9) for r in routes])
    allowed=sorted(float(z) for z in read(VAR/'experiment_config.json')['height_model']['body_planes_mm'].values())
    planes=sorted(set(allowed)|set(h))
    initial=np.array([planes.index(z) for z in h],dtype=int)
    measured=defaultdict(list)
    for e in events: measured[int(e['route_a'])-1,int(e['route_b'])-1].append(e)
    weight=np.zeros_like(theta)
    measurable=edges & (theta>=5)
    # Mark out-of-domain chord estimates; use mean observed directed insertion loss
    # as a search-only missing-feature imputation, never as a physical event estimate.
    missing_prior=np.mean([float(e['loss_a_db']) for e in events]+[float(e['loss_b_db']) for e in events])
    weight[edges & ~measurable]=missing_prior
    i,j=np.where(np.triu(measurable,1))
    weight[i,j]=[cross(float(a))[0] for a in theta[i,j]]
    weight[j,i]=weight[i,j]
    projected=np.triu(edges & (initial[:,None]==initial),1)
    common=[(i,j,e) for (i,j),ev in measured.items() for e in ev if projected[i,j]]
    angle_errors=[theta[i,j]-float(e['angle_deg']) for i,j,e in common]
    missing=[e for pair,es in measured.items() if not projected[pair] for e in es]
    metrics=dict(chord_edges_total=int(edges.sum()//2),all_sub5_chord_edges=int((edges&~measurable).sum()//2),sub5_chord_prior_db=missing_prior,real_events=len(events),chord_events=int(projected.sum()),event_error=int(projected.sum())-len(events),matched_events=len(common),angle_mae_deg=np.mean(abs(np.array(angle_errors))),matched_angle_spearman=float(spearmanr([theta[i,j] for i,j,e in common],[float(e['angle_deg']) for i,j,e in common]).statistic),false_negative_events=len(missing),missed_curved=sum(e['structure']!='line_line' for e in missing),missed_cross_family=sum(routes[int(e['route_a'])-1]['relation']!=routes[int(e['route_b'])-1]['relation'] for e in missing),missing_by_structure=dict(Counter(e['structure'] for e in missing)),projected_directed_loss_sum_db=2*weight[projected].sum(),real_directed_loss_sum_db=sum(float(e['loss_a_db'])+float(e['loss_b_db']) for e in events))
    save(GRAPH/(name+'_chord.json'),metrics)
    if name=='G4':
        i,j=np.where(np.triu(edges,1))
        with (GRAPH/'port_chords.csv').open('w',newline='',encoding='utf-8') as f:
            writer=csv.writer(f)
            writer.writerow(['route_a','route_b','angle','weight_db','within_model'])
            writer.writerows(zip(i+1,j+1,theta[i,j],weight[i,j],measurable[i,j]))
    unary=np.full((1024,len(planes)),np.inf)
    detail=[]
    for i,r in enumerate(routes):
        for k,z in enumerate(planes):
            current=(k==initial[i])
            if not current and (not active(r) or z not in allowed or max(abs(z-r['start_z_mm']),abs(z-r['end_z_mm']))>.45000001):continue
            if not current and name=='G7': continue
            if current:
                costs=intrinsic(r)[:3]
                status='exact_start'
            else:
                lifts=[legacy.s_bend_loss(round(abs(z-r[p])*1000),'fund')['value'] for p in ('start_z_mm','end_z_mm')]
                if None in lifts:continue
                # Keep body/lead XY length as a proxy. Replace both vertical S arc
                # excess arcs over their horizontal footprint in the full arc length.
                excess=sum(2*15*(math.acos(1-abs(z-r[p])/30)-math.sin(math.acos(1-abs(z-r[p])/30))) for p in ('start_z_mm','end_z_mm'))
                costs=[.005*(float(r['xy_length_mm'])+excess),0.0,sum(lifts)]
                costs[1]=sum(legacy.planar_bend_loss(p['radius'],abs(math.degrees(p['sweep'])))['value'] for p in arcs(r))
                status='constant_xy_planar_proxy'
            unary[i,k]=sum(costs)
            detail.append(dict(route_id=i+1,height_mm=z,prop_db=costs[0],bend_db=costs[1],lift_db=costs[2],basis=status))
    table(SA/(name+'_height_costs.csv'),detail)
    movable=np.flatnonzero(np.isfinite(unary).sum(1)>1)
    if not len(movable):return
    domains=[np.flatnonzero(np.isfinite(row)) for row in unary]
    neigh=[np.flatnonzero(row) for row in edges]
    for seed in SEEDS:
        for mode in ('E0','E1','E2'):
            begin=time.perf_counter()
            rng=np.random.default_rng(seed)
            state=initial.copy()
            costs=edges.astype(float) if mode=='E0' else weight*(2 if mode=='E2' else 1)
            def objective():
                v=np.triu(costs*(state[:,None]==state),1).sum()
                return v+unary[np.arange(1024),state].sum() if mode=='E2' else v
            def proposal():
                i=int(rng.choice(movable))
                k=int(rng.choice(domains[i]))
                old=state[i]
                n=neigh[i]
                d=costs[i,n[state[n]==k]].sum()-costs[i,n[state[n]==old]].sum()
                if mode=='E2':d+=unary[i,k]-unary[i,old]
                return i,k,d
            pilot=[abs(proposal()[2]) for _ in range(256)]
            unit=float(np.median([x for x in pilot if x>1e-10])) if max(pilot)>1e-10 else 1.
            temp=unit/-math.log(.65)
            score=best=objective()
            best_state=state.copy()
            accepted=0; best_step=0; hist=[]
            for step in range(1,steps+1):
                i,k,d=proposal()
                T=temp*0.005**(step/steps)
                if k!=state[i] and (d<=0 or rng.random()<math.exp(-d/T)):
                    accepted+=1; state[i]=k; score+=d
                    if score<best-1e-10:best,best_state,best_step=score,state.copy(),step
                if step%200==0:
                    assert abs(score-objective())<1e-7
                    hist.append(dict(step=step,energy=score,best=best,temperature=T))
            save(SA/f'{name}_{mode}_{seed}.json',dict(objective=mode,seed=seed,steps=steps,accepted=accepted,temperature0=temp,pilot_moves=256,energy_unit='summed route dB' if mode=='E2' else ('single-direction edge dB' if mode=='E1' else 'pairs'),best=best,best_step=best_step,seconds=time.perf_counter()-begin,history=hist,z=[planes[k] for k in best_state]))
if __name__=='__main__':
    for name in sys.argv[1:] or ['G4','variable_radius','G6','G7','G5']:
        run(name)


