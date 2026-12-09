"""Paired source perturbations, continuous solver joins and interaction spacing."""
from collections import defaultdict
from study import *
from finish import sensitivity
OUT=ROOT/'06_sensitivity_analysis'
def factors(b,events,routes):
    grouped=defaultdict(float); positions=defaultdict(list)
    for e in events:
        ang=float(e['angle_deg'])
        solver='BPM' if ang<40 else 'FW018'
        for side in ('a','b'):
            actual=float(e['loss_'+side+'_db'])
            paired=abs(actual-cross(ang)[0])>1e-8
            if paired:grouped['matched_curve_581']+=float(e['pressure_'+side+'_db'])
            else:
                rec=db.crossing_loss(ang,'fund',dict(structure='line_line',solver='BeamPROP' if ang<40 else 'FullWAVE'))
                grouped[solver+'_numerical']+=rec['numerical_sensitivity_db']
                grouped[solver+'_holdout']+=rec['validation_error_db']
                if e['structure']!='line_line':
                    # Measured Phase-3 straight vs curved transfer discrepancy.
                    grouped['curvature_transfer']+=legacy._curves('fund')[1]
            positions[int(e['route_'+side])].append(float(e['s_'+side+'_mm']))
    for r in routes:
        for p in r['parts']:
            if p['kind']=='transition':
                h=round(1000*abs(p['z1']-p['z0']))
                grouped['lift_'+str(h)]+=legacy.s_bend_loss(h,'fund')['numerical_uncertainty']
    gaps=[y-x for pos in positions.values() for x,y in zip(sorted(pos),sorted(pos)[1:])]
    return {k:v/1024 for k,v in grouped.items()},dict(adjacent_directed_event_gaps=len(gaps),lt_1mm=sum(x<1 for x in gaps),lt_5mm=sum(x<5 for x in gaps),minimum_mm=min(gaps,default=None))
def analyse(name):
    if name in [r['scheme'] for r in evidence()]:
        directory=geom_path(name).parent
        routes=read(geom_path(name))['routes']
        b=np.load(directory/'budget.npy')
        events=rows(directory/'crossing_events.csv')
    else:
        directory=ROOT/'04_joint_geometry_optimization/refinement'/name
        routes=read(directory/'routes_l3d.json')['routes']
        b,events=full_board(routes,name.split('_theta')[0])
    for e in events:
        for k in ('angle_deg','loss_a_db','loss_b_db'):e[k]=float(e[k])
        for k in ('route_a','route_b'):e[k]=int(e[k])
    fac,spacing=factors(b,events,routes)
    s=sensitivity(b,events)
    return dict(name=name,mean_db=b[:,:4].sum(1).mean(),near_40_38_to_40=sum(38<=e['angle_deg']<40 for e in events),near_40_40_to_42=sum(40<=e['angle_deg']<=42 for e in events),source_coefficients_db=fac,gap_audit=spacing,scenarios=s)
def main():
    names=[r['scheme'] for r in evidence()]+[p.parent.name for p in (ROOT/'04_joint_geometry_optimization/refinement').glob('*/validation.json') if read(p)['validation_pass']]
    results={k:analyse(k) for k in names}
    save(OUT/'source_scenarios.json',results)
    table(OUT/'propagation_bridge.csv',[dict(scheme=k,**r) for k,d in results.items() for r in d['scenarios']])
    out=[]
    for k,new in results.items():
        for ref in ['G4','variable_radius','G6','G7']:
            old=results[ref]
            fa,fb=new['source_coefficients_db'],old['source_coefficients_db']
            spread=sum(abs(fa.get(i,0)-fb.get(i,0)) for i in set(fa)|set(fb))
            diffs=[r['mean_db']-o['mean_db'] for r,o in zip(new['scenarios'],old['scenarios'])]
            out.append(dict(candidate=k,reference=ref,nominal_delta_db=new['mean_db']-old['mean_db'],nine_scenario_low_db=min(diffs),nine_scenario_high_db=max(diffs),shared_error_stress_halfwidth_db=spread,paired_worst_db=max(diffs)+spread,paired_best_db=min(diffs)-spread))
    table(OUT/'paired_deltas.csv',out)
if __name__=='__main__':main()

