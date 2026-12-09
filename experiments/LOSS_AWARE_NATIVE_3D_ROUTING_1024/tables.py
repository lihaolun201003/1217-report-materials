"""Assemble reproducible trial tables. A validation result is required to rank a board."""
from collections import defaultdict
import csv,shutil
from study import *
from finish import EX,VAL,BANK,identity,collection,metrics,per_route,pack_table
T=ROOT/'10_reports'
def witness(routes):
    # A pair of distinct-route, orthogonal line interiors on adjacent height
    # planes attains the layer-pitch bound exactly at their projected intersection.
    layers=defaultdict(lambda:[[],[]])
    for r in routes:
        for p in r['parts']:
            if p['kind']!='flat':continue
            arr=layers[round(p['z_mm'],8)]
            for s in p['primitives']:
                if s['kind']!='line':continue
                (x,y),(u,v)=s['p0'],s['p1']
                if abs(x-u)<1e-9:arr[1].append((r['route_id'],x,min(y,v),max(y,v)))
                if abs(y-v)<1e-9:arr[0].append((r['route_id'],y,min(x,u),max(x,u)))
    for z,axes in sorted(layers.items()):
        adj=layers.get(round(z+.05,8))
        if not adj:continue
        for i,y,x1,x2 in axes[0]:
            for j,x,y1,y2 in adj[1]:
                if i!=j and x1<x<x2 and y1<y<y2:return dict(route_a=i,route_b=j,x_mm=x,y_mm=y,z_a_mm=z,z_b_mm=round(z+.05,8),distance_mm=.05)
    raise ValueError('missing minimum clearance witness')
def checked(path):
    val=read(path/'validation.json')
    arcs_w=path/'flat_clearance_witness.json'
    if not arcs_w.exists():save(arcs_w,witness(read(path/'routes_l3d.json')['routes']))
    return dict(geometry_validation_pass=val['validation_pass'],fixed_radius_legacy_pass=val['raw_fixed_R15_validator_pass'],validator_violations=val['raw_violation_kinds'],project_transition_min_mm=val['min_3d_clearance_mm'],min_3d_clearance_mm=min(read(arcs_w)['distance_mm'],val['min_3d_clearance_mm']),validation=str((path/'validation.json').relative_to(ROOT)).replace('\\','/'),geometry=str((path/'routes_l3d.json').relative_to(ROOT)).replace('\\','/'))
def build():
    allrows=[]; trials=collection(); cached={}
    for e in evidence():
        n=e['scheme'];folder=geom_path(n).parent; b=np.load(folder/'budget.npy')
        sm=metrics(read(geom_path(n))['routes'],b,rows(folder/'crossing_events.csv'))
        pack_table(folder/'per_route_loss.csv.gz',per_route(b))
        allrows.append(dict(stage='historical',start=n,mode='frozen',run=n,**sm,**checked(VAL/('baseline_'+n))))
    for r in trials:
        if r['status']!='searched':continue
        k=identity(r)
        if k not in cached:cached[k]=dict(**read(EX/'geometries'/k/'metrics.json'),**checked(VAL/k))
        allrows.append(dict(stage='matched',start=r['start'],mode=r['mode'],run=r['run'],seed=r['seed'],theta=r['theta'],geometry_id=k,**cached[k]))
    for path in sorted((ROOT/'03_simulated_annealing/native_decoding').glob('*/result.json')):
        d=path.parent;r=read(path)
        allrows.append(dict(stage='native_label_decode',start=r['start'],mode=r['mode'],seed=r['seed'],run=d.name,requested_changes=r['requested'],realized_changes=r['realized'],theta=5,**read(d/'metrics.json'),**checked(d)))
    for path in sorted((BANK/'refinement').glob('*/metrics.json')):
        name,theta=path.parent.name.split('_theta')
        allrows.append(dict(stage='engineering',start=name,mode='B' if theta=='5' else 'C',run=path.parent.name,theta=int(theta),**read(path),**checked(path.parent)))
    save(ROOT/'comparison.json',allrows)
    def csvrow(r):return {k:json.dumps(v,ensure_ascii=False,sort_keys=False) if isinstance(v,dict) else v for k,v in r.items()}
    table(ROOT/'comparison.csv',[csvrow(r) for r in allrows])
    table(T/'infeasible_runs.csv',[{k:v for k,v in r.items() if not isinstance(v,list)} for r in trials if r['status']!='searched'])
    table(T/'search_budget.csv',[{k:v for k,v in r.items() if k not in ('history','route_ids','excluded_options')} for r in trials])
    table(T/'native_height_decoding.csv',[dict(**read(p),validated=read(p.parent/'validation.json')['validation_pass']) for p in sorted((ROOT/'03_simulated_annealing/native_decoding').glob('*/result.json'))])
    sums=[]
    for n in ('G4','variable_radius','G6','G7'):
        rr=[r for r in allrows if r['start']==n and r['geometry_validation_pass']]
        baseline=next(r for r in rr if r['stage']=='historical')
        for field in ('propagation_db','lift_db','crossing_db','planar_db','mean_db','p95_db','max_db'):
            winner=min(rr,key=lambda r:r[field])
            sums.append(dict(start=n,metric=field,historical=baseline[field],lowest_observed=winner[field],reduction_db=baseline[field]-winner[field],run=winner['run']))
    table(T/'observed_component_minima.csv',sums)
    return allrows
if __name__=='__main__':build()

