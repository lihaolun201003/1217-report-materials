"""Independent geometry checks using the historical signed input contract."""
from concurrent.futures import ProcessPoolExecutor
import shutil
from study import *
from proxy import active
from four_side_1024.fanout1024.xyzrouter import validate_xyz
from four_side_1024.fanout1024.xyzrouter.g7 import frozen as g7
sys.path.insert(0,str(VAR/'04_validation'))
import validate_candidate as vc
VAL=ROOT/'07_final_validation'
def materialize(name,moves,folder):
    doc=read(geom_path(name))
    changes={m['id']:m['route'] for m in moves}
    doc['routes']=[changes.get(r['route_id'],r) for r in doc['routes']]
    doc['label']=folder.name
    doc['experiment']='LOSS_AWARE_NATIVE_3D_ROUTING_1024'
    doc['loss_aware_parent']=name
    save(folder/'routes_l3d.json',doc)
    # Supply route assignment metadata to the same independent project validator.
    by={r['route_id']:r for r in doc['routes']}
    assignment=rows(FROZEN/'assignment_1024.csv')
    for row in assignment:
        r=by[int(row['route_id'])]
        for k in ('target_layer','target_plane_label','target_z_mm','needs_transition'):
            row[k]=r[k]
        row['direction']='direct' if r.get('direct') else ('up' if r['target_z_mm']>r['start_z_mm'] else 'down')
    table(folder/'assignment_1024.csv',assignment)
    for k in ('layer_planes.json','physical_layer_stack.json','process_rules.json'):shutil.copyfile(FROZEN/k,folder/k)
    return doc
def inspect_geometry(name,folder,gate=5):
    path=folder/'routes_l3d.json'
    out=folder/'engineering'
    out.mkdir(parents=True,exist_ok=True)
    with (out/'validator.log').open('w',encoding='utf-8') as log:
        report=validate_xyz.validate_xyz(folder,FROZEN,out,manual_policy='fully_optimizable',log=lambda m:print(m,file=log,flush=True))
    rlist=read(path)['routes']
    parent=read(geom_path(name))['routes']
    parent_by={r['route_id']:r for r in parent}
    check=vc.check_continuity(rlist)
    radius=vc.check_radius(rlist)
    levels=vc.check_layer_pitch(rlist,vc.T.process_contract(FROZEN))
    frozen_ids=[r['route_id'] for r in rlist if not active(parent_by[r['route_id']]) and r!=parent_by[r['route_id']]]
    freeze=g7.verify_payload(rlist,g7.build_manifest(parent)) if name=='G7' else None
    kinds=report['violation_kinds']
    exact_r15_only=(name=='variable_radius' and set(kinds)=={'flat_arc_radius_not_r15'} and sum(abs(float(p['radius'])-15)>1e-6 for r in rlist for p in arcs(r))==kinds['flat_arc_radius_not_r15'])
    budget,events=full_board(rlist,name)
    sm=summary(budget,events)
    passed=(report['validation_pass'] or exact_r15_only) and radius['pass_'] and check['pass_'] and levels['pass_'] and levels['distinct_levels']==20 and not frozen_ids and (freeze is None or freeze['pass']) and sm['min_angle_deg']>=gate and sm['events']==report['counts']['same_plane_crossings']
    result=dict(validation_pass=bool(passed),geometry_sha256=sha(path),start=name,minimum_angle_policy_deg=gate,raw_fixed_R15_validator_pass=report['validation_pass'],raw_violation_kinds=kinds,variable_radius_acceptance=bool(exact_r15_only),radius=radius,continuity=check,levels=levels,changed_frozen_routes=frozen_ids,g7_contract=freeze,independent_crossings=report['counts']['same_plane_crossings'],min_3d_clearance_mm=report['counts']['min_3d_clearance_mm'],optics=sm)
    save(folder/'validation.json',result)
    print(folder.name,passed,kinds,sm['mean_db'],flush=True)
    return result
def preflight(name):
    folder=VAL/('all_options_'+name)
    materialize(name,read(ROOT/'04_joint_geometry_optimization'/f'{name}_bank.json')['moves'],folder)
    return inspect_geometry(name,folder)['validation_pass']
if __name__=='__main__':
    if '--baselines' in sys.argv:
        for row in evidence():
            name=row['scheme']
            folder=VAL/('baseline_'+name)
            materialize(name,[],folder)
            inspect_geometry(name,folder,45 if name in ('G6','G7') else 5)
    else:
        with ProcessPoolExecutor(max_workers=2) as pool: print(list(pool.map(preflight,sys.argv[1:] or ['G4','variable_radius','G6','G7'])))

