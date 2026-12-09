"""Export cleansed top-level metadata and revalidate the exact deliverable bytes."""
import shutil,subprocess
from study import *
from validate import inspect_geometry,VAL
BEST=ROOT/'08_best_solutions'
REF=ROOT/'04_joint_geometry_optimization/refinement'
def write_one(name,gate,dest):
    src=REF/(name+'_theta'+str(gate))
    proof=read(src/'validation.json')
    assert proof['validation_pass']
    doc=read(src/'routes_l3d.json')
    dest.mkdir(parents=True,exist_ok=True)
    mids=[max(0,sum(p['kind']=='transition' for p in r['parts'])-2) for r in doc['routes']]
    doc.update(algorithm='loss-aware native 3D geometry search',label=dest.name,parent_experiment=name,parent_routes_sha256=sha(geom_path(name)),layer_model='20 physical heights: 18 body heights and 2 routable interface heights',manual_geometry='identical to named parent for all manual routes',native_3d=dict(model='exact flat primitives and complete R15 double-arc transitions',routes_with_mid_transitions=sum(n>0 for n in mids),mid_transitions=sum(mids)),minimum_crossing_angle_required_deg=gate,note='Candidate RSoft loss budget at 1310 nm; port table and process rules frozen.')
    for k in ('joint_repair_history','g4_start_crossings'):doc.pop(k,None)
    save(dest/'routes_l3d.json',doc)
    for file in ('assignment_1024.csv','layer_planes.json','physical_layer_stack.json','process_rules.json','per_route_loss.csv','crossing_events.csv','sensitivity.json','metrics.json'):
        shutil.copyfile(src/file,dest/file)
    val=inspect_geometry(name,dest,gate)
    assert val['validation_pass']
    return val
def main():
    val=write_one('variable_radius',5,BEST)
    # Full original independent eleven-check variable-radius validator, including its
    # dense 3-D sampling, on the exact published payload. Original fixed-R15 results
    # are already preserved by inspect_geometry() under engineering/.
    out=VAL/'delivery_full11'
    out.mkdir(exist_ok=True)
    with (out/'run.log').open('w',encoding='utf8') as log:
        subprocess.run([sys.executable,'-B',str(VAR/'04_validation/validate_candidate.py'),'--routes',str(BEST/'routes_l3d.json'),'--out',str(out),'--label','best_delivered','--theta-min','5','--skip-frozen'],stdout=log,stderr=subprocess.STDOUT,check=True)
    proof=read(out/'validation.json')
    assert proof['routes_sha256']==val['geometry_sha256'] and proof['supplementary_pass']
    val.update(independent_11_check_pass=proof['supplementary_pass'],independent_11_summary=proof['summary'],project_scan_minimum_mm=val['min_3d_clearance_mm'],min_3d_clearance_mm=min(val['min_3d_clearance_mm'],proof['summary']['min_3d_clearance_mm']),full_independent_report='07_final_validation/delivery_full11/validation.json')
    save(BEST/'validation.json',val)
    for sub,name,gate in [('fixed_R15','G4',5),('hard45','G6',45)]:
        write_one(name,gate,BEST/sub)
    # Conventional top-level aliases for the four requested files.
    for f in ['routes_l3d.json','per_route_loss.csv','crossing_events.csv','validation.json']:shutil.copyfile(BEST/f,ROOT/f)
if __name__=='__main__':main()

