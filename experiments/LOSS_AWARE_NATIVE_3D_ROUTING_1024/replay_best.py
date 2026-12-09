"""Rebuild loss from the delivered geometry, using only this archive and NumPy/Shapely."""
import ast,csv,hashlib,importlib.util,json,math,sys,tempfile,zipfile
from collections import defaultdict
from pathlib import Path
import numpy as np
from shapely import box,STRtree

HERE=Path(__file__).resolve().parent
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj
def replay():
    routefile=HERE/'08_best_solutions/routes_l3d.json'
    receipt=json.loads((HERE/'08_best_solutions/validation.json').read_text(encoding='utf8'))
    assert hashlib.sha256(routefile.read_bytes()).hexdigest()==receipt['geometry_sha256']
    with tempfile.TemporaryDirectory() as temp:
        dest=Path(temp)
        with zipfile.ZipFile(HERE/'01_optical_model/source_snapshot.zip') as z:
            for n in z.namelist():
                if n.startswith(('optics/','RSoft_FINAL/','phase4/scripts/analytic_geometry.py','phase4/scripts/geometry_mapping.py')):
                    z.extract(n,temp)
        db=module('candidate',next((dest/'optics/10_optical_database').glob('*/optical_model.py')))
        geometry=module('analytic',dest/'phase4/scripts/analytic_geometry.py')
        # Import only the archived geometry functions, avoiding RSoft job-launch
        # dependencies of the original script's command-line entry point.
        file=dest/'phase4/scripts/geometry_mapping.py'
        tree=ast.parse(file.read_text(encoding='utf8'))
        tree.body=[node for node in tree.body if isinstance(node,ast.FunctionDef) and node.name in ('route_parts','analytic_events','foot')]
        ns=dict(np=np,math=math,defaultdict=defaultdict,box=box,STRtree=STRtree,bounds=geometry.bounds,intersections=geometry.intersections,length=geometry.length)
        exec(compile(tree,str(file),'exec'),ns)
        routes=json.loads(routefile.read_text(encoding='utf8'))['routes']
        terms,levels=ns['route_parts'](routes)
        values={}
        for i,m in terms.items():
            pieces,_,_=db.legacy()._route_terms(dict(m,crossings=[]),'fund')
            values[i]=sum(pieces[k]['value'] for k in ('propagation','s_bend','planar_bend'))
        events=ns['analytic_events'](levels)
        # Resolve only qualified historical curved candidates, preserving direction.
        with (HERE/'00_baseline_audit/G4/crossing_events.csv').open(encoding='utf-8-sig') as f:
            matched=[e for e in csv.DictReader(f) if abs(float(e['loss_a_db'])-float(e['loss_b_db']))>1e-9]
        for e in events:
            a=e['angle_deg'];straight=db.crossing_loss(a,'fund',dict(structure='line_line',solver='BeamPROP' if a<40 else 'FullWAVE'))['value']
            if straight is None:raise ValueError(e)
            pair=[straight,straight]
            for ref in matched:
                if all(abs(float(e[k])-float(ref[k]))<1e-6 for k in ('route_a','route_b','x_mm','y_mm','z_mm','angle_deg','kappa_a_mm_inv','kappa_b_mm_inv')):
                    pair=[float(ref['loss_a_db']),float(ref['loss_b_db'])]
            values[e['route_a']]+=pair[0]; values[e['route_b']]+=pair[1]
        with (HERE/'08_best_solutions/per_route_loss.csv').open(encoding='utf-8-sig') as f:
            expected={int(r['route_id']):float(r['total_db']) for r in csv.DictReader(f)}
        assert len(values)==len(expected)==1024
        err=max(abs(v-expected[i]) for i,v in values.items())
        assert err<2e-8
        v=np.array(list(values.values()))
        print(json.dumps(dict(routes=len(v),events=len(events),mean_db=v.mean(),p95_db=np.percentile(v,95),max_db=max(v),efficiency=np.mean(10**(-v/10)),maximum_route_replay_error_db=err),indent=2))
if __name__=='__main__':replay()

