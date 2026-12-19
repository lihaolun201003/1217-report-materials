"""Preserve the old prospective locks and the board budgets before reviewing any new route."""
from pathlib import Path
import hashlib,json,sys,csv
B=Path(__file__).resolve().parent;R=B.parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import table,read,sha,save,load,V
H=V/'07_loss_model_fitting/propagator/full_route'
def rows(f):
    with f.open(encoding='utf-8-sig',newline='') as h:
        yield from csv.DictReader(h)
def make():
    plans=[];hashes={}
    for model,p,file,k,src in [('fixed',H,'declaration.json','locked_routes.csv','model'),
                   ('variable',H/'variable_reference','lock.json','predictions.csv','frozen_inputs')]:
        lock=load(p/file)
        assert sha(p/k)==lock['predictions']
        for f,h in lock[src].items():
            assert sha(V/f)==h
            hashes[f]=h
        for f in (p/file,p/k):hashes[str(f.relative_to(V))]=sha(f)
        for q in read(p/k):
            if not q['requested_native']:continue
            plans.append(dict(model=model,board=q['board'],route_id=q['route_id'],grid=q['tier'],
              original_tier=q['requested_native'],fund_db=q['fund_db'],guided_db=q['guided_db'],
              geometry_sha256=q['route_hash'],seq_sha256=q['seq_key'],registered=lock['utc'],lock_sha256=sha(p/file),prediction_sha256=lock['predictions']))
    assert len(plans)==52 and len(set((x['board'],x['route_id'],x['grid']) for x in plans))==26
    table(B/'locked_predictions_52.csv',plans)
    budgets=[]
    for f,boards in [(V/'per_route_loss.csv',{'Z1778','Z2177','Z2188'}),
                (V/'11_loss_aware_milp/per_route_loss.csv',{'O0','O1','O2'})]:
        hashes[str(f.relative_to(V))]=sha(f)
        for q in rows(f):
            if q['board'] not in boards:continue
            keys=('board','route_id','scope','route_hash','length_mm','propagation_db','total_db','lo_db','hi_db',
              'same_M_total_db','same_F_total_db','lifts','spatial_parts','vertical_transitions','n_unconverged')
            budgets.append({k:q[k] for k in keys})
    assert len(budgets)==12288
    old={(r['route_id'],r['scope']):r for r in budgets if r['board']=='Z1778'}
    for q in budgets:
        if q['board']=='O0':
            u=old[q['route_id'],q['scope']]
            assert q['route_hash']==u['route_hash']
            assert abs(float(q['total_db'])-float(u['total_db']))<1.e-9
    table(B/'frozen_route_budgets.csv',budgets)
    for f in ('04_parameter_sweep/initial.json','04_parameter_sweep/adaptive.json','01_geometry_extraction/matched_endpoints.csv',
              '04_parameter_sweep/controlled_contrasts.csv','06_physical_mechanism/whole/matched/predictions.csv',
              '07_loss_model_fitting/propagator/full_route/comparison_coverage.csv'):
        hashes[f]=sha(V/f)
    save(B/'source_locks.json',dict(source_root=str(V),files=hashes,budgets_sha256=sha(B/'frozen_route_budgets.csv'),
          locked_predictions_sha256=sha(B/'locked_predictions_52.csv')))
    print('frozen',len(budgets),'rows and',len(plans),'comparisons')
if __name__=='__main__':make()
