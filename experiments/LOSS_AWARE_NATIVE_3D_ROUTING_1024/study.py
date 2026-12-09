"""Shared I/O, pinned source locations and candidate optical evaluator."""
from pathlib import Path
import csv, gzip, hashlib, json, math, os, sys
from collections import Counter
from functools import lru_cache
import numpy as np

ROOT = Path(__file__).resolve().parent
PROJECT = Path(os.environ.get('LOSS_AWARE_PROJECT', ROOT.parent))
REPO = Path(os.environ.get('LOSS_AWARE_1217', Path.home()/'rsoft-crossing-closeout-integrate'))
ANGLE = REPO/'experiments/RSoft_CROSSING_ANGLE_CONVERGENCE'
VAR = PROJECT/'1217-report-materials/experiments/variable_bend_radius_1024'
OLD = PROJECT/'work/1130-report-materials'
ROUTER = PROJECT/'OpticalWaveguideRouter2D'
FROZEN = VAR/'00_baseline_frozen'
REPLAY = ROOT/'00_baseline_audit/replay'
P4 = PROJECT/'experiments/RSoft_OPTICAL_VALIDATION_PHASE4/scripts'
for folder in [ROUTER, VAR/'02_engine', P4, ANGLE/'11_board_evaluation']:
    sys.path.insert(0,str(folder))
import evaluate_frozen_boards as historical
import geometry_mapping as gm
from four_side_1024.fanout1024.coldstart20 import bootstrap as profile
profile.assert_20_height_profile('loss-aware study')
db = historical.optical_db
legacy = db.legacy()
def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def save(path,obj):
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    pending=path.with_suffix(path.suffix+'.tmp')
    pending.write_text(json.dumps(obj,ensure_ascii=False,indent=1,allow_nan=False,default=lambda v:v.item()),encoding='utf-8')
    pending.replace(path)
def rows(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt',newline='',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
def table(path,data):
    data=list(data)
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in data for k in r)))
        w.writeheader()
        w.writerows(data)
def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def evidence():
    return rows(PROJECT/'experiments/RSoft_OPTICAL_VALIDATION_PHASE3/09_scheme_comparison/frozen_geometry_evidence.csv')
def geom_path(name):
    return ROOT/'00_baseline_audit'/name/'routes_l3d.json'
def source_boards():
    return {r['scheme']:read(geom_path(r['scheme'])) for r in evidence()}
def arcs(route):
    return [p for f in route['parts'] for p in f.get('primitives',[]) if p['kind']=='arc']
def intrinsic(route):
    metrics=gm.route_parts([route])[0][int(route['route_id'])]
    for tr in [p for p in route['parts'] if p['kind']=='transition']:
        h=abs(tr['z1']-tr['z0'])*1000
        exact=2*tr['radius_mm']*math.acos(1-h/(2000*tr['radius_mm']))
        if abs(h-round(h))>1e-6 or abs(exact-tr['length_mm'])>1e-7:
            raise ValueError(('invalid lift',tr))
    terms,lifts,_=legacy._route_terms(dict(metrics,crossings=[]),'fund')
    values=[terms[k]['value'] for k in ('propagation','planar_bend','s_bend')]
    if None in values:
        raise ValueError(('outside model',route['route_id'],terms))
    return [*values,sum(r['numerical_uncertainty'] for r in lifts)]
@lru_cache(maxsize=100000)
def cross(angle):
    if not 5<=angle<=90:
        raise ValueError(('outside engineering angle',angle))
    rec=db.crossing_loss(angle,'fund',dict(structure='line_line',solver='BeamPROP' if angle<40 else 'FullWAVE'))
    return rec['value'],rec['numerical_sensitivity_db']+rec['validation_error_db']
def key(e):
    a,b=sorted((int(e['route_a']),int(e['route_b'])))
    return a,b,*(round(float(e[k]),5) for k in ('z_mm','x_mm','y_mm'))
@lru_cache(maxsize=1)
def native():
    matches=[e for e in rows(REPLAY/'event_model_overlay.csv') if e['scope']=='fund' and e['v2_matched_native_candidate_db']]
    events={int(e['event_id']):e for e in rows(historical.FROZEN/'04_geometry_mapping/G4_events.csv')}
    return [(events[int(e['event_id'])],int(e['source_route']),float(e['v2_substitute_db']),float(e['v2_substitute_width_db'])) for e in matches]
def event_losses(e):
    angle=float(e['angle_deg'])
    loss,width=cross(angle)
    vals=[loss,loss,width,width]
    if e.get('structure')=='arc_arc':
        for original,source,val,err in native():
            if key(e)==key(original) and abs(angle-float(original['angle_deg']))<2e-5 and all(abs(float(e[k])-float(original[k]))<1e-7 for k in ('kappa_a_mm_inv','kappa_b_mm_inv')):
                side=int(int(e['route_a'])!=source)
                vals[side]=val
                vals[2+side]=err
    return vals
def full_board(routes,name):
    metrics,levels=gm.route_parts(routes)
    events=gm.analytic_events(levels)
    base=np.array([intrinsic(r) for r in sorted(routes,key=lambda x:int(x['route_id']))])
    budget=np.zeros((1024,7))
    budget[:,:3]=base[:,:3]
    budget[:,4]=base[:,3]
    for e in events:
        a,b=int(e['route_a'])-1,int(e['route_b'])-1
        va,vb,wa,wb=event_losses(e)
        for i,v,w in [(a,va,wa),(b,vb,wb)]:
            budget[i,3]+=v
            budget[i,5]+=w
            budget[i,6]+=1
        e.update(loss_a_db=va,loss_b_db=vb,pressure_a_db=wa,pressure_b_db=wb)
    return budget,events
def summary(budget,events):
    total=budget[:,:4].sum(1)
    efficiency=np.mean(10**(-total/10))
    return dict(routes=len(total),routed_fraction=len(total)/1024,events=len(events),pairs=len({tuple(sorted((int(e['route_a']),int(e['route_b'])))) for e in events}),min_angle_deg=min(float(e['angle_deg']) for e in events),mean_db=total.mean(),median_db=np.median(total),p95_db=np.percentile(total,95),p99_db=np.percentile(total,99),max_db=total.max(),propagation_db=budget[:,0].mean(),planar_db=budget[:,1].mean(),lift_db=budget[:,2].mean(),crossing_db=budget[:,3].mean(),eta=efficiency,equivalent_db=-10*np.log10(efficiency),stress_low_db=np.mean(total-budget[:,1]-budget[:,4]-budget[:,5]),stress_high_db=np.mean(total+budget[:,4]+budget[:,5]),total_length_mm=budget[:,0].sum()/.005,max_length_mm=budget[:,0].max()/.005,mean_length_mm=budget[:,0].mean()/.005)

