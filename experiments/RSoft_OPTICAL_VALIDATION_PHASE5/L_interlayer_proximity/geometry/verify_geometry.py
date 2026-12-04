"""Recompute evidence from the read-only sources, check every witness and independently
optimize stratified examples using bounded two-parameter least squares."""
import csv
import json
import math
import random
import sys
import platform
from collections import Counter
from pathlib import Path

import scipy
from scipy.optimize import least_squares
import numpy as np
import shapely

from screen import AUDIT,ROOT,L,OUT,R,SCHEMES,MIGRATION_VARIANTS,load_inventory,sha

def raw_geometry(scheme,items,rec):
    name=rec['source']; path=ROOT/name
    # G5/G6/G7 are present as typed primitives and frozen hashes in Task A.
    # Do not open the historical absolute paths outside this repository.
    if not path.resolve().is_relative_to(ROOT.resolve()):
        return dict(physical_source='frozen typed archive in A',archived_route_source_sha256=rec['sha256'])
    digest=sha(path)
    assert digest==rec['sha256'],scheme
    lookup={int(r['route_id']):r for r in json.loads(path.read_text(encoding='utf-8-sig'))['routes']}
    for c in items:
        i,j=map(int,c.seg.split(':')); part=lookup[c.route]['parts'][i]
        if c.kind=='transition':
            assert part==c.p and part['z0']==c.z and part['z1']==c.endz
        else:
            assert part['primitives'][j]==c.p and part['z_mm']==c.z==c.endz
    return dict(source=str(path.relative_to(ROOT)),sha256=digest,all_primitive_dict_and_z_matches=len(items))

def coord(c,s):
    # An independent two-circular-arc expression referenced to the first-arc midpoint.
    if c.kind!='transition':return np.array(c.xyz(s))
    r=c.p['radius_mm'];theta=abs(c.p['theta_rad']);tt=s/r; dz=math.copysign(1,c.p['z1']-c.p['z0'])
    if tt<=theta:run=r*math.sin(tt);lift=r*(1-math.cos(tt))
    else:
        u=2*theta-tt
        run=r*(2*math.sin(theta)-math.sin(u))
        lift=r*(1-2*math.cos(theta)+math.cos(u))
    return np.r_[np.array(c.p['start'])+run*np.array(c.p['direction']),c.p['z0']+dz*lift]

def independent(a,b,row):
    low=np.array([float(row['s_a_min_mm'])-a.base,float(row['s_b_min_mm'])-b.base])
    high=np.array([float(row['s_a_max_mm'])-a.base,float(row['s_b_max_mm'])-b.base])
    if any(high-low<1e-9):return None
    def residual(x):return coord(a,x[0])-coord(b,x[1])
    grid=[np.array([x,y]) for x in np.linspace(low[0],high[0],7) for y in np.linspace(low[1],high[1],7)]
    grid.sort(key=lambda v:np.linalg.norm(residual(v)))
    vals=[]
    for x in grid[:4]:
        fit=least_squares(residual,x,bounds=(low,high),xtol=2e-13,gtol=2e-13,ftol=2e-13,max_nfev=120)
        vals.append(np.linalg.norm(fit.fun)*1000)
    return min(vals)

def check():
    inventory,hist=load_inventory()
    provenance=json.loads((AUDIT/'geometry_evidence.json').read_text(encoding='utf-8'))['schemes']
    summary={};by_class=Counter();totals=Counter();all_samples=[];rng=random.Random(20261202)
    prev=None;pair_class=Counter();min_transition=None
    checks={}
    for scheme in SCHEMES+MIGRATION_VARIANTS:
        items=inventory[scheme];lookup={(c.route,c.seg):c for c in items}
        raw=raw_geometry(scheme,items,provenance[scheme])
        cache=json.loads((OUT/f'{scheme}.json').read_text())
        with (OUT/f'{scheme}.csv').open(encoding='utf-8',newline='') as f:
            reservoir={};cnt=Counter();metrics=Counter();num=0;seen=set();seen_routes=set()
            for row in csv.DictReader(f):
                num+=1
                uid=row['event_id'];assert uid not in seen;seen.add(uid)
                a=lookup[int(row['route_a']),row['segment_a']];b=lookup[int(row['route_b']),row['segment_b']]
                seen_routes.update([a.route,b.route])
                lo=float(row['distance_lower_um']);hi=float(row['distance_upper_um'])
                assert lo<=hi+1e-8 and lo<=1000*R+1e-6 and hi-lo<.050002
                sa=float(row['s_a_closest_mm'])-a.base;sb=float(row['s_b_closest_mm'])-b.base
                assert -2e-8<=sa<=a.length+2e-8 and -2e-8<=sb<=b.length+2e-8
                err=abs(math.dist(a.xyz(sa),b.xyz(sb))*1000-hi)
                metrics['max_witness_residual_um']=max(metrics['max_witness_residual_um'],err)
                assert err<2.e-5,(uid,err)
                cls=row['event_class'];cnt[cls]+=1
                if cls.startswith('transition') and scheme in SCHEMES and (min_transition is None or hi<min_transition[0]):
                    min_transition=(hi,uid,lo)
                pool=reservoir.setdefault(cls,[])
                if len(pool)<3:pool.append((a,b,row))
                else:
                    n=rng.randrange(cnt[cls])
                    if n<3:pool[n]=(a,b,row)
            assert dict(cnt)==cache['event_classes'] and num==cache['counts']['events']
            for cls,pool in reservoir.items():
                for a,b,row in pool:
                    d=independent(a,b,row)
                    if d is None:continue
                    lo=float(row['distance_lower_um']);hi=float(row['distance_upper_um'])
                    err=max(lo-d,d-hi,0)
                    all_samples.append(dict(scheme=scheme,event_id=row['event_id'],event_class=cls,independent_um=d,
                                            interval_low_um=lo,interval_high_um=hi,distance_outside_interval_um=err))
            summary[scheme]=dict(**cache['counts'],by_class=dict(cnt),methods=cache['methods'],event_routes=len(seen_routes),
                                 **dict(metrics),source_evidence=raw)
            if scheme in SCHEMES:by_class.update(cnt);totals.update(cache['counts'])
    # A missing physical z must remain empty; inheritance from a different migration is forbidden.
    e0=ROOT/provenance['512_E0']['source'];j=json.loads(e0.read_text())
    assert j['physical_z_known'] is False and 'routes' not in j
    best=ROOT/provenance['512_best']['source'];assert sha(best)==provenance['512_E4']['sha256']
    # Direct raw primitive verification of the extracted G4 longitudinal/vertical/angle anchors.
    g4={ (c.route,c.seg):c for c in inventory['G4'] }
    triple=[g4[k] for k in [(165,'2:0'),(145,'2:2'),(681,'2:0')]]
    assert all(c.kind=='line' and abs(c.o[1]-6.375)<1e-10 and abs(c.e[1]-6.375)<1e-10 and c.u[0]<-.999999 for c in triple)
    lo=max(min(c.o[0],c.e[0]) for c in triple);hi=min(max(c.o[0],c.e[0]) for c in triple)
    assert abs(hi-lo-70.62896878120526)<1e-7
    checks['G4_three_guides']=dict(routes_segments=[[c.route,c.seg] for c in triple],x_extent_mm=[lo,hi],
                                    z_um=[c.z*1000 for c in triple],direction='-x',y_mm=6.375)
    checkpairs=[((610,'2:0'),(612,'0:2')),((145,'2:2'),(681,'2:0'))]
    for pair in checkpairs:
        a,b=[g4[k] for k in pair]
        assert abs(abs(a.z-b.z)-.05)<1e-10 and abs(abs(sum(x*y for x,y in zip(a.u,b.u)))-1)<1e-9
        axis=int(abs(a.u[1])>abs(a.u[0]));lo=max(min(c.o[axis],c.e[axis]) for c in [a,b]);hi=min(max(c.o[axis],c.e[axis]) for c in [a,b])
        checks[str(pair)]=dict(overlap_mm=hi-lo,dz_um=abs(a.z-b.z)*1000,projected_transverse_offset_um=abs(a.o[1-axis]-b.o[1-axis])*1000)
    worst=max(r['distance_outside_interval_um'] for r in all_samples)
    data=dict(main_scheme_names=SCHEMES,additional_migration_comparators=MIGRATION_VARIANTS,main_counts=dict(totals),
       main_event_classes=dict(by_class),per_scheme=summary,closest_transition_nominal_um_and_id=min_transition,
       worst_sample_external_residual_um=worst,independent_sample_count=len(all_samples),independent_samples=all_samples,
       analytic_roundoff_check_tolerance_um=0.005,validated=bool(worst<0.005),
       physical_z_unavailable=dict(scheme='512_E0',source=str(e0.relative_to(ROOT)),sha256=sha(e0),physical_z_known=False),
       migration_best_alias=dict(scheme='512_best',identical_to='512_E4',sha256=sha(best)),raw_G4_anchors=checks,
       board_csv_sha256=sha(L/'board_proximity_events.csv'),inventory_sha256=sha(AUDIT/'REAL_GEOMETRY_REQUIREMENTS.csv'),
       python=sys.version,scipy=scipy.__version__,numpy=np.__version__,shapely=shapely.__version__)
    (OUT/'verification.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
    print('verified',data['validated'],'independent_samples',len(all_samples),'worst_residual_um',worst,'total',totals)
    assert data['validated'],sorted(all_samples,key=lambda r:-r['distance_outside_interval_um'])[:5]
    manifest=dict(screen_sha256=sha(OUT/'screen.py'),inventory_sha256=data['inventory_sha256'],
                  scheme_sha256={name:{ext:sha(OUT/(name+ext)) for ext in ['.csv','.json']}
                                 for name in SCHEMES+MIGRATION_VARIANTS})
    (OUT/'verified_cache.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')

if __name__=='__main__':check()


