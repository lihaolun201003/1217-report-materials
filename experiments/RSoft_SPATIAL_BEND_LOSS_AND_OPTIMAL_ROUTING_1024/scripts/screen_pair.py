"""Compare two hypothetical pose-matched E/F structures with the locked s24w model.
This *never* writes optical costs to the finite catalogue. The three 'tiers'
change calibration data only; they do not constitute a mesh study or a bound.
"""
import os
if __name__=='__main__':
    for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[var]='1'
import argparse,json,math
from functools import lru_cache
from common import sha,uid,jread
from sweep import matched
import modal_proxy as model
import sem
TIERS=('M','F','U')
LEVEL='s24w'
PARAMS=('heading_change_deg','rise_um','radius_mm')
@lru_cache(maxsize=1)
def setup():
    cfg=jread(model.OUT/(LEVEL+'_configuration.json'))
    cal=model.calibrate(TIERS)
    if not (cfg['implementation']==sha(model.__file__) and cfg['sem']==sha(sem.__file__)
            and cfg['config']==sem.CONFIGS[LEVEL].slug() and cfg['calibration']==cal):
        raise RuntimeError('Locked calibration or solver has changed')
    s,ops=model.compiled(cal,LEVEL)
    s.cache=False
    return s,ops,cfg

def screen(theta,height,radius):
    if not __debug__:raise RuntimeError('Geometry and propagation checks require Python without -O')
    if (any(type(x) not in (int,float) or not math.isfinite(x) for x in (theta,height,radius))
        or not (5<=theta<=90 and 50<=abs(height)<=450 and 15<=radius<=50)):
        return dict(status='out_of_domain',limits='5..90 deg, |rise| 50..450 um, radius 15..50 mm',
                    predictions=None,catalog_eligible=False)
    shapes=matched(float(theta),float(height),float(radius))
    s,ops,cfg=setup()
    results={}
    for row in shapes.values():
        family=row['family']
        stats=row['stats']
        a=model.propagate(s,ops,row['sequence'])
        L=stats['length_mm']
        for p in a.values():
            assert abs(p['length_um']-1000*L)<1.e-6
        results[family]=dict(sequence_um_inv_um=row['sequence'],pose={k:stats[k] for k in
            ('start_mm','end_mm','t_in','t_out')},max_abs_slope=stats['max_abs_slope'],
            length_mm=L,propagation_db=.005*L,by_calibration={k:{t:a[k][t] for t in
                ('fund_db','guided_db','window_db')} for k in TIERS})
    e=results['E'];f=results['F']
    for k,v in e['pose'].items():assert math.dist(v,f['pose'][k])<1.e-8
    diff={}
    for k in TIERS:
        u={sc:f['by_calibration'][k][sc]-e['by_calibration'][k][sc] for sc in ('fund_db','guided_db')}
        u['propagation_db']=f['propagation_db']-e['propagation_db']
        u['fund_incl_propagation_db']=u['fund_db']+u['propagation_db']
        u['guided_incl_propagation_db']=u['guided_db']+u['propagation_db']
        diff[k]=u
    return dict(status='engineering_screen_only',catalog_eligible=False,model='straight_'+LEVEL,
        config_sha256=uid(cfg),query=dict(zip(PARAMS,[theta,height,radius])),
        fixed=dict(wavelength_um=1.31,core_width_um=7.,core_height_um=7.,n_core=1.5065,n_clad=1.5,
                   alpha_db_per_cm=.05,run_mm_each_side=2.,peak_angle_ratio=4.),
        predictions=results,F_minus_E_db=diff,
        note='No native simulation or routability claim. De-embedded predictions. M/F/U change straight calibration, not meshes or confidence limits.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for var in PARAMS:p.add_argument(var,type=float)
    a=p.parse_args()
    result=screen(*(getattr(a,k) for k in PARAMS))
    print(json.dumps(result,allow_nan=False,indent=2))
    raise SystemExit(0 if result['predictions'] is not None else 2)

