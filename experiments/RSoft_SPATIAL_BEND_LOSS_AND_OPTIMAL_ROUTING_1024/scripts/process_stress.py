"""Independent finite differences for assumed fabrication / operating scenarios.
No vendor tolerance is inferred. Deformed centreline joins remain tangent
continuous. Nonidentity affine maps are sensitivities, not new feasible routes.
"""
from batch import task,dispatch,valid,location
from field import LEVELS,Config,vertical
from dataclasses import replace
from recipes import *
from functools import lru_cache
from collections import defaultdict,Counter
from scipy.spatial.transform import Rotation
from numpy.polynomial.legendre import leggauss
import argparse
OUTDIR=ROOT/'12_robustness'
SKETCH=dict(width_minus=dict(core=6.75),width_plus=dict(core=7.25),
            contrast_minus=dict(ni=1.506175),contrast_plus=dict(ni=1.506825),
            lambda_minus=dict(wave=1.29),lambda_plus=dict(wave=1.33))
AFFINE={'pitch_minus':(1.,.98),'pitch_plus':(1.,1.02),'xy_minus':(.999,1.),'xy_plus':(1.001,1.)}
TEST=list(SKETCH)+list(AFFINE)
QUAD,WEIGHTS=leggauss(6)
def vertical_primitive(h):
    th=math.acos(1.-h/30000.)
    return derive([dict(kind='transition',z0=0.,z1=h/1000.,radius_mm=15.,start=[0.,0.],end=[30*math.sin(th),0.])])

def affine(db,xy,z,res=.50):
    """Each original circle becomes a planar ellipse. Its geodesic rotation
    of the tangent and the 6-point Gauss integral of speed are matched over
    each interval. Lines and uniformly scaled circles remain exact.
    """
    M=np.diag([xy,xy,z])
    initial=db['analytic'][0]
    first=unit(M@initial['t'])
    ex=unit(np.cross([0.,0.,1.],first));ey=np.cross(first,ex)
    seq=[];r0=math.inf;prev=first
    for a in db['analytic']:
        start=unit(M@a['t'])
        assert np.linalg.norm(start-prev)<2.e-7
        if a['center'] is None:
            L=np.linalg.norm(M@np.subtract(a['q'],a['p']))*1000
            seq.append([L,0.,0.]);prev=unit(M@a['v']);continue
        theta=a['angle_rad'];R=a['radius_mm']
        u=M@a['t']; v=M@unit(np.subtract(a['center'],a['p']))
        n=unit(np.cross(u,v))
        # Exact extrema of |dr/ds| for this ellipse, including both ends.
        ext=[0.,theta]
        for j in range(-4,5):
            b=.5*math.atan2(2*u@v,u@u-v@v)+math.pi*.5*j
            if 0<=b<=theta:ext.append(b)
        speed=lambda b:np.linalg.norm(np.cos(b)[...,None]*u+np.sin(b)[...,None]*v,axis=-1)
        r0=min(r0,float(R*min(speed(np.array(ext)))**3/np.linalg.norm(np.cross(u,v))))
        N=1 if np.linalg.norm(u-v)<1.e-12 or abs(xy-z)<1.e-12 or (abs(u[2])+abs(v[2])<1.e-12) else math.ceil(R*theta/res)
        p=np.linspace(0,theta,N+1)
        ts=np.cos(p[:,None])*u+np.sin(p[:,None])*v
        ts/=np.linalg.norm(ts,axis=1)[:,None]
        alpha=np.arctan2(np.linalg.norm(np.cross(ts[:-1],ts[1:]),axis=1),np.einsum('ij,ij->i',ts[:-1],ts[1:]))
        L=R*theta/(2*N)*(speed(p[:-1,None]+theta/(2*N)*(QUAD+1))@WEIGHTS)
        for j,(t,l,beta) in enumerate(zip(ts[:-1],L,alpha)):
            kvec=np.cross(n,t)*beta/l
            seq.append([l*1000.,ex@kvec*.001,ey@kvec*.001])
            rot=Rotation.from_rotvec(n*beta)
            ex=rot.apply(ex);ey=rot.apply(ey)
        prev=ts[-1]
        assert np.linalg.norm(prev-unit(M@a['v']))<1.e-6 and abs(prev@ex)<2.e-7 and abs(prev@ey)<2.e-7
    return dict(sequence=seq,length_mm=math.fsum(s[0] for s in seq)/1000.,min_radius_mm=r0,
              slope_max=z/xy*db['stats']['max_abs_slope'],h_um=z*db['stats']['dz_um'])

def samples(group):
    data=jread(G/'centerlines.json')
    must=list(dict.fromkeys(a['id'] for a in cread(G/'occurrences.csv') if a['board']=='Z1778'))
    for v in cread(G/'matched_endpoints.csv'):
        if v['route_id'] in ('637','897'):must.extend([v['new_id'],v['control_id']])
    ids=sorted({k for a in read_recipes(['LIB']) for _,k in a['special']})
    assert len(ids)==84
    test_cases={'V'+str(h):vertical_primitive(h) for h in [*range(50,451,50),700]}
    if group=='priority':return {**test_cases,**{k:data[k] for k in must}}
    if group=='library':return {k:data[k] for k in ids if k not in must}
    if group=='check':
        names=[a['id'] for a in cread(G/'occurrences.csv') if a['board']=='Z1778' and int(a['route_id']) in (117,593,741)]
        names+=['V50','V100','V200','V300','V450',*[v for r in cread(G/'matched_endpoints.csv') if r['route_id']=='637' for v in [r['new_id'],r['control_id']]]]
        return {k:({**data,**test_cases})[k] for k in names}
    raise KeyError(group)

def scenarios(group):
    data=samples(group)
    fine=group=='check'; base='F' if fine else 'M'
    for op in TEST+(['pitch_plus_refined','xy_minus_refined'] if fine else []):
        typ=op.replace('_refined','')
        cfg=replace(LEVELS[base],**SKETCH.get(typ,{}))
        for k,d in data.items():
            if typ in AFFINE:
                a=affine(d,*AFFINE[typ],res=.125 if '_refined' in op else .50)
                seq=a['sequence']
                stats={p:v for p,v in a.items() if p!='sequence'}
            else:
                seq=vertical(int(k[1:])) if k.startswith('V') else d['sequence']
                stats=dict(length_mm=d['stats']['length_mm'],min_radius_mm=d['stats']['r_min_mm'],
                         slope_max=d['stats']['max_abs_slope'],h_um=d['stats']['dz_um'])
            j=task(k,'fab_'+op+'_'+base,seq,cfg=cfg)
            yield j,dict(id=k,scope=group,scenario=op,base=base,**stats,core_um=cfg.core,ncore=cfg.ni,wave_um=cfg.wave,
                  subsections=len(seq),nominal_mm=d['stats']['length_mm'],nominal_rmin_mm=d['stats']['r_min_mm'],
                  nominal_slope=d['stats']['max_abs_slope'],nominal_height_um=d['stats']['dz_um'])

def prepare(label):
    jobs=[];rows=[];summary=Counter()
    for j,v in scenarios(label):
        jobs.append(j);rows.append(v)
        summary[v['scenario']]+=v['length_mm']
    cwrite(OUTDIR/(label+'_design.csv'),rows)
    print(label,len(jobs),'mm',round(sum(summary.values()),2),'max subdivisions',max(r['subsections'] for r in rows),flush=True)
    return jobs

def gather(labels):
    rows=[]
    for label in labels:
        for j,v in scenarios(label):
            assert valid(j),(j['id'],j['tier'])
            p=location(j)/'result.json';q=jread(p)
            c=S/'field'/j['id']/v['base']/'result.json'
            b=jread(c)
            assert abs(q['sample']['length_um']-2*j['options']['lead']-1000*v['length_mm'])<1.e-5
            row=dict(**v,change_in_propagation_db=(v['length_mm']-v['nominal_mm'])*.005,
                 trial_sha256=sha(p),matched_sha256=sha(c),beta0=q['sample']['neff'][0],beta1=q['sample']['neff'][1])
            for scope in ('fund','guided'):
                k=scope+'_db'
                row.update({k:q[k],'nominal_'+k:b[k],'change_'+k:q[k]-b[k]})
            rows.append(row)
    if not rows:return
    by={(r['id'],r['base'],r['scenario']):r for r in rows}
    assert len(by)==len(rows)
    controls=[]
    for r in rows:
        if r['base']!='F':continue
        case=r['scenario'].replace('_refined','')
        compare='F' if case!=r['scenario'] else 'M'
        base=by.get((r['id'],compare,case))
        if base is None:continue
        controls.append(dict(id=r['id'],scenario=r['scenario'],comparison='subdivision' if compare=='F' else 'grid',
             delta_length_um=(r['length_mm']-base['length_mm'])*1e3,
             delta_response_fund_db=r['change_fund_db']-base['change_fund_db'],
             delta_response_guided_db=r['change_guided_db']-base['change_guided_db']))
    cwrite(OUTDIR/'change_in_blocks.csv',rows)
    cwrite(OUTDIR/'process_checks.csv',controls)
    print('non-planar perturbed observations',len(rows),'refinement checks',len(controls),flush=True)
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',nargs='+',choices=['priority','library','check'])
    p.add_argument('--workers',type=int,default=0);p.add_argument('--collect',action='store_true')
    a=p.parse_args()
    if a.collect:gather(a.label)
    else:
        for label in a.label:
            jobs=prepare(label)
            if a.workers:dispatch(jobs,'fab_'+label,a.workers)

