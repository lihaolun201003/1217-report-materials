"""Independent M-grid fabrication stresses. These are assumed one-factor
changes, not process distributions, tolerances or retargeted feasible boards.

Planar arcs are invariant under a vertical scaling. Conversely a non-planar
component must be integrated along its whole deformed 3-D centreline. All
between-block propagation is charged once at the actual deformed length.
"""
from common import *
from process_stress import TEST,AFFINE,OUTDIR,read_recipes,G
from postbeam import NR
from ledger import compressed
from collections import defaultdict,Counter
from functools import lru_cache
import argparse,gzip
DEST=OUTDIR/'board'
FILES=[OUTDIR/(name+'_design.csv') for name in ('priority','library')]
T=['fund','guided']
def geometry():
    p={a['group_id']:(float(a['total_length_mm']),float(a['r_min'])) for a in cread(G/'planar_domains.csv') if a['LIB']}
    design={}
    for f in FILES:
        for r in cread(f):
            assert r['base']=='M' and r['scenario'] in TEST
            k=r['scenario'],r['id'];assert k not in design
            design[k]=[float(r[x]) for x in ('nominal_mm','length_mm','min_radius_mm','slope_max','nominal_rmin_mm','nominal_slope')]
    assert len(p)==10238 and len(design)==980
    return p,design
def read_shift():
    # k -> [nominal fundamental, nominal 3-mode], (k,scenario) -> changed.
    nominal={};changed={}
    for a in cread(NR/'planar_blocks.csv'):
        if a['tier']!='M':continue
        k=a['group_id'];assert k not in nominal
        nominal[k]=tuple(float(a[s+'_db']) for s in T)
    with gzip.open(OUTDIR/'planar_response.csv.gz','rt',encoding='utf-8-sig',newline='') as f:
        for a in csv.DictReader(f):
            k=a['id'];name=a['scenario'];v=nominal[k]
            assert not name.startswith('pitch') and (name,k) not in changed
            w=tuple(float(a[s+'_db']) for s in T)
            for j,s in enumerate(T):assert abs(w[j]-v[j]-float(a['change_'+s+'_db']))<1.e-10
            changed[name,k]=w
    assert len(nominal)==13414 and len(changed)==10238*8
    for a in cread(OUTDIR/'change_in_blocks.csv'):
        if a['base']!='M':continue
        k=a['id'];name=a['scenario']
        v=tuple(float(a['nominal_'+s+'_db']) for s in T)
        w=tuple(float(a[s+'_db']) for s in T)
        assert v==nominal.setdefault(k,v)
        assert (name,k) not in changed
        for j,s in enumerate(T):assert abs(w[j]-v[j]-float(a['change_'+s+'_db']))<1.e-10
        changed[name,k]=w
    assert len(changed)==10238*8+980
    assert all(np.isfinite(v).all() for v in changed.values())
    return nominal,changed
def groups(q):
    return q['planar_ids'],q['vertical_ids'],[k for h,k in q['special']]
def deformed(q,op,p,design):
    blocks,verts,space=groups(q)
    non=verts+space
    xy,z=AFFINE.get(op,(1.,1.))
    dyn=[design[op,k] for k in non]
    B=sum(p[k][0] for k in blocks)
    flat=q['length_mm']-sum(u[0] for u in dyn)
    assert flat>=B-1.e-5
    length=flat*xy+sum(u[1] for u in dyn)
    if op not in AFFINE:assert abs(length-q['length_mm'])<1.e-7
    sag=[xy*p[k][1] for k in blocks]+[u[2] for u in dyn]
    slope=max([0.]+[u[3] for u in dyn])
    nom_slope=max([0.]+[u[5] for u in dyn])
    assert abs(slope-nom_slope*z/xy)<1.e-8
    return dict(length_mm=length,nominal_mm=q['length_mm'],nonflat_blocks=len(non),
             propagation_db=.005*length,change_propagation_db=.005*(length-q['length_mm']),
             min_radius_mm=min(sag,default=None),below_15mm=any(v<15.-1.e-7 for v in sag),
             slope_max=slope,nominal_slope=nom_slope)
def selected(tags):
    pool={r['route_hash']:r for r in read_recipes(['LIB'])}
    assert len(pool)==9427
    out={}
    for tag in tags:
        if tag=='Z1778':a=list(read_recipes([tag]))
        else:
            from spatial import routes
            path=ROOT/'11_loss_aware_milp'/tag/'routes_ramp.json'
            a=[pool[uid(v)] for v in routes(path)]
        assert all(r['route_hash'] in pool for r in a)
        assert [r['route_id'] for r in a]==list(range(1,1025))
        out[tag]=a
    return pool,out

def test_geometry(full=False):
    p,design=geometry()
    lib,board=selected(['Z1778'])
    by={'Z1778':board['Z1778']}
    if full:by['LIB']=list(lib.values())
    out=[]
    for tag,items in by.items():
        for name in [*AFFINE,'width_minus']:
            # width_minus is a shape-only change with nominal centreline
            z=[deformed(q,name,p,design) for q in items]
            out.append(dict(tag=tag,setting=name if name in AFFINE else 'nominal',n=len(z),
              mean_length_mm=mean([r['length_mm'] for r in z]),mean_change_propagation_db=mean([r['change_propagation_db'] for r in z]),
              min_radius_mm=min(v['min_radius_mm'] for v in z if v['min_radius_mm'] is not None),
              max_slope=max(v['slope_max'] for v in z),n_routes_below_15mm=sum(r['below_15mm'] for r in z)))
    cwrite(DEST/'affine_geometry.csv',out)
    for r in out:print(r,flush=True)
def compute(q,name,p,design,nominal,changed):
    groups0=groups(q);g=deformed(q,name,p,design)
    trial=[];control=[]
    for j,keys in enumerate(groups0):
        control.append([nominal[k] for k in keys])
        # Exact horizontal invariance is the only substitution allowed.
        trial.append([nominal[k] if j==0 and name.startswith('pitch') else changed[name,k] for k in keys])
    nbad=sum(min(row)<-1.e-8 for group in trial for row in group)
    result=[]
    for i in range(2):
        components={}
        for k,u,v in zip(['planar','vertical','spatial'],trial,control):
            val=math.fsum(w[i] for w in u);old=math.fsum(w[i] for w in v)
            components[k+'_M_db']=val;components['change_'+k+'_db']=val-old
        y=g['propagation_db']+math.fsum(components[k+'_M_db'] for k in ('planar','vertical','spatial'))
        x=q['length_mm']*.005+math.fsum(v[i] for group in control for v in group)
        change=g['change_propagation_db']+math.fsum(components['change_'+k+'_db'] for k in ('planar','vertical','spatial'))
        assert abs(change-(y-x))<1.e-9 and np.isfinite([y,x,change]).all()
        result.append(dict(route_hash=q['route_hash'],route_id=q['route_id'],scenario=name,scope=T[i],**g,
             trial_M_db=y,control_M_db=x,change_M_db=change,signed_negative_component_count=nbad,**components))
    return result
def summary(rows):
    by=defaultdict(list)
    for v in rows:by[v['board'],v['scenario'],v['scope']].append(v)
    out=[]
    for (tag,name,s),group in by.items():
        assert [a['route_id'] for a in group]==list(range(1,1025))
        v=lambda k:np.array([a[k] for a in group])
        y=v('trial_M_db');x=v('control_M_db');d=y-x
        z=v('v3_plus_delta_db')
        comp=['change_propagation_db','change_planar_db','change_vertical_db','change_spatial_db']
        out.append(dict(board=tag,scenario=name,scope=s,n=len(d),nominal_M_db=x.mean(),mean_M_db=y.mean(),
          p95_M_db=np.quantile(y,.95),worst_M_db=max(y),worst_M_route=int(y.argmax()+1),
          mean_change_db=d.mean(),p95_of_change_db=np.quantile(d,.95),largest_increase_db=max(d),
          largest_increase_route=int(d.argmax()+1),worst_abs_change_db=max(abs(d)),largest_decrease_db=min(d),
          p95_change_db=np.quantile(y,.95)-np.quantile(x,.95),change_of_max_db=max(y)-max(x),
          v3_plus_delta_mean_db=z.mean(),v3_plus_delta_p95_db=np.quantile(z,.95),v3_plus_delta_max_db=max(z),
          nominal_v3_mean_db=v('nominal_v3_db').mean(),mean_length_mm=v('length_mm').mean(),
          **{k:float(v(k).mean()) for k in comp},n_negative_blocks=int(v('signed_negative_component_count').sum()),
          min_radius_mm=min(r['min_radius_mm'] for r in group if r['min_radius_mm'] is not None),
          max_slope=max(v('slope_max')),n_routes_below_15mm=int(v('below_15mm').sum())))
    return out
def evaluate(tags):
    from board import require_accepted,budget
    gate=require_accepted();p,design=geometry();nominal,changed=read_shift()
    lib,items=selected(tags)
    unique={r['route_hash']:lib[r['route_hash']] for group in items.values() for r in group}
    nominal3={(k,sc):budget(q,sc)['total_db'] for k,q in unique.items() for sc in T}
    out=[];summ=[]
    for tag,rows in items.items():
        by=[]
        for q in rows:
            assert q['board'] in ('LIB','Z1778')
            for name in TEST:
                for val in compute(q,name,p,design,nominal,changed):
                    x=nominal3[q['route_hash'],val['scope']]
                    by.append(dict(board=tag,**val,nominal_v3_db=x,v3_plus_delta_db=x+val['change_M_db']))
        t=summary(by);summ+=t
        assert len(t)==2*len(TEST)
        f=DEST/(tag+'_trial.csv.gz');compressed(f,list(by[0]),(list(r.values()) for r in by))
        print(tag,'fundamental mean shifts',[(r['scenario'],round(r['mean_change_db'],7)) for r in t if r['scope']=='fund'],flush=True)
    cwrite(DEST/'process_board_summary.csv',summ)
    stress=[]
    for tag in tags:
        for scope in T:
            rows=[r for r in summ if (r['board'],r['scope'])==(tag,scope)]
            for feature in ('width','contrast','lambda','pitch','xy'):
                l,h=[next(r for r in rows if r['scenario']==feature+'_'+k) for k in ('minus','plus')]
                stress.append(dict(board=tag,scope=scope,variable=feature,minus_db=l['mean_change_db'],plus_db=h['mean_change_db'],
                   half_range_db=.5*(h['mean_change_db']-l['mean_change_db']),even_change_db=.5*(h['mean_change_db']+l['mean_change_db']),
                   largest_abs_route_change_db=max(l['worst_abs_change_db'],h['worst_abs_change_db'])))
    cwrite(DEST/'sensitivity_by_factor.csv',stress)
    jwrite(DEST/'identity.json',dict(release=gate['release'],boards=tags,grid='independent scalar M',
          method='signed change in matched M grid. All individual parameter ranges hypothetical. No system yield model.',
          inputs={a.relative_to(ROOT).as_posix():sha(a) for a in [*FILES,OUTDIR/'change_in_blocks.csv',OUTDIR/'planar_response.csv.gz',NR/'planar_blocks.csv']}))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tags',nargs='*',default=['Z1778'])
    p.add_argument('--geometry',action='store_true');a=p.parse_args()
    if a.geometry:test_geometry(True)
    else:evaluate(a.tags)

