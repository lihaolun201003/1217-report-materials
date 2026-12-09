"""Full individual replays, selected engineering validations and sensitivity scenarios."""
import argparse, itertools, shutil
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from study import *
from validate import inspect_geometry,materialize,VAL
EX=ROOT/'05_angle_constraint_experiments'
BANK=ROOT/'04_joint_geometry_optimization'
def identity(r):
    key=r['start']+' '+','.join(map(str,sorted(r['route_ids'])))
    return r['start']+'_'+hashlib.sha256(key.encode()).hexdigest()[:12]
def collection():
    return [dict(read(p),run=p.stem) for p in sorted((EX/'runs').glob('*.json'))]
def select(runs):
    chosen={}
    for r in runs:
        if r['status']!='searched':continue
        k=(r['start'],r['mode'],r['theta'])
        crit='max_db' if r['mode']=='tailmax' else 'p95_db' if r['mode']=='tail95' else 'events' if r['mode']=='A' else 'mean_db'
        score=(r[crit],r['mean_db'])
        if k not in chosen or score<chosen[k][0]:
            chosen[k]=(score,r)
    return list({identity(r):r for _,r in chosen.values()}.values())
def options(r):
    ids=set(r['route_ids'])
    return [m for m in read(BANK/(r['start']+'_bank.json'))['moves'] if m['id'] in ids]
def board_data(r):
    orig=read(geom_path(r['start']))
    changed={m['id']:m['route'] for m in options(r)}
    return [changed.get(q['route_id'],q) for q in orig['routes']]
def validate_one(args):
    r,theta=args
    dest=VAL/identity(r)
    if (dest/'validation.json').exists():
        old=read(dest/'validation.json')
        if old['geometry_sha256']==sha(dest/'routes_l3d.json') and old['minimum_angle_policy_deg']==theta:return
    materialize(r['start'],options(r),dest)
    inspect_geometry(r['start'],dest,theta)
def directions(e):
    return (e['branch'],e['branch']) # P3/P4 branch is invariant to index order (dot product).
@lru_cache(maxsize=100000)
def xt(angle,direction):
    rec=db.crossing_crosstalk(angle,direction,'fund')
    vs=[o['candidate_db'] for o in rec.get('observations',[]) if o['candidate_db'] is not None]
    return (max(vs) if vs else None),any(o.get('resolution_db') is not None for o in rec.get('observations',[]))
def metrics(rlist,b,ev):
    sm=summary(b,ev)
    receive=[]
    radii=Counter(); heights=Counter(); sts=Counter()
    for r in rlist:
        for a in arcs(r):radii[round(a['radius'],6)]+=1
        for p in r['parts']:
            if p['kind']=='transition':
                heights[round(1000*abs(p['z1']-p['z0']))]+=1
                radii[p['radius_mm']]+=1
    angles=np.array([float(e['angle_deg']) for e in ev])
    for e in ev:
        angle=float(e['angle_deg'])
        v,threshold=xt(angle,e['branch'])
        e.update(xt_local_candidate_db=v,xt_branch=e['branch'],xt_resolution_only=threshold and v is None)
        if v is not None:receive.extend([v,v])
        sts[e['structure']]+=1
    count,edges=np.histogram(angles,bins=[5,10,15,20,30,38,40,42,45,60,75,90])
    sm.update(angle_hist={f'{a:g}-{c:g}':int(n) for a,c,n in zip(edges[:-1],edges[1:],count)},crossings_per_route=dict(Counter(map(int,b[:,6]))),lift_heights_um=dict(heights),lift_count=sum(heights.values()),radius_mm_hist=dict(radii),structures=dict(sts),xt_directed_with_local_candidate=len(receive),xt_directed_total=2*len(ev),worst_covered_local_xt_db=max(receive,default=None),complete_calibrated_board_xt_db=None)
    return sm
def sensitivity(b,ev):
    total=b[:,:4].sum(1)
    outputs=[]
    for width in [0,2,5]:
        corr=np.zeros(1024)
        for e in ev:
            a=e['angle_deg']
            if width and 40-width<a<40+width:
                frac=(a-40+width)/(2*width)
                il=(1-frac)*cross(40-width)[0]+frac*cross(40+width)[0]
                for s in ('a','b'):
                    corr[e['route_'+s]-1]+=il-e['loss_'+s+'_db']
        for alpha in (.03,.05,.07):
            v=total+corr+b[:,0]*(alpha/.05-1)
            outputs.append(dict(bridge_half_width_deg=width,alpha_db_cm=alpha,mean_db=v.mean(),p95_db=np.percentile(v,95),p99_db=np.percentile(v,99),max_db=v.max(),jump_band_events=sum(40-width<=e['angle_deg']<=40+width for e in ev)))
    return outputs
def pack_table(path,data):
    data=list(data)
    with gzip.open(path,'wt',newline='',encoding='utf-8',compresslevel=5) as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for x in data for k in x)))
        w.writeheader();w.writerows(data)
def per_route(b):
    out=[]
    for i,row in enumerate(b):
        p,be,l,c,wl,wc,n=row
        t=p+be+l+c
        out.append(dict(route_id=i+1,length_mm=p/.005,propagation_db=p,planar_bend_db=be,complete_lift_db=l,crossing_db=c,total_db=t,crossings=int(n),pressure_low_db=t-wl-wc-be,pressure_high_db=t+wl+wc,transmission=10**(-t/10)))
    return out
def replay_one(r):
    dest=EX/'geometries'/identity(r)
    if (dest/'metrics.json').exists():return
    dest.mkdir(exist_ok=True,parents=True)
    rlist=board_data(r)
    b,ev=full_board(rlist,r['start'])
    sm=metrics(rlist,b,ev)
    assert abs(sm['mean_db']-r['mean_db'])<2e-6 and len(ev)==r['events'],(r['run'],sm['mean_db'],r['mean_db'],len(ev),r['events'])
    pack_table(dest/'per_route_loss.csv.gz',per_route(b))
    pack_table(dest/'crossing_events.csv.gz',ev)
    save(dest/'sensitivity.json',sensitivity(b,ev))
    save(dest/'geometry_recipe.json',dict(start=r['start'],baseline_sha256=sha(geom_path(r['start'])),bank_sha256=sha(BANK/(r['start']+'_bank.json')),route_ids=r['route_ids']))
    save(dest/'metrics.json',sm)
def main():
    runs=collection()
    good=[r for r in runs if r['status']=='searched']
    unique={identity(r):r for r in good}
    if sys.argv[1]=='replay':
        with ProcessPoolExecutor(max_workers=2) as pool:list(pool.map(replay_one,unique.values()))
    else:
        shortlist=select(runs)
        if sys.argv[1]=='validate-all':shortlist=list(unique.values())
        if sys.argv[1]=='validate-rest':
            first={identity(r) for r in shortlist}
            shortlist=[r for k,r in unique.items() if k not in first]
        theta=defaultdict(lambda:5)
        for r in good:theta[identity(r)]=max(theta[identity(r)],r['theta'])
        print('Validating',len(shortlist),'unique layouts',flush=True)
        with ProcessPoolExecutor(max_workers=2) as pool:list(pool.map(validate_one,[(r,theta[identity(r)]) for r in shortlist]))
if __name__=='__main__':main()

