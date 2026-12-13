"""Audit monitor/field discrepancy via different outer-plane weights, without
changing any registered nominal charge. One row per scalar output, two scopes.
"""
from common import *
from postbeam import read_field,ortho_projector
from functools import lru_cache
from collections import defaultdict
import psutil
P=ROOT/'05_numerical_convergence'/'receiver_plane'
TAGS=('all','trapezoid','interior')
FILTER={'C','M','F','U','X','Z','ftbc','tbc','pml','pml5','pml75','pmlWide'}
@lru_cache(maxsize=3)
def kernels(x,y):
    p,ds,_=ortho_projector(x,y)
    b=p.conj().T/np.sqrt(ds)
    # Re-orthonormalize after scaling the integration weights; QR preserves
    # the one-dimensional first subspace and full three-column subspace.
    raw=[]
    for val in [1.,.5,0.]:
        m=np.ones(len(x));m[0]=m[-1]=val
        n=np.ones(len(y));n[0]=n[-1]=val
        a=np.sqrt(np.outer(n,m)).ravel()
        Q=np.linalg.qr(b*a[:,None],mode='reduced')[0]
        assert np.max(abs(Q.conj().T@Q-np.eye(3)))<1.e-10
        raw.append((a,Q.conj().T))
    return raw
def project(f):
    x,y,U,z=read_field(f)
    basis=kernels(tuple(x),tuple(y))
    t=U.ravel()
    rows=[]
    for a,Q in basis:
        u=a*t
        p=abs(Q@u)**2
        total=np.vdot(u,u).real
        rows.append([p[0]/total,p.sum()/total,total])
    return np.array(rows)
def collect(final):
    P.mkdir(exist_ok=True,parents=True)
    q=cread(ROOT/'03_real_geometry_simulations/beam_pairs.csv')
    geom=set(jread(ROOT/'01_geometry_extraction/centerlines.json'))
    assert len(geom)==184
    rows=[];count=0
    sampled={(r['id'],r['tier']) for r in q if r['id'] in geom}
    if final:
        assert all((g,t) in sampled for g in geom for t in ['C','M','F','U'])
    for r in q:
        tier=r['tier']
        if tier not in FILTER or (r['id'] not in geom and r['id'] not in ['V50','V450','P45']):continue
        if not count%50:
            print(utc(),count,tier,flush=True)
            while psutil.virtual_memory().available<1.28*2**30:time.sleep(17)
        f=S/r['path']/'out.fld'
        assert sha(f)==r['field_sha256']
        p=project(f);count+=1
        for j,sc in enumerate(['fund','guided']):
            y=float(r['end_'+sc])/float(r['end_window'])
            origin=float(r['normalized_shape_'+sc+'_db'])
            d=-10*np.log10(p[:,j]/y)
            dist=1.-p[2,2]/p[0,2]
            assert abs(d[0]-origin)<2.e-9,(origin,d,r['id'])
            rows.append(dict(id=r['id'],tier=tier,bc=r['bc'],scope=sc,field_sha256=r['field_sha256'],
                monitor_fraction=y,edge_fraction=dist,original_db=origin,
                **{k+'_db':v for k,v in zip(TAGS,d)},**{k+'_fraction':v for k,v in zip(TAGS,p[:,j])}))
    cwrite(P/'alternatives.csv',rows)
    summary=[]
    groups=defaultdict(list)
    for r in rows:
        for cohort in [r['tier'],'all_tiers']:groups[r['bc'],cohort,r['scope']].append(r)
    for (bc,tier,sc),g in sorted(groups.items()):
        for label in TAGS:
            d=np.array([v[label+'_db'] for v in g])
            summary.append(dict(bc=bc,tier=tier,scope=sc,recipe=label,n=len(g),
                mean_signed_db=np.mean(d),mean_abs_db=np.mean(abs(d)),p95_abs_db=np.quantile(abs(d),.95),
                worst_id=g[np.argmax(abs(d))]['id'],worst_tier=g[np.argmax(abs(d))]['tier'],max_abs_db=max(abs(d)),
                gt_0001=np.sum(abs(d)>.0001),gt_00001=np.sum(abs(d)>.00001)))
            if tier=='all_tiers' and sc=='guided':print(bc,len(g),label,round(np.mean(abs(d)),9),round(max(abs(d)),9),flush=True)
    cwrite(P/'summary.csv',summary)
if __name__=='__main__':
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    collect('--final' in sys.argv)
