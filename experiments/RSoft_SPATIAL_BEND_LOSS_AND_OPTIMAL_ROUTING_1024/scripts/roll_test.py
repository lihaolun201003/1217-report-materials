"""Sensitivity of projection to a board-fixed versus transported exit frame.

Keep the observed complex BeamPROP field, vary the analysing transverse modes.
This tests the receiving basis only, and is not a twisted-core propagation test.
"""
from postbeam import *
from scipy.ndimage import map_coordinates
from collections import Counter
G=ROOT/'01_geometry_extraction'
OUT=ROOT/'12_robustness'/'roll'
@lru_cache(maxsize=1)
def basis():
    result=[]
    for name in BFILES:
        u,v,b,_=read_field(BASIS/name)
        assert (u==v).all() and (np.diff(u)==.25).all() and u[0]==-24. and u[-1]==24.
        assert np.isrealobj(b)
        result.append(b)
    return result
@lru_cache(maxsize=18)
def op(xmin,xmax,n,phi,order):
    x=np.linspace(xmin,xmax,n)
    x,y=np.meshgrid(x,x)
    angle=math.radians(phi)
    u=x*math.cos(angle)-y*math.sin(angle)
    v=x*math.sin(angle)+y*math.cos(angle)
    assert np.max(abs(x*x+y*y-u*u-v*v))<1.e-11
    # Explicit zero extension matches the finite-support reference convention.
    coords=np.stack([(v+24.)/.25,(u+24.)/.25])
    w=np.array([map_coordinates(b,coords,order=order,mode='grid-constant',cval=0.).ravel() for b in basis()])
    area=((xmax-xmin)/(n-1))**2
    gram=w@w.T*area
    ev,M=np.linalg.eigh(gram)
    assert min(ev)>.9
    a=(M/np.sqrt(ev))@M.T@w*math.sqrt(area)
    assert np.max(abs(a@a.T-np.eye(3)))<1.e-10
    return a
def check(r,roll,orders):
    p=S/r['path']/'out.fld'
    assert sha(p)==r['field_sha256']
    x,y,g,z=read_field(p)
    assert np.array_equal(x,y) and abs(x[0]+x[-1])<1.e-9
    g=g.ravel()/np.linalg.norm(g)
    out=[]
    for order in orders:
        A=op(x[0],x[-1],len(x),0.,order)
        B=op(x[0],x[-1],len(x),roll,order)
        h=A@g;j=B@g
        overlap=B@A.T
        u=abs(h)**2;v=abs(j)**2
        res=dict(id=r['id'],tier=r['tier'],roll_deg=roll,spline_order=order,sha256=r['field_sha256'],
            cubic_zero_datum=order==3,
            delta_fund_db=db(v[0],u[0]),delta_guided_db=db(v.sum(),u.sum()),
            delta_px=v[1]-u[1],delta_py=v[2]-u[2],
            fundamental_misalignment_db=db(abs(overlap[0,0])**2,1),
            odd_X_to_Y_power=abs(overlap[2,1])**2,
            odd_pair_min_squared_sv=np.linalg.svd(overlap[1:,1:],compute_uv=False)[-1]**2)
        if abs(roll)<1.e-10:assert abs(res['delta_fund_db'])+abs(res['delta_guided_db'])<1.e-9
        out.append(res)
    return out

def main(final):
    meta={q['id']:q for q in cread(ROOT/'evidence/audit/pose_replay.csv')}
    if final:
        use={r['id']:r['adopted_tier'] for r in cread(ROOT/'numerical_convergence.csv') if r['scope']=='fund' and r['id'] in meta}
        assert len(use)==184 and all(i in ('F','U','X','Z') for i in use.values())
    else:use={k:'M' for k in meta}
    rows=[]
    src={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    for k,t in use.items():
        angle=float(meta[k]['roll_deg'])
        rows+=check(src[k,t],angle,[3,1,5] if abs(angle)>.5 else [3])
    base='projection_adopted' if final else 'projection_M'
    cwrite(OUT/(base+'.csv'),rows)
    a=[q for q in rows if q['spline_order']==3]
    print(base,len(a),len(rows),Counter(r['tier'] for r in a),flush=True)
    for k in ['delta_fund_db','delta_guided_db','delta_px','fundamental_misalignment_db','odd_X_to_Y_power']:
        r=max(a,key=lambda r:abs(r[k]))
        print(k,r['id'],r[k],'637',next(q[k] for q in a if q['id']=='9d53944a25b629bbaaf6'),flush=True)
    for order in [1,5]:
        base={r['id']:r for r in a}
        print('max discrepancy from order 3',order,[max(abs(r[k]-base[r['id']][k]) for r in rows if r['spline_order']==order) for k in ['delta_fund_db','delta_guided_db']])
if __name__=='__main__':main('--final' in sys.argv)

