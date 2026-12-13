"""Direct cross-check of the equivalent-index law against RSoft's built-in
global simulated bend for signed, constant, single-plane curvature. No leads:
all versions start and end on the same curved section. These controls do not
serve as surrogates for a non-coplanar geometry.
"""
from postbeam import *
from beam import make,exact_source
from metric_test import construct
from xt_native import execute_aux
import argparse
DEST=CV/'builtin_bend'
def design(kind,r,dx=.25,dz=1.,L=3500.):
    a=0. if r==0 else -1./r
    seq=[[L,a,0.]]
    if kind=='product':
        assert r!=0 and dx==.25 and dz==1.
        # Reuse the exact piecewise expression except for removing both leads.
        d=construct(seq).decode()
        d=d.replace(f'{L+200.:.12f}',f'{L:.12f}').replace(f'{L+100.:.12f}',f'{L:.12f}')
        d=d.replace('begin.z = 100.000000000000','begin.z = 0.000000000000')
        return d.encode()
    kw=dict(simulated_bend=1,simulated_bend_radius=r) if kind=='builtin' else {}
    d=make(seq,lead=0.,dx=dx,dz=dz,pad=24.,ref=kind=='builtin',**kw)
    return exact_source(d).replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
def sample(kind,r,idx,args):
    assert kind in ('builtin','product','constant','reference')
    d=design(kind,r)
    q=f'{kind}_{r}_'+('index' if idx else 'prop')
    a=['index_profile=1','domain_min=987','domain_max=987','slice_display_mode=DISPLAY_CONTOURMAPXY','index_profile_transform=1'] if idx else ['monitor_step_size=1.0']
    if args.run:
        path,m=execute_aux(q,d,dict(kind=kind,dx=.25,dz=1.,length_um=3500.,R_um=r,index_only=idx),
                expected=['out.ipf'] if idx else ['out.mon','out.fld'],args=a,label='builtin_test')
    else:
        runs=[p.parent for p in (S/'builtin_test'/q).glob('*/attempt-*/execution.json') if jread(p)['success'] and jread(p)['design_sha256']==sha(d)]
        if not runs:return
        path=runs[-1];m=jread(path/'execution.json')
    assert m['success'] and m['design_sha256']==sha(d)
    for k in (['out.ipf'] if idx else ['out.mon','out.fld']):assert sha(path/k)==m['outputs'][k]
    DEST.mkdir(exist_ok=True,parents=True)
    (DEST/(f'{kind}_{r}.ind')).write_bytes(d)
    return path
def inspect(r,kind,p):
    x,y,n,z=read_field(p/'out.ipf')
    xx,yy=np.meshgrid(x,y)
    core=np.logical_and(abs(xx)<3.49,abs(yy)<3.49)
    cl=np.logical_or(abs(xx)>3.51,abs(yy)>3.51)
    v=(1.5+.0065*core)
    w=v+1.503*xx/r if kind=='constant' else v*(1.+xx/r)
    error=np.abs((n-w)[core|cl])
    X=np.stack([np.ones(cl.sum()),xx[cl],yy[cl]],axis=1)
    n0,b,c=np.linalg.lstsq(X,n[cl],rcond=None)[0]
    # Every printed cladding point constrains the input slope to an interval.
    mask=cl & (abs(xx)>1.e-8)
    tol=5.e-6+2.**(-24)+1.e-10
    cor=np.stack([(n[mask]-1.5+side*tol)/xx[mask] for side in (-1,1)])
    low=cor.min(0).max();hi=cor.max(0).min()
    row=dict(kind=kind,R_um=r,clad_center=n0,clad_slope=b,clad_slope_expected=(1.503 if kind=='constant' else 1.5)/r,
         cross_slope=c,peak_abs_delta=max(error),slope_lower=low,slope_upper=hi,valid=bool(max(error)<tol and abs(c)<1.e-8 and
         low<=(1.503 if kind=='constant' else 1.5)/r<=hi),ipf_sha=sha(p/'out.ipf'))
    return n,row
def main(args):
    indices=[];stats=[];obs=[]
    ref=None
    for r in [15000,-15000,30000]:
        maps={};b={}
        for kind in ('builtin','product','constant'):
            q=sample(kind,r,True,args)
            if q is None:continue
            a,row=inspect(r,kind,q)
            maps[kind]=a;indices.append(row)
            print(row,flush=True)
            cwrite(DEST/'profile_check.csv',indices)
            assert row['valid']
        if len(maps)<3 or args.index:continue
        if ref is None:ref=sample('reference',0,False,args)
        if ref is None:continue
        for kind in maps:
            d=sample(kind,r,False,args)
            if not d:continue
            m=read_monitor(d);t=read_monitor(ref)
            assert m[0,1]>.9999 and np.array_equal(m[:,0],t[:,0])
            b[kind]=db(powers(m),powers(t))
            z=project(d/'out.fld')
            for col,sc in enumerate(['fund','guided','window']):
                obs.append(dict(method=kind,R_um=r,scope=sc,input0=m[0,1],exit_value=powers(m)[-1,col],
                       exit_ref=powers(t)[-1,col],exit_db=b[kind][-1,col],monitor_sha=sha(d/'out.mon'),
                       final_field_sha=sha(d/'out.fld'),control_sha=sha(ref/'out.mon'),reprojected=z['file_'+sc]))
            cwrite(DEST/'observable.csv',obs)
        if len(b)<3:continue
        for kind in ('product','constant'):
            v=b[kind]-b['builtin']
            for col,sc in enumerate(['fund','guided','window']):
                stats.append(dict(R_um=r,compared=kind,scope=sc,worst_ipf_delta=np.max(abs(maps[kind]-maps['builtin'])),
                      exit_delta_db=v[-1,col],max_difference_db=max(abs(v[:,col])),
                      at_um=read_monitor(ref)[np.argmax(abs(v[:,col])),0],z_um=read_monitor(ref)[-1,0]))
        cwrite(DEST/'comparison.csv',stats)
        print(r,'peak difference (product, constant)',max(abs(b['product'][:,0]-b['builtin'][:,0])),max(abs(b['constant'][:,0]-b['builtin'][:,0])),flush=True)
    if args.final:assert len(indices)==9 and len(obs)==27 and len(stats)==18
if __name__=='__main__':
    a=argparse.ArgumentParser()
    for k in ('index','run','final'):a.add_argument('--'+k,action='store_true')
    main(a.parse_args())

