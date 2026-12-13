"""Per-facet placement controls. The *core* is translated in a fixed Cartesian
frame. The incident field is held at the unperturbed origin on purpose.
The offset is not folded into the nominal device loss or a board yield.
"""
from xt_native import execute_aux
from postbeam import *
from beam import make,exact_source
from functools import lru_cache
import re
DEST=ROOT/'12_robustness'/'registration'
@lru_cache(maxsize=1)
def source():
    x,y,u,_=read_field(BASIS/'basis0.dat'); v=abs(u)**2
    d=(x[1]-x[0])*(y[1]-y[0])
    assert abs(x[1]-x[0]-.25)<1.e-10 and len(x)==len(y)
    return x,y,u/math.sqrt(v.sum()*d)
def overlap(ax,ay):
    x,y,u=source()
    P,area,gram=ortho_projector(tuple(x-ax),tuple(y-ay))
    p=abs(P@u.ravel())**2
    return dict(p0=p[0],px=p[1],py=p[2],p3=sum(p),gram=gram,fund_db=db(p[0],1.),guided_db=db(sum(p),1.))
def draw(dx,dz,ax,ay,L):
    d=exact_source(make([[L,0.,0.]],dx=dx,dz=dz,pad=28.,lead=0))
    d=d.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
    for k,v in [('x',ax),('y',ay)]:
        d,n=re.subn(rb'((?:begin|end)\.'+k.encode()+rb' = )0\n',lambda m:m[1]+str(v).encode()+b'\n',d)
        assert n==2
    # Deliberately keep global file coordinates, confirmed by measured input powers.
    return d
def campaign(run=False,complete=False):
    DEST.mkdir(exist_ok=True,parents=True)
    xy=[(ax,ay) for ax in np.arange(-2.,2.01,.25) for ay in np.arange(-2.,2.01,.25)]
    obs={p:overlap(*p) for p in xy}
    cwrite(DEST/'facet_overlap.csv',[dict(ax_um=ax,ay_um=ay,**r) for (ax,ay),r in obs.items()])
    rows=[]
    for name,h,dz,offsets in [('M',.25,1.,[(0.,0.),(1.,0.),(.25,0.),(.5,0.),(2.,0.),(0.,1.),(-1.,0.),(.5,.5)]),
           ('F',.175,.5,[(0.,0.),(1.,0.),(2.,0.),(.25,0.),(.5,0.),(.5,.5)])]:
        L=1500.;ref=None
        for ax,ay in offsets:
            q=f'{name}_{ax}_{ay}'
            desc=dict(case=q,dx=h,dz=dz,length_um=L,ax_um=ax,ay_um=ay)
            raw=draw(h,dz,ax,ay,L)
            if run:
                path,m=execute_aux(q,raw,desc,label='facet',args=[f'monitor_step_size={dz}'])
                assert m['success']
            else:
                paths=[x.parent for x in (S/'facet'/q).glob('*/attempt-*/execution.json') if jread(x)['success'] and jread(x)['design_sha256']==sha(raw)]
                if not paths:continue
                path=paths[-1]
            m=jread(path/'execution.json')
            assert all(sha(path/k)==m['outputs'][k] for k in ('out.mon','out.fld','design.ind'))
            a=read_monitor(path)
            if ax==ay==0:ref=a
            assert ref is not None and abs(a[-1,0]-L)<.01 and np.array_equal(a[:,0],ref[:,0])
            p=powers(a);t=powers(ref)
            loss=db(p,t)
            b=obs[ax,ay]
            r=dict(**desc,input0=p[0,0],inputx=a[0,3],inputy=a[0,4],input_window=p[0,2],
               end0=p[-1,0],end3=p[-1,1],end_window=p[-1,2],input_fund_db=loss[0,0],input_guided_db=loss[0,1],
               end_fund_db=loss[-1,0],end_guided_db=loss[-1,1],model_fund_db=b['fund_db'],model_guided_db=b['guided_db'],
               error0_db=loss[0,0]-b['fund_db'],error3_db=loss[0,1]-b['guided_db'],
               monitor_sha=sha(path/'out.mon'),field_sha=sha(path/'out.fld'),design_sha=sha(raw),local_dir=path.relative_to(S).as_posix())
            rows.append(r)
            cwrite(DEST/'native_offset.csv',rows)
            print(q,r['input0'],r['input_fund_db'],r['error0_db'],r['end_fund_db'],flush=True)
            assert abs(r['error0_db'])<.004 and abs(r['error3_db'])<.004
            (DEST/(q+'.ind')).write_bytes(raw)
    if complete:assert len(rows)==14
    return rows
if __name__=='__main__':campaign('--run' in sys.argv,'--final' in sys.argv)

