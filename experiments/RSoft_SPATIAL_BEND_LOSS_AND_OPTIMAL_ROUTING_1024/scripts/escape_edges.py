"""Receiver-plane residuals on identical interior grids, eight new native controls.
Keep the complete incident file, endpoint, and transverse sampling fixed.
"""
import re
from common import *
import escape_probe as e
from postbeam import read_field,ortho_projector,read_monitor
BASE=e.OUT
OUT=BASE/'edges'
QL='exit_control'
ADDED={'ftbc':None,'pml25':2.5,'pml75':7.5,'pml100':10.}
ALL={'handoff':None,**ADDED,'pml':5.,'continuous':None}
RANGES=[3.5,6,10,14,18,22,24]
def design(name,mode,width):
    label,b,x,q=e.prepare(name,'F',mode)
    if width:bc=f'BC_PML\npml_width_x = {width}\npml_width_y = {width}'
    else:bc='BC_FTBC'
    assert b.count(b'bc_type = BC_STBC')==1
    b=b.replace(b'bc_type = BC_STBC',('bc_type = '+bc).encode('ascii'))
    return label,b,x,q
def lock():
    todo=[design(h,k,w) for k,w in ADDED.items() for h in e.REPEAT]
    p=OUT/'protocol.json'
    data=dict(original_plan=sha(BASE/'protocol.json'),primary=['Z1778_741','Z1778_235'],
        treatment='6 mm after full field F. Same 193x193 interior. Extra PML widths and full transparent.',
        reason='Post hoc. F 741 PML5 vs simple transparent terminal residual and near-invariant guided power.',
        jobs=[dict(label=k,design_sha256=sha(b),spec=x) for k,b,x,q in todo])
    if not p.exists():
        assert not list((S/QL).glob('*/*/*/execution.json'))
        jwrite(p,dict(registered=utc(),spec=data))
    else:assert jread(p)['spec']==data
    return todo
def solve(run):
    todo=lock()
    e.LABEL=QL;e.OUT=OUT
    out=[];q=S/'queues'/QL
    q.mkdir(exist_ok=True,parents=True)
    if not (q/'limit.txt').exists():(q/'limit.txt').write_text('15')
    for job in todo:
        k=job[0]
        v=e.process(job,run)
        if v:out.append(v);cwrite(OUT/'trials.csv',out)
    return out
def decompose(path,mon,scale):
    x,y,w,z=read_field(path)
    assert len(x)==len(y)==193 and np.array_equal(x,y) and np.allclose(x,np.arange(-24,24.1,.25),atol=1.e-9)
    a,ds,_=ortho_projector(tuple(x),tuple(y))
    v=w.ravel()
    projected=a.conj().T@(a@v)/ds
    r=v-projected
    assert np.linalg.norm(a@r)<1.e-10
    pw=float(np.sum(abs(v)**2)*ds)
    norm=scale*mon[2]
    assert abs(np.vdot(projected,r))*ds<1.e-10
    residue=abs(r.reshape(w.shape))**2*ds*norm/pw
    ratio=residue.sum()/norm
    raw=scale*(mon[2]-mon[[1,3,4]].sum())
    dist=np.maximum(abs(x[:,None]),abs(x[None,:]))
    border=dict()
    for tag,alpha in [('trapezoid',.5),('inner',0.)]:
        u=np.ones(len(x));u[0]=u[-1]=alpha
        sq=np.sqrt(np.outer(u,u)).ravel()
        b=a.conj().T*sq[:,None]/math.sqrt(ds)
        F=v*sq
        U=np.linalg.qr(b,mode='reduced')[0]
        coeff=U.conj().T@F
        ratio2=np.vdot(coeff,coeff).real/np.vdot(F,F).real
        border['R_'+tag]=norm*(1.-ratio2)
        border['delta_'+tag]=border['R_'+tag]-raw
    return dist,residue,raw,ratio,border
def diagnosis(extra,strict):
    rows=cread(BASE/'trials.csv')+extra
    rows=[r for r in rows if r['name'] in e.REPEAT and r['grid']=='F']
    samples=[];curves=[];M={}
    for tag in e.REPEAT:
        v={r['mode']:r for r in rows if r['name']==tag}
        r=v['handoff'];source=r['parent'];base=float(r['guided_post_db'])
        if strict:assert set(v)==set(ALL)
        parent=S/source
        for key,row in [('original',None)]+list(v.items()):
            p=parent if row is None else S/row['path']
            width=ALL.get(key)
            if row:
                assert row['parent']==source and row['parent_field']==r['parent_field']
                assert sha(p/'out.fld')==row['field_sha']
            if width:
                log=(p/'log.txt').read_text(errors='replace')
                dims=[tuple(map(int,x)) for x in re.findall(r'NX=(\d+),? NY=(\d+)',log)]
                assert dims==[(193,193),(193+int(width*8),)*2],(key,dims)
            if key=='ftbc':
                assert b'bc_type = BC_FTBC' in (p/'design.ind').read_bytes()
            m=read_monitor(p)[-1]
            d,t,y,S0,border=decompose(p/'out.fld',m,float(row['scale']) if row else 1.)
            d0=min(abs(y-t.sum()),abs(border['delta_inner']))
            assert d0<5.e-6,(key,y,t.sum(),border)
            # Only intensity residuals are released here. No phase is inferred
            # from the sign of a channel-amplitude measurement.
            M[tag+'_'+key]=t
            lead=dict(name=tag,case=key,extension_um=e.TAIL if row else 0,additional_pml_each_side_um=width,
                       parent_field_sha256=r['parent_field'],field_sha256=sha(p/'out.fld'),attempt=p.relative_to(S).as_posix())
            summary=dict(**lead,residual_monitor=y,residual_projection=t.sum(),difference=t.sum()-y,
                **border,closest_abs_error=d0,absolute_peak_cell=t.max(),mean_chebyshev_radius_um=np.dot(d.ravel(),t.ravel())/t.sum(),
                guided_delta_vs_handoff_db=(float(row['guided_post_db'])-base if row else None),
                guided_seam_db=(row['guided_seam_db'] if row else None))
            for D in RANGES:
                m=t[d>D].sum()
                summary['outside_'+str(D).replace('.','p')+'um_fraction']=m/t.sum()
            samples.append(summary)
            for D in np.unique(d):
                h=t[d<=D].sum()
                curves.append(dict(name=tag,case=key,square_halfwidth_um=D,inside_residual=h,
                    outside_residual=t.sum()-h,inside_fraction=h/t.sum()))
            print(tag,key,'per thousand input',round(t.sum()*1.e3,6),'outside 6 µm square',round(summary['outside_6um_fraction'],4),flush=True)
            read_monitor.cache_clear()
    if strict:assert len(samples)==16 and len(curves)==16*97
    cwrite(OUT/'radial.csv',curves)
    cwrite(OUT/'balance.csv',samples)
    np.savez_compressed(OUT/'intensity.npz',axis_um=np.linspace(-24,24,193),**M)
def main():
    v=solve('--run' in sys.argv)
    if '--final' in sys.argv:assert len(v)==8
    if '--collect' in sys.argv or '--final' in sys.argv:diagnosis(v,'--final' in sys.argv)
if __name__=='__main__':main()
