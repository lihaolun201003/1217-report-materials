"""Export modal evidence and reproduce transfer singular values without RSoft.
Build once on the raw archive. --check uses the small tracked matrices alone.
The coordinates of exported fields are direct samples of the native output.
"""
from common import *
from numpy.linalg import norm,svd,eigh
import argparse
U=ROOT/'10_crosstalk_validation/modal/femsim'
A=U/'evidence'
def summary(d,base,names):
    from postbeam import read_field
    m=jread(d/'execution.json');inp=m['data'];n=inp['nev']
    assert m['rc']==0 and m['success'] and n in (6,12)
    assert sha(d/'design.ind')==m['design_sha256']
    assert sha(d/'out.nef')==m['outputs']['out.nef']
    assert np.max(abs(np.loadtxt(d/'out.nef')[:,2]))<1e-8
    deck=A/(base+'.ind');deck.write_bytes((d/'design.ind').read_bytes())
    nef=A/(base+'.nef');nef.write_bytes((d/'out.nef').read_bytes())
    samples={};v=[]
    for j in range(n):
        components=[]
        for k in names:
            src=d/f'out_{k}.m{j:02d}'
            assert sha(src)==m['outputs'][src.name]
            x,y,z,_=read_field(src)
            if components:assert np.array_equal(a,x) and np.array_equal(b,y)
            a,b=x,y
            assert np.isfinite(z).all() and np.isrealobj(z)
            components.append(z)
        if base in ('178_MW','single'):
            # Select native pixels, never resample the field by interpolation.
            stride=3 if n==12 else 1
            samples.update(x_um=x[::stride],y_um=y[::stride])
            for q,h in zip(names,components):samples[f'm{j:02d}_{q}']=h[::stride,::stride].copy()
        e1,e2,h1,h2,sz=components
        v.append(np.stack([e1,e2,h2,-h1]))
        assert norm(e1*h2-e2*h1-sz)/norm(sz)<1.e-4
    if samples:np.savez_compressed(A/(base+'_samples.npz'),**samples)
    data=np.stack(v);e=data[:,:2];h=data[:,2:]
    def gram(w):
        g=(e*w).reshape(n,-1)@h.reshape(n,-1).T
        return (g+g.T)*.5
    B=inp['dx']*x[None,:]+inp['dy']*y[:,None]
    w=(B<-1.e-8)+.5*(abs(B)<=1.e-8)
    # Unrenormalized dot products. The common cell area is factored out.
    g=gram(1.)
    raw={'flux':g,'minus':gram(w),'plus':gram(1.-w),
         'Ex':e[:,0].reshape(n,-1)@e[:,0].reshape(n,-1).T,
         'Ey':e[:,1].reshape(n,-1)@e[:,1].reshape(n,-1).T,
         'inversion':e.reshape(n,-1)@e[:,:,::-1,::-1].reshape(n,-1).T}
    assert norm(raw['minus']+raw['plus']-g)<1.e-9
    u=A/(base+'_flux.npz')
    np.savez_compressed(u,**raw)
    return dict(case=base,modes=n,grid_um=inp['grid'],pad_um=inp['pad'],dx_um=inp['dx'],dy_um=inp['dy'],
                nx=len(x),ny=len(y),x0_um=x[0],y0_um=y[0],cell_area=(x[1]-x[0])*(y[1]-y[0]),
                peak_bytes=m['rss_max'],duration_s=m['elapsed_s'],source_dir=d.relative_to(S).as_posix(),
                deck_sha256=sha(deck),nef_sha256=sha(nef),flux_sha256=sha(u),meta_sha256=sha(d/'execution.json'),
                solver_sha256=m['solver_sha256'])
def archive():
    A.mkdir(parents=True,exist_ok=True)
    pieces=[(n,p) for n in ('fem_ok','fem_sites') for p in sorted((S/n).glob('*/*/attempt-*/execution.json')) if jread(p)['success']]
    assert len(pieces)==13
    single=next((S/'fem_cli/cli_win').glob('*/attempt-*/execution.json')).parent
    cols=['ex','ey','hx','hy','sz']
    r=[summary(single,'single',cols)]
    for q,p in pieces:
        k=p.parents[2].name
        r.append(summary(p.parent,k,cols))
        print(utc(),k,flush=True)
    cwrite(A/'inventory.csv',r)
    cad=S/'cad_test/femchoice.ind'
    if cad.exists():
        assert 'fem_float = 0' in cad.read_text()
        shutil.copyfile(cad,A/'CAD_saved_double.ind')
def replay(row,group,L):
    file=A/row['case']
    neff=np.loadtxt(file.with_suffix('.nef'))
    assert np.all(np.diff(neff[:,1])<=1.e-9)
    ix=slice(0,4) if group=='fund' else slice(4,12)
    a=np.load(A/(row['case']+'_flux.npz'))
    # Solve the generalized left/right concentration eigenproblem directly
    # in native coordinates. The modes are renormalized to unit power first.
    G=a['flux'][ix,ix];p=np.sqrt(G.diagonal())
    prod=p[:,None]*p[None,:]
    W=G/prod
    R=a['plus'][ix,ix]/prod
    assert abs(W.diagonal()-1.).max()<1.e-11
    size=len(W)//2
    # Cholesky factorization is independent of the polar construction in
    # fem_power.py. The transfer includes the non-orthogonality of the fields.
    Q=np.linalg.inv(np.linalg.cholesky(W))
    b,V=eigh(Q@R@Q.T)
    assert b[size-1]<.01 and b[size]>.99
    A0=Q.T@V[:,:size];A1=Q.T@V[:,size:]
    assert norm(A0.T@W@A1)<1.e-12
    n=neff[ix,1]
    phase=(n-n.mean())*L*(2*np.pi/1.31)
    H=A1.T@W@(np.exp(1j*phase)[:,None]*A0)
    val=norm(H,ord=2)
    return 20*np.log10(val) if val>np.pi/1.31*1.e-9*L else None
def check():
    rows=cread(A/'inventory.csv');out=[]
    assert len(rows)==14 and len(set(r['case'] for r in rows))==14
    for r in rows:
        k=r['case']
        for ext,key in [('.ind','deck'),('.nef','nef'),('_flux.npz','flux')]:
            assert sha(A/(k+ext))==r[key+'_sha256']
        if k=='single':continue
        for g in ('fund','higher'):
            if k.startswith('site_'):
                test=next(t for t in cread(U/'sections/conditional.csv') if t['case']==k)
                length=float(test['length_um'])
                ref=test['alt_db'] if g=='higher' else None
            else:
                test=next(t for t in cread(U/'axial_flux.csv') if t['case']==k and t['group']==g)
                length=float(test['L_um']);ref=test['alt_db']
            x=replay(r,g,length)
            if not ref:assert x is None,(k,g,x)
            else:assert x is not None and abs(x-float(ref))<1.e-6,(k,g,x,ref)
            out.append(dict(case=k,group=g,length_um=length,measurable=x is not None,replay_db=x,reference_db=ref,
                     abs_difference_db=abs(x-float(ref)) if ref else None))
    print(len(out),'group checks',sum(i['measurable'] for i in out),'resolved in file, max dB difference',
        max(v['abs_difference_db'] for v in out if v['measurable']))
    return out
if __name__=='__main__':
    if '--build' in sys.argv:
        archive()
        cwrite(A/'replay.csv',check())
    else:check()

