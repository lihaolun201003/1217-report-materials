"""Independent vector check using measured axial flux, not scalar powers.

Restrict attention to l=0 fundamental and l=1 higher subspaces separately.
At a fixed z each group contains a full even/odd pair for every vector mode.
The launch is any state localized to the source side within that subspace.
Only the contiguous parallel section (not the lead-in or receiver) is present.
"""
from fem_split import K,L,S,U,X,read_field,sha,jread,db_power,cwrite,cread,sys,np
from numpy.linalg import eigh,norm,svd
import re
def fields(d,neff,ids):
    rows=[];szerr=[];zerr=[];powers=[]
    for j in ids:
        a=[]
        for q in ('ex','ey','hx','hy','sz'):
            p=d/f'out_{q}.m{j:02d}'
            x,y,w,z=read_field(p)
            assert np.isrealobj(w) and np.isfinite(w).all()
            if len(a):
                assert np.array_equal(x,u) and np.array_equal(y,v)
            else:u,v=x,y
            with p.open() as f:
                next(f);next(f)
                assert abs(float(next(f).split()[5])-neff[j])<=1.e-8
            a.append(w)
        ex,ey,hx,hy,sz=a
        # RSoft exports twice the conventional time-average flux in these units.
        # Overall scaling cancels in every concentration and transfer estimate.
        flux=ex*hy-ey*hx
        assert np.sum(flux)>0
        szerr.append(norm(sz-flux)/norm(sz))
        zerr.append(abs(1.-sz.sum()/flux.sum()))
        powers.append(flux.sum())
        rows.append(np.stack([ex,ey,hy,-hx])/np.sqrt(flux.sum()))
    assert max(szerr)<1.e-4 and max(zerr)<1.e-4
    a=np.stack(rows)
    # Return E_t and a 90-degree rotation of H_t. Common dx dy cancels here.
    return u,v,a[:,:2],a[:,2:],dict(sz_relative_l2=max(szerr),sz_power_balance=max(zerr))
def mix(neff,x,y,e,h,dx,dy,L):
    count=len(e);mid=count//2
    c=dx*x[None,:]+dy*y[:,None]
    weight=(c<-1e-8)+.5*(abs(c)<=1e-8)
    def gram(w):
        d=(e*w).reshape(count,-1)@h.reshape(count,-1).T
        return .5*(d+d.T)
    G=gram(1.)
    g,W=eigh(G)
    assert np.max(abs(g-1))<.01
    T=(W*g**-.5)@W.T
    A=T@gram(weight)@T
    a,V=eigh(A)
    P=V[:,mid:];R=V[:,:mid]
    assert a[mid-1]<.01 and a[mid]>.99
    # One phase factor per *actual* supermode. Rotation cancels the choice
    # of sign, basis order and mixing within a degenerate eigenspace.
    delta=K*(neff-neff.mean())
    phase=np.exp(1j*L*delta)
    def spectrum(R,S,P):return svd(R.T@(S[:,None]*P),compute_uv=False)
    cross=spectrum(R,phase,P)
    back=spectrum(P,phase,R)
    alt=svd(R.T@G@T@(phase[:,None]*(T@P)),compute_uv=False)
    err=norm(phase[:,None].conj()*G*phase[None,:]-G,ord=2)
    assert norm(back-cross)<1e-12
    rad=.5e-9*L*K
    res=cross[0]>rad
    return dict(gram_defect=max(abs(g-1)),power_metric_change=err,site_floor=max(a[mid-1],1-a[mid]),
               sv_amplitude=cross,sv_kappa_um_inv=spectrum(R,delta,P),reciprocity_max_amp=max(abs(back-cross)),
               amplitude_metric_choice=max(abs(cross-alt)),print_amp=rad,print_floor_db=db_power(rad**2),
               best_db=db_power(cross[0]**2) if res else None,alt_db=db_power(alt[0]**2) if res else None,
               weakest_db=db_power(cross[-1]**2) if cross[-1]>rad else None,
               status='section_conditional' if res else 'unresolved_in_nef')
def congruence(a,b,ids):
    # Align the modal spaces by principal angles, allowing sign changes
    # and rotations within unresolved degeneracies.
    def orth(p):
        E=np.stack([np.stack([read_field(p/f'out_{q}.m{i:02d}')[2] for q in ['ex','ey']]).ravel() for i in ids])
        G=E@E.T
        l,Q=eigh(G)
        assert min(l)>1.e-8
        return ((Q*l**-.5)@Q.T)@E
    A,B=orth(a),orth(b)
    return float(svd(A@B.T,compute_uv=False).min())
def report(final=False):
    records=[];compare=[];stamp=[]
    for f in sorted((S/'fem_ok').glob('*/*/attempt-*/execution.json')):
        m=jread(f)
        if not m['success']:continue
        d=f.parent;n=d.parents[1].name
        assert m['rc']==0 and m['args']==['design.ind','prefix=out','wait=0']
        assert sha(d/'design.ind')==m['design_sha256'] and 'fem_float = 0' in (d/'design.ind').read_text()
        p=m['data']
        assert p['nev']==p['output']==12 and p['cores']==2 and p['tol']==1e-11
        ne=np.loadtxt(d/'out.nef')
        assert ne.shape==(12,3) and np.max(abs(ne[:,2]))<1e-9 and np.min(ne[:,1])>1.5
        names=[f'out_{q}.m{i:02d}' for q in ('ex','ey','ez','hx','hy','hz','sz') for i in range(12)]
        assert all(m['outputs'][path]==sha(d/path) for path in names+['out.nef'])
        for g,ids in [('fund',np.arange(4)),('higher',np.arange(4,12))]:
            x,y,e,h,tests=fields(d,ne[:,1],ids)
            info=mix(ne[ids,1],x,y,e,h,p['dx'],p['dy'],L)
            if final:
                z=next(r for r in cread(U/'directions.csv') if r['group']==g and r['case']==n)
                assert (info['best_db'] is None)==(z['base_db']=='')
                if info['best_db'] is not None:info['minus_ET_db']=info['best_db']-float(z['base_db'])
            records.append(dict(case=n,group=g,L_um=L,dx_um=p['dx'],dy_um=p['dy'],spacing_um=np.hypot(p['dx'],p['dy']),
                   grid_um=p['grid'],pad_um=p['pad'],**tests,**info,
                   rx0_um=x[0],ry0_um=y[0],Nx=len(x),Ny=len(y),raw=d.relative_to(S).as_posix(),sha_nef=sha(d/'out.nef')))
            print(n,g,'Poynting',info['best_db'],'alt',info['alt_db'],'gram',info['gram_defect'],'sz',tests['sz_relative_l2'],flush=True)
        baseline=next((S/'fem_precision'/n).glob('*/attempt-*/execution.json'),None)
        comp=dict(case=n,old_rc=None,new_rc=m['rc'],new_elapsed_s=m['elapsed_s'],
            same_indices=None,matching_files=None,checked_files=len(names),input_sha256=m['design_sha256'],execution_sha256=sha(f))
        if baseline:
            before=jread(baseline)
            assert before['design_sha256']==m['design_sha256']
            comp.update(old_rc=before['rc'],same_indices=np.array_equal(ne,np.loadtxt(baseline.parent/'out.nef')),
                max_diff_neff=max(abs(ne[:,1]-np.loadtxt(baseline.parent/'out.nef')[:,1])),
                matching_files=sum(m['outputs'][path]==before['outputs'][path] for path in names),
                max_abs_imag_neff_diff=max(abs(ne[:,2]-np.loadtxt(baseline.parent/'out.nef')[:,2])),
                min_cos_principal_fund=congruence(d,baseline.parent,range(4)),
                min_cos_principal_higher=congruence(d,baseline.parent,range(4,12)))
        compare.append(comp)
    if final:
        assert len(records)==14 and sum(z['old_rc'] is not None for z in compare)>=4
        assert len(set(z['case'] for z in compare))==7
    base=U if final else S/'partial'/'femsim'
    if records:cwrite(base/'axial_flux.csv',records);cwrite(base/'retry.csv',compare)
if __name__=='__main__':report('--final' in sys.argv)

