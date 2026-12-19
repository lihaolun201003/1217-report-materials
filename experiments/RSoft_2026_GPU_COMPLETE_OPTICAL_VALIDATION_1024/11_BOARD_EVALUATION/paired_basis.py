"""Extended scalar parity basis matched to a native blank material plane. No original files are changed."""
from board_base import *
import numpy as np
from numpy.linalg import norm,eigh
from scipy import sparse
from scipy.sparse.linalg import eigsh
from postbeam import read_field,ortho_projector
from mixed530 import verify,ARCH
import gc
def laplacian(n,even):
    D=sparse.diags([1.,-2.,1.],[-1,0,1],shape=(n,n),format='lil')
    if even:D[1,0]=D[0,1]=np.sqrt(2.)
    return D.tocsr()
def solve_square(size,h,plane,odd):
    n=round(size/h)
    x=np.arange(n+1)*h;y=x[int(odd):]
    Q=plane[int(odd):]
    N=np.full((len(y),len(x)),1.5);N[:Q.shape[0],:Q.shape[1]]=Q
    k=2.*np.pi/1.31;V=k*k*(N*N-1.5**2)
    A=sparse.kronsum(laplacian(len(x),True),laplacian(len(y),not odd),format='csr')/h**2+sparse.diags(V.ravel(),format='csr')
    z,W=eigsh(A,2,sigma=1.05*V.max(),which='LM',tol=1e-11,v0=np.random.default_rng(20261219).standard_normal(A.shape[0]))
    assert z[-1]>0 and z[0]<0
    err=norm(A@W[:,-1]-z[-1]*W[:,-1]);assert err<1.e-8
    f=W[:,-1].reshape(len(y),len(x)).copy()
    f*=np.sign(f.sum());f[:,1:]/=np.sqrt(2.)
    if not odd:f[1:,:]/=np.sqrt(2.)
    f=np.column_stack([f[:,1:][:,::-1],f])
    if odd:f=np.vstack([-f[::-1],np.zeros((1,len(f[0]))),f])
    else:f=np.vstack([f[1:][::-1],f])
    f/=norm(f)*h
    return f,dict(symmetry='odd_y' if odd else 'even',halfwidth_um=size,dx_um=h,beta_um_inv=np.sqrt(z[-1]+(1.5*k)**2),
           neff=np.sqrt(z[-1]/k**2+1.5**2),residual=err,second_eigenvalue_um_inv2=z[0],dofs=A.shape[0])
def aligned_indices(x,grid):
    h=grid[1]-grid[0]
    a=np.round((x-grid[0])/h).astype(int)
    assert a.min()>=0 and a.max()<len(grid) and np.max(abs(grid[a]-x))<1.e-7
    return a
def main(source,tier):
    d=JOB/f'mix{source}_{tier}_idx_blank';verify(d,['out.ipf'])
    meta=jread(d/'meta.json');h=meta['x_um'];ref=ARCH/f"bpm_test_{source}_{meta['old_tier']}_blank/incident.dat"
    paths=[Path(__file__),HERE/'board_base.py',HERE/'mixed530.py',d/'task.json',d/'out.ipf',d/'meta.json',ref,SCRIPTS/'xt_eigen.py']
    x,y,n,z=read_field(d/'out.ipf')
    assert abs(z-meta['real_geometry']['L']/2)<.0001
    assert abs(n.max()-1.5065)<1e-5 and abs(n.min()-1.5)<1e-5
    n0=round(7./h);test=np.arange(-n0,n0+1)*h
    n=n[np.ix_(aligned_indices(test,y),aligned_indices(test,x))].real
    sym=max(np.max(abs(n-n.T)),np.max(abs(n-n[::-1])),np.max(abs(n-n[:,::-1])))
    assert sym<1.e-7 and np.all(n[(test[:,None]**2+test[None,:]**2)>36.]<1.50001)
    u,v,refval,_=read_field(ref)
    records=[];comp=[];bank={}
    for size in (56.,91.):
        axis=np.arange(-round(size/h),round(size/h)+1)*h
        for odd in (False,True):
            F,rec=solve_square(size,h,n[n0:,n0:],odd)
            print(rec,flush=True);records.append(rec)
            if odd:
                ox=np.abs(u)<35.-1.e-8;oy=np.abs(v)<55.-1.e-8
                Q=F[np.ix_(aligned_indices(v[oy],axis),aligned_indices(u[ox],axis))]
                Y=refval[np.ix_(oy,ox)]
                comp.append(dict(halfwidth_um=size,window_x_um=35.,window_y_um=55.,max_absolute_oddY_difference=np.max(abs(Q-Y)),
                                relative_l2_oddY_difference=norm(Q-Y)/norm(Y)))
            bank[size,odd]=F
            gc.collect()
    for a,b in zip(records[:2],records[2:]):
        assert a['symmetry']==b['symmetry'];b['change_from_narrow']=b['neff']-a['neff']
        assert abs(b['change_from_narrow'])<1.e-6
    X=bank[91.,True].T;Y=bank[91.,True];F=bank[91.,False]
    modes=np.stack([F,X,Y]);gram=modes.reshape(3,-1)@modes.reshape(3,-1).T*h*h
    assert np.max(abs(gram-np.eye(3)))<1e-10
    np.savez_compressed('extended_basis.npz',axis_um=axis,labels=np.array(['0','X','Y']),modes=modes,index_core=n,core_axis_um=test)
    cwrite('eigen.csv',records);cwrite('old_mode_check.csv',comp);cwrite('sources.csv',manifest(paths))
    jwrite('checks.json',dict(source=source,tier=tier,plane_um=z,mirror_error=sym,gram_defect=np.max(abs(gram-np.eye(3))),
       size_test_um=[56.,91.],max_neff_change=max(abs(r['change_from_narrow'])for r in records[2:]),
       source_index=sha(d/'out.ipf'),domain='native real index at blank midpoint, matched parity axes, zero Dirichlet outside 91 um',
       use='entrance decomposition only, not the primary unmodified field runs',full_vector=False))
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2])
