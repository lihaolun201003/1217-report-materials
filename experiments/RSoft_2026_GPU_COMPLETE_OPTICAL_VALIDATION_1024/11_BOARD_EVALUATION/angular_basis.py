"""Infinite-cladding multipole extension and cross-section overlap tests for real skew pairs."""
from board_base import *
import numpy as np
from scipy.special import iv,k0,k1,spherical_jn
from scipy.interpolate import BarycentricInterpolator
from numpy.polynomial.legendre import leggauss,legvander
from functools import lru_cache
from history_xt import table
SEM=NEW/'04_INTERLAYER_COUPLING'
MODE=JOB/'angular_basis/modes.npz'
def mesh(data,n):
    nodes=data['x'];f=data['f']
    assert abs(nodes[0]+3.5)<1.e-8 and abs(nodes[-1]-3.5)<1.e-8
    x,w=leggauss(n);x*=3.5;w*=3.5
    # Interpolate each element independently at a common Gauss-Legendre rule.
    J=np.zeros((n,len(nodes)))
    for a,b in zip([-3.5,-3.,0.,3.],[-3.,0.,3.,3.5]):
        ix=np.flatnonzero((nodes>=a-1.e-8)&(nodes<=b+1.e-8))
        targets=np.flatnonzero((x>a)&(x<=b))
        assert len(ix)==17
        if len(targets):
            A=BarycentricInterpolator(nodes[ix],np.eye(len(ix)),rng=7856)
            J[np.ix_(targets,ix)]=A(x[targets])
    assert np.max(abs(J.sum(axis=1)-1))<1.e-10
    fs=(J[None]@f@J.T[None])
    u,v=np.meshgrid(x,x);W=np.outer(w,w)
    return u.ravel(),v.ravel(),(fs*W).reshape(3,-1)
def coefficients(x,y,w0,gamma,order):
    t=np.arctan2(y,x);r=np.hypot(x,y)
    assert r.max()<5.
    M=np.zeros((2,order+1))
    for a,items in enumerate([range(0,order+1,4),range(1,order+1,2)]):
        for m in items:
            h=(1 if m==0 else 2)*iv(m,gamma[a]*r)*np.cos(m*t)
            M[a,m]=np.sum(h*w0[a])
    return M
def tail(x,y,data,order=12):
    """Graf's addition theorem. Odd X/Y lobes are positive at positive X/Y."""
    r=np.hypot(x,y)
    assert r.min()>18.
    c=x/r;s=y/r
    ca=np.ones_like(r);sa=np.zeros_like(r)
    out=np.zeros((3,len(r)))
    nu=float(data['nu']);C=data['moments']
    g=data['gamma'][:,None]*r
    prev=k0(g);curr=k1(g)
    out[0]=prev[0]*C[0,0]
    for m in range(1,order+1):
        ca,sa=ca*c-sa*s,sa*c+ca*s
        if m%4==0:out[0]+=curr[0]*C[0,m]*ca
        if m%2==1:
            q=C[1,m]*curr[1]
            out[1]+=q*ca
            out[2]+=q*sa*(1 if m%4==1 else -1)
        prev,curr=curr,prev+2*m*curr/g
    return (nu/(2*np.pi))*out
def verify_direct(d):
    # Direct reference uses all source quadrature weights with no expansion.
    A,B=np.meshgrid(d['x'],d['x'])
    U=A.ravel();V=B.ravel()
    F=(d['f']*np.outer(d['w'],d['w'])).reshape(3,-1)
    theta=np.linspace(0,2*np.pi,35,endpoint=False)+.013
    h,T=np.meshgrid([39.,42.,45.,50.,55.,65.,80.,120.,180.,250.],theta)
    x=(h*np.cos(T)).ravel();y=(h*np.sin(T)).ravel()
    old=tail(x,y,d,12);fine=tail(x,y,d,16)
    direct=np.zeros_like(old)
    for j in range(0,len(x),32):
        sl=slice(j,j+32)
        r=np.hypot(x[sl,None]-U,y[sl,None]-V)
        for k,b in enumerate((0,1,1)):
            direct[k,sl]=F[k]@k0(d['gamma'][b]*r).T*float(d['nu'])/(2*np.pi)
    ans=[]
    for k in (0,1,2):
        norm=np.abs(direct[0]) if k==0 else np.hypot(direct[1],direct[2])
        for order,v in ((12,old),(16,fine)):
            delta=np.abs(v[k]-direct[k])/norm
            ans.append(dict(mode=k,order=order,probes=len(x),max_error_over_family_amplitude=delta.max(),
              median_error=np.median(delta),inner_radius_um=min(np.hypot(x,y)),outer_radius_um=max(np.hypot(x,y))))
    assert max(z['max_error_over_family_amplitude'] for z in ans)<1.e-8,ans
    return ans
def weights(n,z):
    """Complex exponential moments on [-1,1] at Legendre-Gauss nodes."""
    x,w=leggauss(n);u=np.arange(n)
    J=spherical_jn(u,abs(z)[...,None])
    # j_m(-x) = (-1)^m j_m(x)
    coeff=J*(2*u+1)*(np.where(z[...,None]<0,-1j,1j)**u)
    V=legvander(x,n-1)
    return (coeff@V.T)*w
def check_weights():
    ans=[]
    for n in (8,12,16):
        x,w=leggauss(n)
        arg=np.array([-1000.,-200.,-34.,-1.,-.01,0.,.0001,1.,14.,90.,300.,1400.])
        W=weights(n,arg)
        for k in (0,1,2,3,4,7):
            v=np.zeros(k+1);v[k]=1.
            target=2*(1j**k)*spherical_jn(k,abs(arg))*np.where(arg<0,(-1)**k,1.)
            inp=legvander(x,k)[:,-1]
            err=np.max(abs(W@inp-target))
            ans.append(dict(nodes=n,degree=k,frequencies=len(arg),max_absolute_error=err))
    assert max(r['max_absolute_error'] for r in ans)<1.e-10
    return ans
def run():
    sys.path.insert(0,str(SEM))
    from spectral import Core
    c=Core(16,96.,True)
    data=dict(x=c.x,w=c.w,f=c.f,gamma=np.array([a['gamma'] for a in c.meta]),
              beta=np.array([c.meta[m]['beta'] for m in [0,1,1]]),nu=c.nu)
    x,y=np.meshgrid(c.x,c.x)
    data['moments']=coefficients(x,y,c.f*c.w2,data['gamma'],18)
    assert np.sum(c.f[1]*c.w2*x)>0 and np.sum(c.f[2]*c.w2*y)>0
    assert max(abs(c.meta[i]['beta']-r['beta']) for i,r in enumerate(jread(SEM/'sem_board/meta.json')['model']))<1.e-10
    np.savez_compressed('modes.npz',**data)
    probes=verify_direct(data)
    filon=check_weights()
    checks=[]
    for dx,dy in ((0.,50.),(10.252383365,-50.),(-15.,47.7),(70.,-45.),(-24.,95.)):
        true=c.evaluate(dx,dy,n=96)
        ref=np.array([[true[1],true[2]],[true[2],true[3]]])
        for n in (8,12,16,22,28):
            u,v,phi=mesh(data,n)
            y=tail(dx+u,dy+v,data)
            V=phi@y.T*data['nu']/(2*np.sqrt(np.outer(data['beta'],data['beta'])))
            e0=abs(V[0,0]/true[0]-1);eo=np.linalg.norm(V[1:,1:]-ref,2)/np.linalg.norm(ref,2)
            checks.append(dict(dx_um=dx,dy_um=dy,gauss_n=n,relative_error_fund=e0,relative_error_odd=eo,
               k0=V[0,0],kxx=V[1,1],kxy=V[1,2],kyy=V[2,2],k0_to_x=V[1,0],k0_to_y=V[2,0],kx_to_0=V[0,1],ky_to_0=V[0,2]))
    best=max(max(r['relative_error_fund'],r['relative_error_odd']) for r in checks if r['gauss_n']==28)
    assert best<5e-5,best
    cwrite('multipole_tests.csv',probes);cwrite('filon_tests.csv',filon);cwrite('overlap_tests.csv',checks)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'history_xt.py',HERE/'board_base.py',SEM/'spectral.py',SEM/'sem_board/meta.json']))
    jwrite('checks.json',dict(max_transverse_error=best,max_multipole_error=max(r['max_error_over_family_amplitude'] for r in probes),
       max_exponential_moment_error=max(r['max_absolute_error'] for r in filon),units='um',beta=data['beta'],
       method='scalar local Born overlap quadrature, infinite-cladding multipoles, conditional only'))
if __name__=='__main__':run()
