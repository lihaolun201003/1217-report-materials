"""Reconstruct scalar modes over full source-normal planes for an independent reciprocity audit."""
from board_base import *
from angular_basis import MODE,SEM,tail
from history_xt import table
from numpy.polynomial.chebyshev import chebvander,chebval2d,chebder
from numpy.polynomial.legendre import leggauss
from scipy.special import k0,k1
import numpy as np
from numpy.linalg import norm
from functools import lru_cache
sys.path.insert(0,str(SEM))
from spectral import line
def extend(d):
    """Solve the homogeneous-cladding resolvent with the saved spectral-element core field as forcing."""
    errors=[];z=[];axis=None
    for odd in (False,True):
        y=line(16,False,96.,0.,7.,True);x=line(16,odd,96.,0.,7.,True)
        yy,xx=y['ic'],x['ic'];q=d['f'][int(odd),32:,32+int(odd):]
        assert q.shape==(len(yy),len(xx))
        assert np.max(abs(d['x'][32+int(odd):]-x['grid'][xx]))<1.e-11
        def weighted(a):
            i=a['ic'];w=a['w']/np.sqrt(a['mass'][i]);return a['U'][i].T*w
        F=(weighted(y)@q)@weighted(x).T
        K=d['gamma'][int(odd)]**2+y['lam'][:,None]+x['lam'][None,:]
        coeff=F*float(d['nu'])/K
        U=(y['U']@coeff@x['U'].T)/np.sqrt(y['mass'][:,None]*x['mass'][None,:])
        err=norm(U[np.ix_(yy,xx)]-q)/norm(q)
        errors.append(dict(odd=odd,source_norm=norm(coeff),relative_error=err))
        assert err<1.e-9 and abs(norm(coeff)-.5)<1.e-8,(odd,err,norm(coeff))
        if odd:U=np.column_stack((np.zeros(len(U)),U))
        axis=y['grid']
        z.append(U)
    return axis,np.stack([z[0],z[1],z[1].T]),errors
def prolong(x,y,d,b,order):
    """Graf multipoles and analytic directional derivative of each azimuthal harmonic."""
    r=np.hypot(x,y);assert min(r)>17.9
    c=x/r;s=y/r;rad=c*b[0]+s*b[1];ang=(c*b[1]-s*b[0])/r
    u=np.ones_like(c);v=np.zeros_like(c);nu=float(d['nu']);C=d['moments']
    out=np.zeros((3,len(r)));der=np.zeros_like(out)
    g=d['gamma'][:,None];w=g*r
    prev=k0(w);curr=k1(w)
    out[0]=C[0,0]*prev[0]
    der[0]=-C[0,0]*curr[0]*g[0]*rad
    for n in range(1,order+1):
        u,v=u*c-v*s,v*c+u*s
        if n%4==0:
            k=0;z=C[k,n]*curr[k];zp=-g[k]*prev[k]*C[k,n]-n*z/r
            out[0]+=z*u;der[0]+=zp*rad*u-z*n*ang*v
        if n%2==1:
            k=1;z=C[k,n]*curr[k];zp=-g[k]*prev[k]*C[k,n]-n*z/r
            sig=1. if n%4==1 else -1.
            out[1]+=z*u;der[1]+=zp*rad*u-z*n*ang*v
            out[2]+=sig*z*v;der[2]+=sig*(zp*rad*v+z*n*ang*u)
        prev,curr=curr,prev+2*n*curr/w
    return out*(nu/(2.*np.pi)),der*(nu/(2.*np.pi))
class Full:
    def __init__(self,d):
        self.d=d;self.axis,self.modes,self.errors=extend(d)
        self.cuts=np.asarray([0.,3.,3.5,4.,6.5,12.,24.])
        assert np.max(abs(self.axis[:97:16]-self.cuts))<1.e-9
    @lru_cache(None)
    def coeff(self,i,j):
        def matrix(k):
            sl=slice(k*16,k*16+17);n=self.axis[sl];x=(2.*n-n[0]-n[-1])/(n[-1]-n[0])
            V=np.linalg.inv(chebvander(x,16));assert np.linalg.cond(V)<100.
            return sl,V
        si,Vi=matrix(i);sj,Vj=matrix(j)
        Q=Vj@self.modes[:,sj,si]@Vi.T
        return Q,chebder(Q,axis=2),chebder(Q,axis=1)
    def inner(self,x,y,b):
        ax,ay=abs(x),abs(y);diag=np.stack([np.ones_like(x),np.where(x<0.,-1.,1.),np.where(y<0.,-1.,1.)])
        dx=diag[1]*b[0];dy=diag[2]*b[1]
        i=np.searchsorted(self.cuts,ax,side='right')-1;j=np.searchsorted(self.cuts,ay,side='right')-1
        assert max(i.max(),j.max())<=5
        out=np.zeros_like(diag);grad=np.zeros_like(diag)
        batches=i*10+j
        for code in np.unique(batches):
            p,q=divmod(int(code),10);k=np.flatnonzero(batches==code)
            sx=2./(self.cuts[p+1]-self.cuts[p]);sy=2./(self.cuts[q+1]-self.cuts[q])
            X=(ax[k]-self.cuts[p])*sx-1.;Y=(ay[k]-self.cuts[q])*sy-1.
            vals,xvals,yvals=self.coeff(p,q)
            for h,(f,gx,gy)in enumerate(zip(vals,xvals,yvals)):
                out[h,k]=chebval2d(Y,X,f)
                if b[0]!=0.:grad[h,k]+=chebval2d(Y,X,gx)*sx*dx[k]
                if b[1]!=0.:grad[h,k]+=chebval2d(Y,X,gy)*sy*dy[k]
        return diag*out,diag*grad
    def __call__(self,x,y,b=(0.,0.),order=18):
        r=np.hypot(x,y)
        z=np.empty((3,len(r)));v=np.empty_like(z)
        k=(r<=18.)
        if np.any(k): z[:,k],v[:,k]=self.inner(x[k],y[k],b)
        if np.any(~k):z[:,~k],v[:,~k]=prolong(x[~k],y[~k],self.d,b,order)
        return z,v
    def test(self):
        b=np.array([.3,-.4])
        theta=np.arange(36)*(2*np.pi/36.)+.075
        x=18.7*np.cos(theta);y=18.7*np.sin(theta)
        fi,di=self.inner(x,y,b);fo,do=prolong(x,y,self.d,b,18)
        eps=1.e-4
        check=tail(x,y,self.d,order=18)
        assert norm(check-fo)<1.e-14
        assert norm(fi-fo)/norm(fo)<1.e-6
        assert norm(di-do)/norm(do)<1.e-5
        grads=[]
        for r in (2.95,6.2,9.,18.7,49.,80.):
            x=r*np.cos(theta);y=r*np.sin(theta)
            a,d=self(x,y,b);g=(self(x+eps*b[0],y+eps*b[1])[0]-self(x-eps*b[0],y-eps*b[1])[0])/(2.*eps)
            grads.append(dict(radius_um=r,delta_amp=norm(g-d),relative_derivative_error=norm(g-d)/norm(d)))
        assert max(v['relative_derivative_error'] for v in grads)<1.e-5
        return dict(sem_extension=self.errors,test_radius_um=18.7,interface_mode_discrepancy=norm(fi-fo)/norm(fo),
             interface_gradient_discrepancy=norm(di-do)/norm(do),finite_difference=grads)
def quadrature(n,bound,det):
    """Tensor Gauss quadrature resolves both core interfaces, with tilted receiver edge intercepts at x'=y'=0."""
    offsets=np.array([0.,3.,3.5,4.,6.5,12.,18.,24.,32.,48.,64.,80.,96.,bound])
    offsets=np.unique(offsets[offsets<=bound]);offsets=np.r_[-offsets[:0:-1],offsets]
    centers,scale=det
    edges=np.unique(np.r_[offsets,centers+scale*offsets])
    tiny=np.flatnonzero(np.diff(edges)<1.e-8)
    edges=np.delete(edges,tiny)
    assert np.min(np.diff(edges))>1.e-9
    mid=(edges[1:]+edges[:-1])*.5;half=np.diff(edges)*.5
    t,w=leggauss(n)
    return (mid[:,None]+half[:,None]*t).ravel(),(half[:,None]*w).ravel()
if __name__=='__main__':
    d=table(MODE);full=Full(d);check=full.test();print(check)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'angular_basis.py',HERE/'history_xt.py',MODE,SEM/'spectral.py']))
    jwrite('checks.json',check)
