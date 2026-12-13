"""Independent scalar forward field model for planar and non-coplanar pieces.
No data from this module is a native RSoft result. Parallel-transported square
section, metric potential through kappa^2. Symmetric split step with a periodic
Laplacian and a polynomial absorber. Adapted from Phase 5 / B / local_b.py.
"""
from common import *
from scipy import fft,sparse
from scipy.sparse.linalg import eigsh
from functools import lru_cache
from dataclasses import dataclass,asdict

@dataclass(frozen=True)
class Config:
    dx:float=.35
    ds:float=.75
    half:float=28
    cap:float=10
    damp:float=.09
    lead:float=100
    core:float=7
    ni:float=1.5065
    no:float=1.5
    wave:float=1.31
    law:str='metric'
    def __post_init__(self):
        assert abs(self.half/self.dx-round(self.half/self.dx))<1e-8 and self.no<self.ni

LEVELS={'C':Config(.5,1.5,30,10),'M':Config(),'F':Config(.25,.5,30,10),
        'U':Config(.175,.375,28,10),'H':Config(.25,.5,36,12),
        'dx':Config(.25,.75,28,10),'ds':Config(.35,.5,28,10),
        'box':Config(.35,.75,35,12),'cap':Config(damp=.045),'lead':Config(lead=300),
        'linear':Config(law='lin'),'nref':Config(law='add'),'lead50':Config(lead=50)}

@lru_cache(maxsize=3)
def basis(cfg):
    # Separate reflection sectors before solving. This fixes both degeneracy and phase.
    n=round(cfg.half/cfg.dx)
    x=(np.arange(2*n)-n+.5)*cfg.dx
    f=np.clip((cfg.core/2+cfg.dx*.5-abs(x))/cfg.dx,0,1)
    n2=cfg.no**2+(cfg.ni**2-cfg.no**2)*np.outer(f,f)
    k=2*math.pi/cfg.wave; B=k*cfg.no
    D=sparse.diags([1.,-2.,1.],[-1,0,1],shape=(n,n),format='csr')
    V=k*k*(n2[n:,n:]-cfg.no**2)/(2*B)
    def sector(px,py):
        def df(sign):return D+sparse.diags([sign,*([0]*(n-2)),sign],format='csr')
        H=sparse.kronsum(df(px),df(py),format='csr')/(2*B*cfg.dx**2)+sparse.diags(V.ravel(),format='csr')
        # Use a deterministic starting vector in the real symmetry sector.
        val,vec=eigsh(H,2,sigma=k*(cfg.ni-cfg.no)*1.02,which='LM',tol=2.e-11,
                      v0=np.random.default_rng(711).standard_normal(n*n))
        assert val[-1]>0 and val[-2]<0,(val,px,py)
        v=vec[:,-1]
        a=v.reshape(n,n)*np.sign(v.sum())/2
        both=np.hstack((px*a[:,::-1],a))
        return np.vstack((py*both[::-1,:],both)),float(val[-1]),np.linalg.norm(H@v-val[-1]*v)
    f0,b0,e0=sector(1,1); f1,b1,e1=sector(-1,1)
    modes=np.stack([f0,f1,f1.T])
    # Check the full-domain residuals and count an extra odd-odd or even mode.
    o=sparse.diags([-1,*([0]*(n-2)),-1],format='csr')+D
    Ho=sparse.kronsum(o,o,format='csr')/(2*B*cfg.dx**2)+sparse.diags(V.ravel(),format='csr')
    test=eigsh(Ho,1,sigma=k*(cfg.ni-cfg.no)*1.02,which='LM',tol=1.e-9,return_eigenvectors=False,
               v0=np.random.default_rng(712).standard_normal(n*n))
    assert test[0]<0,test
    assert max(e0,e1)<1e-8 and np.max(abs(modes.reshape(3,-1)@modes.reshape(3,-1).T-np.eye(3)))<1e-9
    nu=-4*np.sin(math.pi*fft.fftfreq(2*n))**2/(cfg.dx*cfg.dx)
    kin=(nu[None,:]+nu[:,None])/(2*B)
    cap=np.maximum(0.,(abs(x)-cfg.half+cfg.cap)/cfg.cap)**4
    absorb=cfg.damp*(cap[:,None]+cap[None,:])
    return x,n2,modes,kin,absorb,dict(neff=[(B+b0)/k,(B+b1)/k],eigen_residual=max(e0,e1),odd_odd_eigen=float(test[0]))
def integrate(seq,cfg,trace=False):
    x,n2,modes,kin,absorb,meta=basis(cfg)
    k=2*math.pi/cfg.wave; B=k*cfg.no
    flat=modes.reshape(3,-1)
    f=modes[0].astype(np.complex128)
    ss=0.; frames=[]; slices=[]; axes=[]; steps=0
    def observe(f,s,i):
        a=flat@f.ravel(); p=abs(a)**2; window=np.vdot(f,f).real
        if p.sum()>window+2e-10 or window>1.+2e-9 or p[0]<=0:raise ArithmeticError((p,window,s))
        return [s,i,*p,window,*a.real,*a.imag]
    def collect(f,s,i):
        frames.append(observe(f,s,i))
        intensity=abs(f)**2
        slices.append([intensity.sum(0)/cfg.dx,intensity.sum(1)/cfg.dx])
        axes.append(s)
    if trace:collect(f,0.,-1)
    free0=np.exp(1j*kin*cfg.ds)
    for i,(L,kx,ky) in enumerate([[cfg.lead,0.,0.],*seq,[cfg.lead,0.,0.]]):
        g=kx*x[None,:]+ky*x[:,None]
        if cfg.law=='metric':
            pot=(k*k*(n2*(1-g)**2-cfg.no**2)+(kx*kx+ky*ky)*.25)/(2*B)
        elif cfg.law=='lin':
            pot=k*k*(n2*(1-2*g)-cfg.no**2)/(2*B)
        elif cfg.law=='add':
            pot=k*k*((np.sqrt(n2)-1.503*g)**2-cfg.no**2)/(2*B)
        else:raise KeyError(cfg.law)
        cnt=int(L/cfg.ds); rem=L-cnt*cfg.ds
        for ds,N in [(cfg.ds,cnt),(rem,1)]:
            if ds<1.e-10 or N<=0:continue
            half=np.exp((1j*pot-absorb)*(ds/2))
            both=half**2
            free=free0 if ds==cfg.ds else np.exp(1j*kin*ds)
            f*=half
            chunk=max(1,round(25/ds)) if trace else N
            for m in range(N):
                f=fft.fft2(f,overwrite_x=True,workers=1)
                f*=free
                f=fft.ifft2(f,overwrite_x=True,workers=1)
                if trace and (m+1)%chunk==0 and m<N-1:collect(f*half,ss+(m+1)*ds,i-1)
                f*=half if m==N-1 else both
            steps+=N; ss+=ds*N
        if trace:collect(f,ss,i-1)
    end=observe(f,ss,len(seq))
    result=dict(length_um=ss,steps=steps,fund=end[2],guided=sum(end[2:5]),odd_x=end[3],odd_y=end[4],
                window=end[5],amps=end[6:],**meta)
    return result,(dict(x_um=x,profile=np.array(slices),s_um=np.array(axes),trace=np.array(frames),field=f) if trace else None)
def run_pair(seq,cfg,trace=False):
    sample,t=integrate(seq,cfg,trace)
    # Equal length with identical internal step breaks; no resetting the complex field.
    ref,_=integrate([[L,0,0] for L,_,_ in seq],cfg)
    losses={q+'_db':-10*math.log10(sample[q]/ref[q]) for q in ['fund','guided','window']}
    assert abs(ref['length_um']-sample['length_um'])<1.e-6
    return dict(sample=sample,reference=ref,**losses),t
def vertical(h=50,r=15000):
    a=math.acos(1-abs(h)/(2*r)); k=math.copysign(1/r,h)
    return [[r*a,0,k],[r*a,0,-k]]
if __name__=='__main__':
    for tier in ('C','M','F'):
        tick=time.monotonic()
        result,trace=run_pair(vertical(),LEVELS[tier],True)
        print(tier,time.monotonic()-tick,result,flush=True)
