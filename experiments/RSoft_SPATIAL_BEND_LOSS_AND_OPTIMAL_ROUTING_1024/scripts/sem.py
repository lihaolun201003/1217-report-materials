"""Independent scalar spectral-element propagator for long, coherent checks.

Real Galerkin kinetic term, lumped Gauss-Lobatto mass and aligned sharp core;
the metric potential uses the Bishop curvature vector in the travelling frame.
Retain ALL complex eigenvectors in each section. No projected state or source
at a join. Guide projections are measurements only, never propagation steps.
Units um. Discrete longitudinal action by matrix exponential.
"""
from common import *
from scipy.special import roots_jacobi,eval_legendre
from scipy import linalg as la
from functools import lru_cache
from dataclasses import dataclass,asdict,replace
from collections import Counter
import psutil
from field import vertical
@dataclass(frozen=True)
class Variant:
    deg:tuple=(5,8,6)
    half:float=32.
    cap:float=12.
    absorption:float=.09
    no:float=1.5
    ni:float=1.5065
    width:float=7.
    wavelength:float=1.31
    lead:float=100.
    dim:int=0
    well_fraction:float=.87
    enrich:int=0
    def slug(self):return uid({'config':asdict(self),'method':'GLL_metric.v1'})[:20]

CONFIGS={'p0':Variant((4,5,6)),'p1':Variant((4,7,6)),'p2':Variant(),
         'p3':Variant((6,10,8)),'p4':Variant((8,12,10)),
         'p2w':Variant((7,10,6),40,16.),'p3w':Variant((8,12,8),40,16.),
         'p2c':Variant(absorption=.045),'p2h':Variant(absorption=.18)}
for nd in [12,14,16,18,20,22,24,26,28,32,36,40]:
    CONFIGS['g'+str(nd)]=Variant((10,14,10),dim=nd)
CONFIGS['g24w']=Variant((12,16,10),40.,16.,dim=24)
CONFIGS['g28w']=Variant((12,16,10),40.,16.,dim=28)
CONFIGS['g24c']=replace(CONFIGS['g24'],absorption=.045)
CONFIGS['g24h']=replace(CONFIGS['g24'],absorption=.18)
DEST=ROOT/'06_physical_mechanism'/'coherent'
CACHE=S/'spectral'
for nd in [12,14,16,18,20,22,24,26,28,30,32,34,36,40]:
    for add in [2,3,4]:CONFIGS['s%d_%d'%(nd,add)]=Variant((10,14,10),dim=nd,enrich=add)
    CONFIGS['s%dw'%nd]=Variant((12,16,10),40,16.,dim=nd,enrich=3)
    CONFIGS['s%dc'%nd]=Variant((10,14,10),absorption=.045,dim=nd,enrich=3)
    CONFIGS['s%dh'%nd]=Variant((10,14,10),absorption=.18,dim=nd,enrich=3)
def rule(p):
    x=np.r_[-1,roots_jacobi(p-1,1,1)[0],1]
    w=2./(p*(p+1)*eval_legendre(p,x)**2)
    xx=x[:,None]-x[None,:]
    np.fill_diagonal(xx,1)
    u=1./np.prod(xx,axis=1)
    D=(u[None,:]/u[:,None])/xx
    np.fill_diagonal(D,0);np.fill_diagonal(D,-D.sum(1))
    assert max(abs(D@(x**p)-p*x**(p-1)))<1.e-10 and abs(w.sum()-2)<1.e-13
    return x,w,D
def axis(c):
    a,b,h=c.half,c.half-c.cap,c.width/2
    bounds=[-a,-b,-h,h,b,a];degrees=c.deg+c.deg[-2::-1]
    n=sum(degrees)+1
    K=np.zeros((n,n));x=np.zeros(n);m=np.zeros(n);core=np.zeros(n)
    i=0
    for j,(lo,hi,p) in enumerate(zip(bounds,bounds[1:],degrees)):
        r,w,D=rule(p);jac=(hi-lo)/2
        u=slice(i,i+p+1)
        x[u]=lo+(r+1)*jac
        m[u]+=w*jac
        if j==2:core[u]=w*jac
        K[u,u]+=((D.T*w)@D)/jac
        i+=p
    assert np.max(abs(K@np.ones(n)))<1e-10 and abs(sum(core)-c.width)<1e-10 and abs(m.sum()-2*a)<1.e-11
    # Enforce machine-precision reflection in grids/listing, endpoints Dirichlet.
    x=(x-x[::-1])*.5;m=(m+m[::-1])*.5;core=(core+core[::-1])*.5
    K=(K+K.T+K[::-1,::-1]+K.T[::-1,::-1])*.25
    x=x[1:-1];b=(core/m)[1:-1];m=m[1:-1]
    K=K[1:-1,1:-1]/np.sqrt(m[:,None]*m[None,:])
    return x,m,b,K
def parity(n,sign):
    mid=n//2
    J=np.eye(n)
    if sign==0:return J
    Q=(J[:,:mid]+sign*J[:,::-1][:,:mid])/math.sqrt(2.)
    if n%2 and sign==1:Q=np.column_stack([Q,J[:,mid]])
    return Q
def q2(n,a,b):
    return np.kron(parity(n,b),parity(n,a))

@lru_cache(maxsize=6)
def enrich_modes(dims,half,cap,width,ni,no,wave):
    # Two singular subspaces from the straight guide on the full GLL stencil.
    # These are used to improve the core resolution of the 1-D Ritz basis.
    # No information from bend outputs is used.
    from scipy import sparse as sp
    from scipy.sparse.linalg import eigsh
    x,m,frac,K=axis(Variant(dims,half,cap,width=width))
    n=len(x);k=2*np.pi/wave
    V0=k*k*(ni**2-no**2)
    H=sp.diags(V0*np.outer(frac,frac).ravel())-sp.kronsum(sp.csc_matrix(K),sp.csc_matrix(K))
    modes=[]
    for sign in [1,-1]:
        Q=sp.kron(sp.csc_matrix(parity(n,1)),sp.csc_matrix(parity(n,sign)),format='csc')
        B=Q.T@H@Q
        e,b=eigsh(B,1,sigma=V0*1.001,v0=np.random.default_rng(1723).standard_normal(B.shape[0]),tol=1.e-12)
        y=Q@b[:,0];assert np.linalg.norm(H@y-e[0]*y)<2e-9
        modes.append(y.reshape(n,n))
    A=np.column_stack([modes[0],modes[1],modes[1].T])
    return {s:la.svd(parity(n,s).T@A,full_matrices=False)[0] for s in [1,-1]}

class Solver:
    def __init__(self,c,cache=True,save_min=3):
        self.c=c;self.cache=cache;self.save_min=save_min
        self.work=CACHE/'factors'/c.slug()
        self.counts=Counter(); self.events=[]
        self.x,self.weights,frac,self.K=axis(c)
        self.k0=2*np.pi/c.wavelength;self.B=c.no*self.k0
        n=self.n=c.dim or len(self.x);I=np.eye(n)
        v=np.maximum(0.,(abs(self.x)-(c.half-c.cap))/c.cap)**4
        if not c.dim:
            self.n2=c.no**2+(c.ni**2-c.no**2)*np.outer(frac,frac)
            self.base=-(np.kron(self.K,I)+np.kron(I,self.K))/(2*self.B)
            self.atten=c.absorption*(v[:,None]+v[None,:])
        else:
            # Rayleigh-Ritz reduction in a separable reference well on the same
            # boundary-aligned high-order grid. Retain both parity sectors.
            assert n<len(self.x) and n%2==0
            t1=-self.K+np.diag(frac*c.well_fraction*self.k0**2*(c.ni**2-c.no**2))
            quads=[]
            for sign in (1,-1):
                q=parity(len(self.x),sign)
                vals,V=la.eigh(q.T@t1@q)
                U0=V[:,-n//2:]
                if c.enrich:
                    E=enrich_modes(c.deg,c.half,c.cap,c.width,c.ni,c.no,c.wavelength)[sign]
                    M=np.column_stack([U0[:,c.enrich:],E[:,:c.enrich]])
                    U0,R=la.qr(M,mode='economic')
                    assert min(abs(R.diagonal()))>1e-10
                quads.append(q@U0@parity(n,sign).T)
            U=self.U=sum(quads)
            assert np.max(abs(U.T@U-I))<1e-11 and np.max(abs(U-U[::-1,::-1]))<1e-11
            def projected(w):return (U.T*w)@U
            self.clad=[I,projected(self.x),projected(self.x**2)]
            self.core=[projected(frac*self.x**p) for p in range(3)]
            A=projected(c.absorption*v)
            self.atten=np.kron(A,I)+np.kron(I,A)
            T=U.T@self.K@U
            self.base=-(np.kron(T,I)+np.kron(I,T))/(2*self.B)
        H=self.hamiltonian(0.,0.,damp=False).real
        modes=[];beta=[];extra=[];res=[];self.ops={}
        for a,b in [(1,1),(-1,1),(1,-1),(-1,-1)]:
            Q=q2(n,a,b)
            h=Q.T@H@Q
            z,V=la.eigh(h,subset_by_index=[len(h)-2,len(h)-1])
            if a+b==-2:extra.append(z[-1]);break
            extra.append(z[0])
            f=Q@V[:,-1];f*=np.sign(np.sum((f.reshape(n,n))[n//2+1:,n//2+1:]))
            modes.append(f);beta.append(z[-1]);res.append(np.linalg.norm(H@f-z[-1]*f))
        self.modes=np.array(modes)
        self.beta=np.array(beta)
        assert min(beta)>0 and max(extra)<0 and max(res)<1e-8
        assert abs(beta[1]-beta[2])<1e-10 and max(abs((self.modes@self.modes.T-np.eye(3)).ravel()))<1.e-11
        self.info=dict(nxy=n,n=n*n,residual=max(res),beta0=beta[0],beta1=beta[1],
           equivalent_neff0=(self.B+beta[0])/self.k0,equivalent_neff1=(self.B+beta[1])/self.k0,
           gap_to_fourth=-max(extra),beat_um=2*np.pi/(beta[0]-beta[1]))
        self.start=self.modes[0].astype(np.complex128)
        self.permutations={}
        self._head=None
    def hamiltonian(self,kx,ky,damp=True):
        if self.c.dim:
            # Monomials on both axes, x fast. Include the core indicator
            # exactly in the GLL quadrature before Galerkin restriction.
            def terms(f,bulk):
                g=np.kron(f[0],f[0]) if bulk else 0.
                g=g-2*kx*np.kron(f[0],f[1])-2*ky*np.kron(f[1],f[0])
                g=g+kx**2*np.kron(f[0],f[2])+ky**2*np.kron(f[2],f[0])+2*kx*ky*np.kron(f[1],f[1])
                return g
            pot=self.c.no**2*terms(self.clad,False)+(self.c.ni**2-self.c.no**2)*terms(self.core,True)
            H=self.base+(self.k0**2/(2*self.B))*pot
            H.ravel()[::len(H)+1]+=.25*(kx*kx+ky*ky)/(2*self.B)
            if damp:H=H+1j*self.atten
            return (H+H.T)*.5
        g=kx*self.x[None,:]+ky*self.x[:,None]
        pot=(self.k0**2*(self.n2*(1-g)**2-self.c.no**2)+.25*(kx*kx+ky*ky))/(2*self.B)
        H=self.base.astype(complex) if damp else self.base.copy()
        if damp:pot=pot+1j*self.atten
        H.ravel()[::len(H)+1]+=pot.ravel()
        return H
    def operator(self,kx,ky,full=False):
        t0=time.perf_counter()
        H=self.hamiltonian(kx,ky)
        n=self.n
        # Analytically block-diagonal for the straight or axial curvatures.
        px=[1,-1] if not full and kx==0 else [0]
        py=[1,-1] if not full and ky==0 else [0]
        errs=[];inv_err=[];mats=[];cost=[];wmin=[]
        for a in px:
            for b in py:
                Q=q2(n,a,b) if (a or b) else None
                h=Q.T@H@Q if Q is not None else H
                w,V=la.eig(h,overwrite_a=False,check_finite=False)
                # Complex symmetric does not imply unitary.
                inv=la.inv(V,check_finite=False)
                scale=np.linalg.norm(V,ord=1)*np.linalg.norm(inv,ord=1)
                r=np.linalg.norm(h@V-V*w,ord=np.inf)/np.linalg.norm(V,ord=np.inf)
                q=np.linalg.norm(inv@V-np.eye(len(w)),ord=np.inf)
                cost.append(scale);inv_err.append(q);errs.append(r);wmin.append(w.imag.min())
                pose=(Q@V if Q is not None else V)
                back=(inv@Q.T if Q is not None else inv)
                mats.append((w,pose,back))
        record=dict(kx=kx,ky=ky,blocks=len(mats),eval_residual=max(errs),inv_residual=max(inv_err),cond1=max(cost),
                 attenuation_min=min(wmin),elapsed_s=time.perf_counter()-t0)
        assert min(wmin)>-2.e-12 and max(errs)<1.e-8 and max(inv_err)<1.e-7,record
        return (np.concatenate([x[0] for x in mats]),np.column_stack([x[1] for x in mats]),np.vstack([x[2] for x in mats])),record
    def transform(self,kx,ky):
        a,b=kx<0,ky<0
        flip=abs(kx)<abs(ky)
        key=(a,b,flip)
        if key not in self.permutations:
            idx=np.arange(self.n**2).reshape(self.n,self.n)
            if a:idx=idx[:,::-1]
            if b:idx=idx[::-1]
            if flip:idx=idx.T
            self.permutations[key]=(idx.ravel(),np.argsort(idx.ravel()))
        # Roundoff-only grouping, bounded and logged in every trajectory.
        k=tuple(round(v,16) for v in (max(abs(kx),abs(ky)),min(abs(kx),abs(ky))))
        return k,self.permutations[key]
    def get(self,k):
        if k in self.ops:return self.ops[k]
        self.counts[k]+=1
        p=self.work/(uid(k)[:24]+'.npz')
        if self.cache and p.is_file():
            with np.load(p) as z:
                assert tuple(z['k'])==k
                op=tuple(z[a] for a in ('w','V','inv'));info=json.loads(str(z['info']))
        else:
            op,info=self.operator(*k)
            if self.cache and self.counts[k]>=self.save_min:
                self.work.mkdir(exist_ok=True,parents=True)
                tmp=p.with_suffix('.'+str(os.getpid())+'.npz')
                np.savez(tmp,k=k,w=op[0],V=op[1],inv=op[2],info=json.dumps(info))
                os.replace(tmp,p)
        self.events.append(info)
        # The two recurring straight and minimum radius operators persist.
        if k[1]==0 and (k[0]==0 or abs(k[0]-1./15000.)<1e-16):
            self.ops[k]=op
        else:
            keys=[name for name in self.ops if name[1]>0 or name[0]>0 and abs(name[0]-1./15000.)>1e-16]
            if keys:del self.ops[keys[0]]
            self.ops[k]=op
        return op

    def apply(self,L,kx,ky,v,check=False):
        k,(a,b)=self.transform(kx,ky)
        w,V,inv=self.get(k)
        u=(V@(np.exp(1j*L*w)*(inv@v[a])))[b]
        err=max(abs(k[0]-max(abs(kx),abs(ky))),abs(k[1]-min(abs(kx),abs(ky))))
        if check:
            w1,Q,P=self.operator(kx,ky,True)[0]
            test=Q@(np.exp(1j*L*w1)*(P@v))
            print('D4',L,kx,ky,np.linalg.norm(test-u),flush=True)
            assert np.linalg.norm(test-u)<1.e-7
        return u,err

    def run(self,seq,detail=False):
        tr=[]
        begin=time.perf_counter()
        def obs(v,L):
            a=self.modes@v;p=abs(a)**2
            return [L,float(p[0]),float(p[1]+p[2]+p[0]),float(np.vdot(v,v).real),float(p[1]),float(p[2]),*a.real.tolist(),*a.imag.tolist()]
        if self._head is None:self._head=self.apply(self.c.lead,0,0,self.start)[0]
        u=self._head;z=self.c.lead;err=0.;prev=float(np.vdot(u,u).real);excess=abs(prev-1) if prev>1 else 0
        if detail:tr.append(obs(u,z))
        for L,kx,ky in [*seq,[self.c.lead,0.,0.]]:
            u,d=self.apply(L,kx,ky,u)
            norm=float(np.vdot(u,u).real)
            excess=max(excess,norm-prev);prev=norm
            err+=d*L;z+=L
            if detail:tr.append(obs(u,z))
        r=self.apply(z,0.,0.,self.start)[0]
        p=obs(u,z);q=obs(r,z)
        assert excess<1.e-7 and p[1]<=p[2]<=p[3]+1.e-9 and min(p[1],q[1])>0 and abs(q[1]-1.)<.003,(p,q,excess)
        ans=dict(length_um=z-2*self.c.lead,fund_db=-10*math.log10(p[1]/q[1]),guided_db=-10*math.log10(p[2]/q[2]),
              window_db=-10*math.log10(p[3]/q[3]),fund=p[1],guided=p[2],window=p[3],end_x=p[4],end_y=p[5],
              ref_fund=q[1],ref_guided=q[2],rounding_integral_rad=err,maximum_step_gain=excess,
              elapsed_s=round(time.perf_counter()-begin,6))
        if detail:ans.update(trace=tr,out=p,ref=q)
        return ans
if __name__=='__main__':
    for key in sys.argv[1:] or ['p0','p1','p2']:
        tick=time.perf_counter()
        solver=Solver(CONFIGS[key],cache=False)
        print(key,solver.info,flush=True)
        for name,seq in [('V50',vertical()),('V450',vertical(450)),('P45',[[15000.*math.pi/4.,1./15000.,0.]])]:
            t=solver.run(seq)
            print(name,*[round(t[k],7) for k in ('fund_db','guided_db','window_db','ref_fund','elapsed_s')],flush=True)
        print('duration',time.perf_counter()-tick,flush=True)

