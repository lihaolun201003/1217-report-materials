"""Independent first-order crossing experiment. A square union has no double-counted core.
Do not fit an amplitude or a phase to the FDTD. All angular formulae use local site axes.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(next(Path(__file__).resolve().parents[1].glob('04_*'))))
from spectral import *
from numpy.polynomial.legendre import leggauss,legvander
from scipy.special import spherical_jn
from scipy.optimize import brentq
Z=Path(__file__).resolve().parent
A0=[5.,10.,15.,20.,30.,40.,45.,50.,55.,60.,65.,70.,75.,80.,85.,90.]
def gridphase(beta,h,dt,angle):
 if not h:return beta
 th=np.radians(angle)
 v=beta/K*h/dt*np.sin(np.pi*dt/1.31)
 fun=lambda q:np.sin(q*np.cos(th)/2)**2+np.sin(q*np.sin(th)/2)**2-v**2
 return brentq(fun,0,np.pi)/h
def sv(A):return np.linalg.svd(A,compute_uv=False)[0]
def dbA(a):
 return db(float(a)) if float(a)>1e-38 else None
def arr(a):return json.dumps(np.stack((a.real,a.imag),-1).tolist(),separators=(',',':'))
def ff(y):return float(np.vdot(y,y).real)
def scales():
 return [(0,0.),(.06,.03275),(.08,.0409375),(.10,.0545833),(.12,.0655),(.15,.081875),(.18,.081875)]
class Crossing:
 def __init__(self,p=16,width=7.,ng=24):
  self.c=Core(p,96.,True,width=width);c=self.c;self.width=width;self.ng=ng;self.p=p
  self.lam=np.array([c.meta[i]['beta'] for i in [0,1,1]]);self.gamma=np.array([c.meta[i]['gamma']for i in [0,1,1]])
  # Four core elements at +/- (a-0.5), 0, with Lobatto interpolation up to degree p.
  assert len(c.x)==4*p+1 and abs(c.x[-1]-.5*width)<1e-11
  self.w0=c.x[::p];self.V=np.linalg.inv(legvander(gll(p)[0],p))
  self.exact=[];self.beta_cmp=[]
  self.nodes,self.weights=leggauss(ng)
  self.elem=[(lo,hi,slice(i*p,(i+1)*p+1))for i,(lo,hi)in enumerate(zip(self.w0,self.w0[1:]))]
  Q=[];J=[];W=[]
  for lo,hi,block in self.elem:
   y=(lo+hi)/2+(hi-lo)*self.nodes/2;v=(hi-lo)*self.weights/2
   m=np.zeros((ng,len(c.x)));m[:,block]=legvander(self.nodes,p)@self.V
   Q.extend(y);W.extend(v);J.append(m)
  self.y=np.array(Q);self.w=np.array(W);self.T=np.vstack(J)
  self.err_check=0.
 def fourier(self,k,mode,verify=False):
  # Core-limited transverse transform from exact polynomial moments.
  q=np.zeros(len(self.c.x),complex);ord=np.arange(self.p+1)
  for lo,hi,block in self.elem:
   r=(hi-lo)/2;center=(hi+lo)/2
   factor=2*r*np.exp(-1j*k*center)*(-1j)**ord*spherical_jn(ord,abs(k)*r)
   if k<0:factor*=(-1.)**ord
   coef=factor@self.V
   q[block]+=coef
   if verify and abs(k)*r<29:
    t,u=leggauss(64)
    direct=r*(u*np.exp(-1j*k*(r*t+center)))@(legvander(t,self.p)@self.V)
    self.err_check=max(self.err_check,float(np.max(abs(direct-coef))))
  return self.c.f[mode]@q
 def convolution(self,q,src):
  # For each y split every integration element at y. Avoid diagonal cusp under-integration.
  val=np.zeros_like(self.y,dtype=np.complex128)
  for a,b,sl in self.elem:
   coeff=self.V@src[sl]
   for left in [True,False]:
    lo=np.maximum(self.y-58/q,a) if left else np.maximum(a,self.y)
    hi=np.minimum(b,self.y) if left else np.minimum(b,self.y+58/q)
    hit=np.flatnonzero(hi>lo)
    if not len(hit):continue
    span=.5*(hi[hit]-lo[hit]);cen=.5*(hi[hit]+lo[hit])
    t=cen[:,None]+np.outer(span,self.nodes)
    f=np.polynomial.legendre.legval((2*t-a-b)/(b-a),coeff)
    val[hit]+=span*((np.exp(-q*np.abs(t-self.y[hit,None]))*f)@self.weights)
  return self.c.nu/(2*q)*val
 def evaluate(self,angle,sgn=1,h=0.,dt=0.,allm=False):
  z=math.radians(angle);s=math.sin(z);c=math.cos(z)
  betas=[gridphase(t,h,dt,0.)for t in self.lam]
  betar=[gridphase(t,h,dt,angle)for t in self.lam]
  full=np.zeros((3,3),complex);opposite=full.copy();overlap=full.copy();whole=full.copy()
  for l in (range(3) if allm else [0]):
   for j in range(3):
    if (l==2)!=(j==2):continue # exact parity across y=0, not a claim about a real device
    bs=betas[l];br=sgn*betar[j];kx=(br-bs*c)/s;ku=(bs-br*c)/s
    X=self.fourier(kx,l,angle==90 and h==0);Y=self.fourier(ku,j)
    gs=self.T@X;gr=self.T@Y
    qx=np.hypot(self.gamma[l],kx);qu=np.hypot(self.gamma[j],ku)
    if h==0:assert abs(qx-qu)<2.e-11
    # Same outgoing and inward modal flux convention for every angle.
    f0=1j*self.c.nu/(2*s*np.sqrt(self.lam[l]*self.lam[j]))
    halfcell=f0*np.dot(self.w*gr,gs)
    A=f0*np.dot(self.w*gr,self.convolution(qx,X))
    B=f0*np.dot(self.w*gs,self.convolution(qu,Y))
    whole[j,l]=A;overlap[j,l]=halfcell
    full[j,l]=A-halfcell;opposite[j,l]=B-halfcell
  first=ff(full[:,0]);fund=abs(full[0,0])**2
  return dict(angle=angle,receive='P3' if sgn>0 else 'P4',h=h,dt=dt,width=self.width,order=self.p,n_gauss=self.ng,
    beta_source=betas[0],beta_receiver=sgn*betar[0],beta_odd=betas[1],source_core_phase_rad=betas[0]*self.width,
    cycles_across=betas[0]*self.width/(2*np.pi),branch_all_db=dbA(first),branch_fund_db=dbA(fund),
    branch_x_db=dbA(abs(full[1,0])**2),x_fraction=abs(full[1,0])**2/first if first>1e-38 else None,
    all_dual_db=dbA(ff(opposite[:,0])),union_removal_db=dbA(ff(overlap[:,0])),volume_only_db=dbA(ff(whole[:,0])),
    op_norm=sv(full),subdomain_mismatch=sv(full-opposite),same_y_symmetry=True,all_drives=allm,
    transfer=arr(full)if allm else None,fund_column=arr(full[:,0]),dual_column=arr(opposite[:,0]),
    x_transform_residual=self.err_check,absolute_xt=False,method='continuum scalar, first order' if h==0 else 'phase-only discrete perturbation of the continuum integral')
def pilot():
 out=[];curves=[]
 for p,n in [(12,20),(16,28),(20,40)]:
  m=Crossing(p,ng=n)
  for a in [5.,15.,45.,60.,75.,90.]:
   for s in (1,-1):out.append(m.evaluate(a,s,allm=True))
  for h,dt in scales():
   for a in [45.,75.,90.]:
    for s in [1,-1]:curves.append(m.evaluate(a,s,h,dt))
 table('core.csv',out);table('dispersion.csv',curves)
 assert max(t['x_transform_residual']for t in out)<1.e-10
 assert max(t['subdomain_mismatch']for t in out)<1e-10
 errors=[]
 for a in [5.,15.,45.,60.,75.,90.]:
  for branch in ['P3','P4']:
   A,B,C=[q for q in out if q['angle']==a and q['receive']==branch]
   errors.append(dict(angle=a,branch=branch,all_12minus16=A['branch_all_db']-B['branch_all_db'],all_16minus20=B['branch_all_db']-C['branch_all_db'],
     f_16minus20=B['branch_fund_db']-C['branch_fund_db'],x_16minus20=B['branch_x_db']-C['branch_x_db'],amplitude=C['op_norm']))
 table('error.csv',errors);save('tested.json',dict(n=len(out),n_sensitivity=len(curves),max_change=max(abs(r['all_16minus20'])for r in errors),
  max_y_dual=max(r['subdomain_mismatch'] for r in out),max_moment_error=max(t['x_transform_residual']for t in out),sha=sha(Path(__file__))))
def launch():
 d=Z/'crossborn'/'pilot';d.mkdir(parents=True,exist_ok=True)
 j=dict(id='xborn_pilot',lane='num',cmd=['python','../../cross_kernel.py','run'],cwd=d.relative_to(R).as_posix(),ram=165,threads=1,priority=3.37,timeout=1800,expects=['core.csv','dispersion.csv','error.csv','tested.json'])
 atomic(Z/'xborn.queue.jsonl',lambda p:p.write_text(json.dumps(j)+'\n'))
if __name__=='__main__':
 if len(sys.argv)>1:pilot()
 else:launch()

