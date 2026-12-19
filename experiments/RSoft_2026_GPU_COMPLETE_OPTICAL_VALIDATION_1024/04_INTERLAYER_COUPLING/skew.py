"""Finite and infinite straight skew guides in homogeneous infinite cladding.
First Born projection of the scalar field. All distances in um. No assumed effective angle exponent.
Author context, theory and limitations in SKEW_METHOD.md. Always dispatched on the num lane.
"""
from spectral import *
import itertools
DIR=D/'skew'
lengths=[.1,.25,.5,1,2,5,10,20,30,50,75,100]
spacings=[10,15,20,22,24,25,27,30,35,40,45,50,55,60,65,70,75,80,90,100,125,150,200]
names=['F','X','Y']
angles=[0,.001,.003,.01,.02,.03,.05,.075,.1,.15,.2,.3,.5,.75,1,1.5,2,3,5,7.5,10]
def pack(y):
 a=np.ascontiguousarray(y,dtype=np.complex128);return json.dumps(np.stack((a.real,a.imag),-1).tolist(),separators=(',',':'))
def pwr(a):return abs(a)**2
def dba(x):return db(x) if x and np.isfinite(x) else None
def op(X):return float(np.linalg.svd(X,compute_uv=False)[0]) if np.isfinite(X).all() else np.nan
def save_tbl(out,file,rows):
 table(out/(file+'.csv'),rows)
def normalize(c):
 # Canonical signs for the reported mixed X/Y amplitudes.
 if np.sum(c.f[0]*c.w2)<0:c.f[0]*=-1
 if np.sum(c.f[1]*c.w2*c.x[None,:])<0:c.f[1:]*=-1
 return c
class Transfer:
 def __init__(self,c):
  self.c=normalize(c);self.w=c.width;self.r=c.width/2;self.x=c.x;self.n=c.nu
  self.M=c.f*c.w2[None,:,:];self.lone=np.sum(abs(self.M),axis=(1,2))
  self.beta=np.array([c.meta[j]['beta'] for j in (0,1,1)])
  self.gamma=np.array([c.meta[j]['gamma'] for j in (0,1,1)])
  self.s0=np.sqrt(self.beta[:,None]*self.beta[None,:])
 def amp(self,k,q,ss,axis,js):
  # Exponent is shifted by minus half-width times q. Undo via exp(-q*(d-w)) only.
  assert axis in (-1,1)
  x=np.exp(1j*np.outer(k,self.x))
  y=np.exp(np.outer(q,axis*self.x-self.r))
  return np.stack([np.sum((y@self.M[j])*x,axis=1)for j in js],axis=1)
 def infinite(self,d,alpha,reverse=False,detune=0):
  assert alpha>0 and d>self.w
  s=math.sin(math.radians(alpha));co=math.cos(math.radians(alpha))
  # rows are receiving modes, columns exciting modes.
  sg=-1 if reverse else 1
  val=np.zeros((3,3),complex);logs=np.full((3,3),np.nan)
  for i,j in itertools.product(range(3),repeat=2):
   # The forward equality for small alpha avoids subtracting two nearly equal betas.
   bx=self.beta[j];by=sg*(self.beta[i]+K*detune)
   k=((by-bx)+2*bx*math.sin(math.radians(alpha/2))**2)/s
   q=math.hypot(self.gamma[j],k);kr=k*co-bx*s
   fi=self.amp([-k],[q],0,1,[j])[0,0];fj=self.amp([kr],[q],0,-1,[i])[0,0]
   base=1j*self.n**2/(4*self.s0[i,j]*s*q)*fi*fj
   if base!=0:logs[i,j]=20/math.log(10)*(math.log(abs(base))-q*(d-self.w))
   val[i,j]=base*math.exp(-q*(d-self.w))
  return val,logs
 def tail(self,d,L,s):
  # Absolute majorant on removing both semi-infinite tails in this first-order integral only.
  a=s*L/2-self.w
  if a<=0:return None
  p=self.gamma;u=p*a
  return self.n**2/(4*np.pi*self.s0)*np.outer(self.lone,self.lone)*np.sqrt(np.pi/(2*u))*np.exp(-u)*2/(p*s)
 def finite(self,d,alpha,L,detune=0,density=1,reverse=False,force=False,center=0.):
  assert d>self.w and L>0
  s=math.sin(math.radians(alpha));co=math.cos(math.radians(alpha))
  tail=self.tail(d,L-2*abs(center),s)
  # The tail estimate pertains solely to finite-window truncation in this model.
  if not force and tail is not None and np.max(tail)<1.e-34:
   a,log=self.infinite(d,alpha,reverse,detune)
   return a,'infinite_with_tail',float(np.max(tail)),0
  out=np.zeros((3,3),complex);size=0
  for sources in ([0],[1,2]):
   j=sources[0];gam=self.gamma[j];bs=self.beta[j]
   # Trapezoid sampling in transverse spatial frequency. Closest repeated field is beyond support + 53 decay lengths.
   kmax=math.sqrt((gam+(45+7*(density-1))/(d-self.w))**2-gam**2)
   # Relative error requires suppressing replicas versus the local signal at d.
   # Bound the Euclidean distance to the closest repeated support, not just its x distance.
   alias=math.sqrt((d+53/gam)**2-(d-self.w)**2)
   dk=2*math.pi/((s*(L/2+abs(center))+2*self.w+alias)*density)
   count=max(16,math.ceil(kmax/dk));k=dk*np.arange(-count,count+1);q=np.hypot(gam,k);size+=len(k)
   # Avoid a degenerate diameter for very large d.
   fi=self.amp(-k,q,0,1,sources)
   fj=self.amp(k*co-bs*s,q,0,-1,[0,1,2])
   weight=np.exp(-(d-self.w)*q)/q*(dk/(2*np.pi))
   bdiff=bs*co-(-1 if reverse else 1)*(self.beta+K*detune)
   phase=k[:,None]*s+bdiff
   B=np.sinc(.5*L/math.pi*phase)*L
   if center:B=B*np.exp(1j*center*phase)
   out[:,sources]=(fj*B*weight[:,None]).T@fi
  out*=1j*self.n**2/(4*self.s0)
  return out,'spectral_finite',None if tail is None else float(np.max(tail)),size
 def parallel_check(self,d,L):
  a,how,t,n=self.finite(d,0,L)
  k=self.c.evaluate(0,d,n=92)
  truth=np.array([k[0],k[1],k[3]])
  diag=np.diag(a)/(1j*L)
  return dict(distance_um=d,L_um=L,relative_error=max(abs(diag-truth)/abs(truth)),k0_sommerfeld=truth[0],k0_spectral=diag[0].real,
    kY_sommerfeld=truth[2],kY_spectral=diag[2].real,xy_relative=abs(a[1,2])/max(abs(np.diag(a))),nodes=n)
def summarize(d,L,angle,M,method,bound,n):
 P=pwr(M);a=op(M);w=op(M[:,1:]);rw=op(M[1:,1:])
 rec=dict(d_um=d,length_mm=L/1e3,yaw_deg=angle,method=method,fourier_nodes=n,tail_amplitude_bound=bound,
  scope='finite first Born, receiver centered window, same nominal cores, scalar',weak_metric=d>=25 and a<=.03,rule_minimum=d>=50,
  op_norm=a,F_total_db=dba(P[:,0].sum()),X_total_db=dba(P[:,1].sum()),Y_total_db=dba(P[:,2].sum()),
  F_F_db=dba(P[0,0]),Y_Y_db=dba(P[2,2]),X_X_db=dba(P[1,1]),F_to_odd_db=dba(P[1:,0].sum()),odd_to_F_db=dba(P[0,1:].sum()),
  optimal_odd_db=dba(w*w),same_sector_odd_db=dba(rw*rw),odd_power_1pct_incoherent_db=dba(.99*P[:,0].sum()+.01*w*w),
  original_matrix=pack(M),absolute_valid=False,unrepresented_numeric_zero='absent cells remain blank')
 return rec
def run(output,tag):
 t=time.time();C=Transfer(Core(16,96.,refine=True))
 save(output/'settings.json',dict(source_sha=sha(Path(__file__)),basis_sha=sha(D/'spectral.py'),basis=C.c.meta,tag=tag))
 if tag in ('pilot','pilot2'):
  checks=[C.parallel_check(d,1e4) for d in spacing_set()]
  save_tbl(output,'parallel_limit',checks)
  print('parallel check',max(x['relative_error']for x in checks),flush=True)
  assert all(x['relative_error']<1.e-8 and x['xy_relative']<1.e-9 for x in checks)
  data=[];test=[];conv=[]
  for d in [25,50,80]:
   for alpha,L in [(0,1e4),(.03,1e5),(.2,5e3),(1,1e4),(2,1e4),(5,1e4),(10,1e4),(45,1200),(90,1200)]:
    M,how,bd,n=C.finite(d,alpha,L,density=1,force=True)
    N,h2,b2,n2=C.finite(d,alpha,L,density=2,force=True)
    err=op(M-N)
    test.append(dict(d=d,alpha=alpha,L=L,n=n,n2=n2,amplitude=op(M),error=err,relative=err/max(op(N),1.e-30)))
    data.append(summarize(d,L,alpha,M,how,bd,n))
    if alpha>0:
     W,logs=C.infinite(d,alpha)
     J=np.diag([1.,1.,-1.])
     alt=J@W.T@J
     conv.append(dict(d=d,alpha=alpha,L=L,finite_amplitude=op(M),infinite_amplitude=op(W),max_abs=op(M-W),tail_abs=bd,
      unsigned_transpose_difference=op(W-W.T),reflected_frame_error=op(W-alt),reflected_frame_relative=op(W-alt)/op(W) if op(W)>0 else None,finite_window_asymmetry=op(M-J@M.T@J)))
  save_tbl(output,'pilot',data);save_tbl(output,'fourier_convergence',test);save_tbl(output,'skew_limits',conv)
  assert max(x['error']for x in test)<1.e-10
  assert max(x['reflected_frame_relative']for x in conv if x['infinite_amplitude']>1.e-18)<1.e-9
 else:raise ValueError(tag)
 print('done',time.time()-t)
def spacing_set():return [15,20,25,35,50,65,90,125,150,200]
def register(tags):
 plan=[]
 for i,tag in enumerate(tags):
  folder=DIR/tag;folder.mkdir(exist_ok=True,parents=True)
  j=dict(id='skew_'+tag,lane='num',cmd=['python','../../skew.py','run',tag],cwd=folder.relative_to(R).as_posix(),expects=['settings.json',('pilot.csv' if tag in ('pilot','pilot2') else 'summary.csv')],priority=4.58+i*.001,threads=1,ram=292,timeout=12000,deps=[],group='skew',limit=1)
  plan.append(j)
 atomic(D/('skew_'+tags[0]+'.queue.jsonl'),lambda f:f.write_text(''.join(json.dumps(v)+'\n' for v in plan)))
if __name__=='__main__':
 if sys.argv[1]=='plan':register(sys.argv[2:])
 elif sys.argv[1]=='run':run(Path.cwd(),sys.argv[2])
