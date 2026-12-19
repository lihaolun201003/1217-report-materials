"""Scalar 2D Helmholtz. Interface-conforming Gauss-Lobatto spectral elements.
The free transverse inverse is diagonalized by 1D generalized eigenvectors.
Only the core is iterated. A separate infinite-cladding Green integral evaluates transfer.
No evanescent tail is measured by subtracting nearly equal propagation constants."""
from pathlib import Path
import sys,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
from numpy.polynomial.legendre import Legendre
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh,LinearOperator
from scipy.optimize import brentq
from scipy.special import k0
from functools import lru_cache
D=Path(__file__).resolve().parent
K=2*np.pi/1.31; NC=1.5065; NS=1.5; B=K*NS; NU=K*K*(NC**2-NS**2)
@lru_cache(maxsize=None)
def gll(p):
 P=Legendre.basis(p); x=np.r_[-1.,P.deriv().roots(),1.]
 w=2./p/(p+1)/P(x)**2
 delta=x[:,None]-x[None,:];np.fill_diagonal(delta,1.)
 T=P(x)[:,None]/P(x)[None,:]/delta
 np.fill_diagonal(T,0); np.fill_diagonal(T,-T.sum(1))
 assert np.max(abs(T@x**p-p*x**(p-1)))<2e-9
 return x,w,T.T@(w[:,None]*T)
@lru_cache(maxsize=150)
def line(p,odd,half=96.,center=0.,width=7.,refine=False):
 c=width/2
 nodes=sorted(set([0.,*[center+q for q in [c,6.5,12.,24.,48.,96.,half] if q<=half],*[center-q for q in (0.,c,6.5,12.,24.,48.,96.) if center>q]]))
 if refine:
  nodes=sorted(set(nodes+[center+u for u in [c-.5,c+.5,-c-.5,-c+.5] if center+u>0]))
 x,w,k=gll(p);n=1+p*(len(nodes)-1)
 z,M,C,T=np.zeros(n),np.zeros(n),np.zeros(n),np.zeros((n,n))
 for l,(a,b) in enumerate(zip(nodes,nodes[1:])):
  g=slice(l*p,l*p+p+1); z[g]=a+(b-a)*(1+x)/2;M[g]+=w*(b-a)/2;T[g,g]+=2*k/(b-a)
  if abs((a+b)/2-center)<c:C[g]+=w*(b-a)/2
 assert abs(C.sum()-(width if center else c))<1e-11
 take=slice(int(odd),-1)
 sc=1/np.sqrt(M[take]);T=T[take,take]*sc[:,None]*sc[None,:]
 val,u=eigh(T,driver='evd')
 ix=np.flatnonzero(C[take]>0);ratio=np.sqrt(C[take][ix]/M[take][ix])
 return dict(lam=val,U=u,grid=z[take],mass=M[take],ic=ix,w=C[take][ix],ratio=ratio,E=ratio[:,None]*u[ix,:])
def solve(p,px,py,L=96.,sep=0.,rank=0,refine=False,width=7.,nu=NU):
 x=line(p,px,L,0.,width,refine); y=line(p,py,L,sep/2,width,refine)
 qx,qy=x['E'],y['E']; size=qx.shape[0]*qy.shape[0]
 free=y['lam'][:,None]+x['lam'][None,:]
 seed=np.random.default_rng(102418).normal(size=size)
 def eigen(sq,full=False):
  inv=nu/(free+sq)
  def mv(a):return (qy@((qy.T@a.reshape(len(qy),len(qx))@qx)*inv)@qx.T).ravel()
  op=LinearOperator((size,size),matvec=mv,dtype=float)
  z,U=eigsh(op,k=rank+1,which='LA',tol=5e-14,ncv=min(14,size),v0=seed)
  if not full:return z[0]-1.
  a=U[:,0]
  psi=(qy.T@a.reshape(len(qy),len(qx))@qx)*inv
  psi/=np.linalg.norm(psi)
  s=y['U']@psi@x['U'].T
  if s[np.ix_(y['ic'],x['ic'])].sum()<0:s=-s
  f=s/np.sqrt(y['mass'][:,None]*x['mass'][None,:])
  val=f[np.ix_(y['ic'],x['ic'])]
  projected=np.outer(y['ratio'],x['ratio'])*s[np.ix_(y['ic'],x['ic'])]
  core=projected.ravel()/np.linalg.norm(projected)
  return val,np.linalg.norm(mv(core)-core),np.linalg.norm(projected)**2,f
 if eigen(0)<=0:return None
 sq=brentq(eigen,0,nu,xtol=2e-15,rtol=4e-15)
 val,err,pc,f=eigen(sq,True)
 assert err<2e-10
 out=dict(order=p,half=L,px_odd=bool(px),py_odd=bool(py),sep=sep,group_rank=rank,gamma=math.sqrt(sq),gamma_sq=sq,beta=math.sqrt(sq+B**2),neff=math.sqrt(sq+B**2)/K,relative_equation_residual=err,core_fraction=pc,refined=refine)
 if not sep:
  w=x['w'];a=x['grid'][x['ic']];assert not py
  if px:val=np.column_stack((np.zeros(len(val)),val));a=np.r_[0,a]
  val=np.vstack((val[:0:-1],val));val=np.column_stack(((-1 if px else 1)*val[:,:0:-1],val))/2
  out['axis']=np.r_[-a[:0:-1],a]
  if not px:
   w=w.copy();w[0]*=2;out['weight']=np.r_[w[:0:-1],w]
  out['field']=val
 return out
@lru_cache(maxsize=None)
def quad(n):
 x,w=np.polynomial.legendre.leggauss(n);return (x+1)/2,w/2
class Core:
 def __init__(self,p=12,L=96.,refine=False,width=7.,nu=NU):
  self.meta=[];self.nu=nu;self.width=width
  for px in (False,True):
   state=solve(p,px,False,L=L,refine=refine,width=width,nu=nu)
   assert state is not None
   f=state.pop('field');x=state.pop('axis')
   if not px:
    self.w=state.pop('weight');self.x=x;self.f0=f
   else:self.fx=f;assert np.max(abs(self.x-x))<1e-10
   self.meta.append(state)
  self.fy=self.fx.T.copy();self.w2=np.outer(self.w,self.w)
  self.f=np.stack([self.f0,self.fx,self.fy])
  assert np.max(abs(self.f0-self.f0.T))<2e-11
  for z,j in enumerate([0,1,1]):assert abs(np.sum(self.f[z]**2*self.w2)-self.meta[j]['core_fraction'])<2e-10
 def evaluate(self,dx,dy,n=64):
  r=math.hypot(dx,dy);a=dx/r;b=dy/r
  assert r>self.width*math.sqrt(2)
  ans=[]
  for i,rec in enumerate(self.meta):
   g=rec['gamma'];beta=rec['beta'];u,w=quad(n)
   # Sommerfeld/K0 with the real integration axis chosen along the separation vector.
   # Exponential scaling uses the extremal projected core support to prevent overflow.
   safe=r-self.width*(abs(a)+abs(b));tmax=math.acosh(1+45/(g*safe))
   t=u*tmax;z=-g*np.cosh(t);v=1j*g*np.sinh(t)
   # Split the (d/2) factor along projected nonnegative supports instead of multiplying huge exponentials.
   c=self.width/2
   X=np.exp((z*a-v*b)[:,None]*self.x+z[:,None]*(abs(a)*c+safe/4))
   Y=np.exp((z*b+v*a)[:,None]*self.x+z[:,None]*(abs(b)*c+safe/4))
   P=[]
   for j in ([0] if i==0 else [1,2]):P.append(np.sum((Y@(self.f[j]*self.w2))*X,axis=1))
   mult=self.nu**2/(4*math.pi*beta)*tmax
   if not i:ans.append(mult*(w@(P[0]*P[0]).real))
   else:
    for j,k in [(0,0),(0,1),(1,1)]:ans.append(-mult*(w@(P[j]*P[k]).real))
  return np.array(ans)
 def check_bessel(self,dx,dy):
  X,Y=np.meshgrid(self.x,self.x);a=X.ravel();b=Y.ravel()
  f=(self.f*self.w2[None,:,:]).reshape(3,-1)
  ans=np.zeros(4)
  for j,k in enumerate([0,1]):
   g=self.meta[k]['gamma']; beta=self.meta[k]['beta']
   for ib in range(0,len(a),180):
    row=slice(ib,ib+180)
    r=np.hypot(dx+a[row,None]-a,dy+b[row,None]-b)
    mat=k0(g*r)*self.nu**2/(4*np.pi*beta)
    if not k:ans[0]+=f[0,row]@(mat@f[0])
    else:
     sub=f[1:,row]@mat@f[1:].T;ans[1:]+=sub[[0,0,1],[0,1,1]]
  return ans
def direct(p,sep,L=72.,refine=False):
 rows=[];vals=[]
 for m,(px,rank) in enumerate(((0,0),(1,0),(0,1))):
  a,b=[solve(p,px,py,L,sep,rank,refine) for py in (0,1)]
  if a is None or b is None:vals.append(None);continue
  # Compute beta splitting in gamma^2 coordinates before subtracting the cladding offset.
  delta=(a['gamma_sq']-b['gamma_sq'])/(2*(a['beta']+b['beta']))
  vals.append(delta);rows.extend([a,b])
 return vals,rows
def run_trial():
 out=[]
 for p,L,fine in [(8,64.,False),(10,96.,False),(12,96.,False),(12,96.,True),(16,96.,True),(18,120.,True)]:
  c=Core(p,L,fine);print(c.meta,flush=True)
  for dx,dy in [(0,10),(0,15),(0,20),(0,27),(0,50),(-4.365145608652,50),(0,100),(0,200),(10.252383365273,-50),(10.,10.)]:
   k=c.evaluate(dx,dy)
   t=c.evaluate(dx,dy,n=96); print('integration',p,L,dx,dy,k,t,k-t,flush=True);tol=max(abs(t))*1e-13 if dx==0 or dy==0 else 1e-30;assert np.allclose(k,t,rtol=1e-8,atol=tol)
   if p==10 and dy in (15,50,-50):
    z=c.check_bessel(dx,dy)
    print('K0 validation',dx,dy,z,k,flush=True)
    assert np.allclose(z,k,rtol=5e-9,atol=1e-17)
   out.append(dict(order=p,L=L,refined=fine,dx=dx,dy=dy,neff0=c.meta[0]['neff'],neff1=c.meta[1]['neff'],gamma0=c.meta[0]['gamma'],gamma1=c.meta[1]['gamma'],k0=k[0],kxx=k[1],kxy=k[2],kyy=k[3]))
  table('trial.csv',out)
  if p==16:np.savez_compressed('modes.npz',x=c.x,w=c.w,fields=c.f,neff=[a['neff'] for a in c.meta])
 save('check.json',dict(status='numerical_tests_passed',rows=len(out)))
def enqueue():
 j=dict(id='sem_cmt_2',lane='num',cmd=['python','../spectral.py','trial'],cwd=D.name+'/spectral_trial2',expects=['trial.csv','modes.npz','check.json'],priority=1.5,threads=1,ram=210,timeout=3600)
 (R/j['cwd']).mkdir(exist_ok=True)
 atomic(D/'spectral2.queue.jsonl',lambda f:f.write_text(json.dumps(j)+'\n'))
if __name__=='__main__':
 if len(sys.argv)>1:run_trial()
 else:enqueue()


