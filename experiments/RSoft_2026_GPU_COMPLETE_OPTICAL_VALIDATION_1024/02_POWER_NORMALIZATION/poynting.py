"""Common metric for finite rectangular ports. Global field vectors; local axes x'=(cos phi,0,-sin phi)."""
from pathlib import Path
from functools import lru_cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from numpy.linalg import norm
G=H/'RSoft_OPTICAL_VALIDATION_PHASE5/G_fullwave_power_normalization';sys.path.insert(0,str(G))
import reduce_g as g
P=Path(__file__).resolve().parent
def twindows(d,stop,periods=8):
 t,Y,mask=g.scalar_series(d)
 assert np.all(np.diff(t)>0) and abs(t[-1]-stop)<.5 and np.all(np.isfinite(t))
 assert all(np.all(np.isfinite(a)) for a in Y.values())
 q=[]
 for i in range(3):q.append({id:g.window(t,v,t[-1]-i*periods*1.31,1.31,count=periods) for id,v in Y.items()})
 return t,q
@lru_cache(maxsize=10)
def ref(width=7,use='reference'):
 if width==7 and use=='reference':return g.vectors()
 n=6 if width==7 else 2
 d=R/'04_INTERLAYER_COUPLING/fem'/('ref_7m' if width==7 else 'single4_1' if use=='reference' else 'single4_3')
 t=load(d/'task.json')
 assert t['state']=='COMPLETED' and t['rc']==0
 assert sum(np.loadtxt(d/'out.nef')[:,1]>1.5)==n
 fields=[];hashes={}
 for i in range(n):
  files=[d/f'out_{q}.m{i:02d}'for q in ('ex','ey','hx','hy')]
  for p in files:
   assert sha(p)==t['outputs'][p.name];hashes[p.name]=sha(p)
  data=[g.field(p) for p in files];x,y=data[0][:2]
  f=np.stack([a[2] for a in data])
  assert all(np.array_equal(q[0],x) and np.array_equal(q[1],y) for q in data)
  fields.append(f)
 mat=np.stack(fields).reshape(n,4,-1);Gm=g.form(mat,mat,g.weights(x,y))
 assert np.min(np.linalg.eigvalsh(Gm))>0.
 mat/=np.sqrt(Gm.diagonal().real)[:,None,None]
 return [RegularGridInterpolator((y,x),f.reshape(4,len(y),len(x)).transpose(1,2,0)) for f in mat],hashes
def tangent(d,idx,phi,half,pol):
 x,y,f,head=g.port(d,idx)
 if half:
  g.PARITY_Y=np.array([-1,1,-1,1,-1,1])*(1 if pol==1 else -1)
  y,f,der=g.signs(y,f)
 else:der='full'
 assert f.shape==(6,len(y),len(x)) and np.isfinite(f).all()
 a=math.radians(phi)
 c,s=math.cos(a),math.sin(a)
 v=np.stack((c*f[0]-s*f[2],f[1],c*f[3]-s*f[5],f[4]))
 return x,y,v,der
def ratio(a,b):
 return float(a/b) if b>1e-25 else None
def il(a,b):
 k=ratio(a,b)
 return -db(k) if k and k>0 else None
def ri(z):return np.column_stack((z.real,z.imag)).tolist()
def unpack(v):
 q=np.asarray(v);return q[:,0]+1j*q[:,1]
class Basis:
 def __init__(self,x,y,width=7,kind='reference'):
  self.x=x;self.y=y
  r,_=ref(width,kind)
  self.n=len(r)
  self.w,self.fwd,self.eig,self.orth,self.both=g.tapered_basis(r,x,y)
  self.gram=g.form(self.both,self.both,self.w)
  self.hh=self.gram[self.n:,self.n:]
  self.graminv=np.linalg.inv(self.gram)
  self.U=np.linalg.cholesky(self.fwd).conj().T
  self.M=np.linalg.cholesky(-self.hh).conj().T
  self.L=np.linalg.cholesky(self.fwd[:2,:2]).conj().T
  self.H=np.linalg.cholesky(-self.hh[:2,:2]).conj().T
  assert np.min(np.linalg.eigvalsh(-self.hh))>0.
 def calculate(self,v):
  x,y=self.x,self.y;n=self.n;w=self.w;b=self.both;gram=self.gram
  fl=g.flux(v);flux=g.integrate(fl,x,y)
  m=v.reshape(1,4,-1)
  field=g.form(m,m,w).item().real
  assert abs(flux-field)<max(1e-10,1e-8*abs(flux))
  wd=g.form(b,m,w).ravel();amp=self.graminv@wd
  f,r=amp[:n],amp[n:];c=self.U@f;q=self.M@r
  forward=float(np.vdot(c,c).real);backward=float(np.vdot(q,q).real)
  v0=self.L@np.linalg.solve(self.fwd[:2,:2],self.fwd[:2]@f)
  w0=self.H@np.linalg.solve(self.hh[:2,:2],self.hh[:2]@r)
  fund=norm(v0)**2;revfund=norm(w0)**2
  # Independent projection, separable E/H reciprocity overlaps over the same finite aperture.
  E=b[:n,:2];HH=b[:n,2:]
  ev=(m[0,0]*HH[:,1].conj()-m[0,1]*HH[:,0].conj())@w/2
  hv=(E[:,0].conj()*m[0,3]-E[:,1].conj()*m[0,2])@w/2
  assert norm(wd[:n]-(ev+hv)/2)<1e-10*max(norm(wd),1.)
  direct=np.linalg.solve(self.fwd,wd[:n]);orth=g.form(self.orth,m,w).ravel()
  projection=amp@b.reshape(len(amp),-1)
  V=(m.ravel()-projection).reshape(1,4,-1)
  residual=g.form(V,V,w).item().real
  fit=float((amp.conj()@gram@amp).real)
  defect=flux-residual-fit
  assert abs(defect)<1e-8*max(abs(flux),1.)
  integral=norm(ev)**2+norm(hv)**2
  report=dict(net=flux,simpson=g.simps(fl,x,y),positive=forward,negative=backward,positive_fund=fund,negative_fund=revfund,positive_odd=forward-fund,negative_odd=backward-revfund,flux_fit=fit,residual_flux=residual,projection_identity=defect,field_residual_L2=norm(V)/max(norm(m),1e-25),gram_min=self.eig.min(),gram_max=self.eig.max(),gram_cond=np.linalg.cond(gram),gram_cross=np.max(abs(gram[:n,n:])),direct_orthogonal_power=float(norm(orth)**2),dual_projection_power=float((direct.conj()@self.fwd@direct).real),finite_field_reconstruction_power=float(norm(f)**2),orth_vs_dual=abs(norm(orth)**2-(direct.conj()@self.fwd@direct).real),eh_effective_ratio=norm(hv)/max(norm(ev),1e-30),eh_phase_deg=np.angle(np.vdot(ev,hv),deg=True),n=n,nx=len(x),ny=len(y),xmin=x[0],xmax=x[-1],ymin=y[0],ymax=y[-1],amplitude=ri(amp),ortho_forward=ri(c),ortho_backward=ri(q),electric_gram=ri(ev),magnetic_gram=ri(hv))
  return report
@lru_cache(maxsize=12)
def cached(x,y,width=7,kind='reference'):return Basis(np.asarray(x),np.asarray(y),width,kind)
def field(d,idx,phi,half,pol,width=7,kind='reference'):
 x,y,v,definition=tangent(d,idx,phi,half,pol)
 basis=cached(tuple(x),tuple(y),width,kind)
 return dict(basis.calculate(v),symmetry=definition)

