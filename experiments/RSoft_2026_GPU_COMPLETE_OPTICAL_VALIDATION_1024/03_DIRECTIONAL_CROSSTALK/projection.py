"""Calibrated-axis and arbitrary-angle diagnostic models.
At an oblique port, the sampling operator is applied before rotating global fields to the local port.
Residuals in this angle extension are reported; this model alone never admits an absolute port."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'02_POWER_NORMALIZATION'))
from yee import *
D=Path(__file__).resolve().parent
@lru_cache(maxsize=1)
def axial_reference():
 fields=[]
 for i in range(6):
  fs=[g.field(g.q.MODES/f'out_{tag}.m{i:02d}') for tag in ('ex','ey','ez','hx','hy','hz')]
  x,y=fs[0][:2];Z=np.stack([f[2] for f in fs]);F=Z[[0,1,3,4]].reshape(1,4,-1)
  norm0=g.form(F,F,g.weights(x,y))[0,0].real
  fields.append(RegularGridInterpolator((y,x),Z.transpose(1,2,0)/math.sqrt(norm0)))
 return fields
def tilted(B,V,h,dt,phi,xyz,x0,z0):
 a=np.deg2rad(phi);c=np.cos(a);s=np.sin(a)
 x,y=np.meshgrid(B.x,B.y)
 pts=np.column_stack([y.ravel(),x.ravel()])
 H=np.array([f(pts).T for f in axial_reference()])
 assert norm(H[:,[0,1,3,4]]-B.both[:6])/norm(B.both[:6])<1e-9
 # Forward/backward hypotheses in the same local frame, time-reversed H changes sign.
 H=np.concatenate([H,H.conj()*np.array([1,1,1,-1,-1,-1])[None,:,None]],axis=0)
 X=(xyz[0]+c*x.ravel()-x0)/h
 Z=(xyz[2]-s*x.ravel()-z0)/h
 t=np.array([theta(h,dt,n,phi) for n in neffs(7)])
 t=np.r_[t,-t][:,None]
 # Yee cell locations for global Ex/Ey/Ez and Hx/Hy/Hz. Transverse envelope interpolation is not undone.
 w00=w(X,t*s)*w(Z,t*c)
 w10=w(X-.5,t*s)*w(Z,t*c)
 w01=w(X,t*s)*w(Z-.5,t*c)
 w11=w(X-.5,t*s)*w(Z-.5,t*c)
 ex,ey,ez,hx,hy,hz=H.transpose(1,0,2)
 e1=c*(c*ex+s*ez)*w10-s*(-s*ex+c*ez)*w01
 e2=ey*w00
 b1=temporal(dt)*(c*(c*hx+s*hz)*w01-s*(-s*hx+c*hz)*w10)
 b2=temporal(dt)*hy*w11
 return estimate(B,V,np.stack([e1,e2,b1,b2],axis=1))
def evaluate(d,p,m,dt):
 x,y,V,der=tangent(d,p['field'],p['phi'],m['half'],m['pol'])
 b=cached(tuple(x),tuple(y));orig=b.calculate(V)
 rad=np.deg2rad(p['phi']);x0,z0=m['domain']
 if abs(np.sin(2*rad))<1e-9:
  j=2 if abs(np.cos(rad))>.8 else 0
  s=np.cos(rad) if j==2 else np.sin(rad)
  u=(p['xyz'][j]-(z0 if j==2 else x0))/m['h']
  z,e,bm=axial(b,V,m['h'],dt,u,s)
  method='axial'
 else:
  z=tilted(b,V,m['h'],dt,p['phi'],p['xyz'],x0,z0)
  method='oblique_hypothesis'
 # Scalar alternative is diagnostic only. Preserve the complex measured coefficient vector.
 return dict(**z,model=method,raw_forward=orig['positive'],raw_backward=orig['negative'],raw_fund=orig['positive_fund'],net_dft=orig['net'],quad_dft=orig['simpson'],fit_gram=orig['gram_cond'],raw_residual_l2=orig['field_residual_L2'],symmetry=der,nx=len(x),ny=len(y))
def one(k,d,j):
 m=load(d/'meta.json');dt=timestep(d)
 t,q=twindows(d,m['ct']);a,b,c=q;ports=[];fields={}

 for p in m['probes']:
  fl=p['net']
  r=dict(id=k,pair_key=m['key'],series=m['series'],angle=m['angle'],grid=m['h'],source=m['src'],active=m['active'],pol=m['pol'],ct=m['ct'],dt=dt,pml=m['pml'],half=m['half'],precision=m['precision'],aperture=m['aperture'],**p,flux=a[fl],prev_flux=b[fl],early_flux=c[fl],flux_span=np.ptp([a[fl],b[fl],c[fl]]),behind_source=a[m['rear_id']],closed=a.get(m.get('closed')))
  if p['field'] is not None:
   v=evaluate(d,p,m,dt)
   r.update(v);fields[p['port'],p['ordinal']]=r
  ports.append(r)
 for r in ports:
  if r['field'] is None:continue
  i=fields[m['src'],r['ordinal']]
  pin=i['bwd'];den=i['bfund'];mode=unpack(i['bfundamental'])
  # output phase relative to the injected fundamental in the same global E_t reference
  dom=int(np.argmax(abs(mode)))
  z=unpack(r['fundamental'])[dom]/mode[dom] if abs(mode[dom])>1e-12 else np.nan+1j*np.nan
  valid=bool(pin>1e-12 and i['flux']<0 and den/pin>.98 and abs(i['behind_source']/i['flux'])<.1)
  r.update(pin_guided=pin,pin_fund=den,pin_flux=-i['flux'],input_fund_frac=ratio(den,pin),launch_verified=valid,
    S_co_pol_re=float(z.real) if np.isfinite(z) else None,S_co_pol_im=float(z.imag) if np.isfinite(z) else None,inj_pol_index=dom,
    guided_ratio=ratio(r['fwd'],pin),fund_ratio=ratio(r['fund'],pin),LS_guided=ratio(r['fwd_ls'],i['bwd_ls']),raw_guided=ratio(r['raw_forward'],i['raw_backward']),
    guided_db=db(ratio(r['fwd'],pin)),fund_db=db(ratio(r['fund'],pin)),LS_db=db(ratio(r['fwd_ls'],i['bwd_ls'])),LS_fund_db=db(ratio(r['fund_ls'],i['bwd_ls'])),raw_db=db(ratio(r['raw_forward'],i['raw_backward'])))
 return dict(id=k,meta=m,ports=ports,digest=j['outputs']['out.tmn'],design_sha=j['inputs']['design.ind'])


