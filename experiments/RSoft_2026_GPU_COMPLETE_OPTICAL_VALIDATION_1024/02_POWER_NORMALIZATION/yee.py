"""Dispersive Yee sampling as a measurement model. No empirical fit to a desired transmission.
For a phasor exp(+i beta z), w is the normalized complex linearly interpolated field.
H at the electric time is represented by the mean over the two neighboring half-time steps.
Time staggering, longitudinal staggering and transverse aperture effects are distinct."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from poynting import *
from scipy.optimize import brentq
def theta(h,dt,n,angle=0.):
 c=np.cos(np.deg2rad(angle));s=np.sin(np.deg2rad(angle));k=n*h/dt*np.sin(np.pi*dt/1.31)
 if abs(c)<1e-10 or abs(s)<1e-10:return 2*np.arcsin(k)
 return brentq(lambda q:np.sin(c*q/2)**2+np.sin(s*q/2)**2-k**2,0,np.pi/max(abs(c),abs(s)))
def w(ph,t):
 r=np.asarray(ph)%1.
 return (1.-r)*np.exp(-1j*r*t)+r*np.exp(1j*(1-r)*t)
def temporal(dt):return np.cos(np.pi*dt/1.31)
def timestep(d):
 l=(d/'log.txt').read_text(errors='replace')
 s=re.search(r'Auto Time Step = ([\d.eE+\-]+)',l)
 return float(s[1]) if s else float(re.search(r'(?m)^fdtd_time_step = ([\d.eE+\-]+)',(d/'design.ind').read_text())[1])
@lru_cache(maxsize=8)
def neffs(width):
 d=R/'04_INTERLAYER_COUPLING/fem'/('ref_7m' if width==7 else 'single4_1')
 assert load(d/'task.json')['rc']==0
 a=np.loadtxt(d/'out.nef')[:,1]
 return a[a>1.5]
def axial(B,V,h,dt,offset,sgn,width=7):
 N=B.n;obs=B.both.copy()
 ne=neffs(width)
 assert len(ne)==N
 t=sgn*theta(h,dt,ne)
 e=w(offset,t);m=temporal(dt)*w(offset-.5,t)
 coeff=np.column_stack([e,e,m,m])
 obs[:N]*=coeff[:,:,None]
 obs[N:]*=coeff.conj()[:,:,None]
 return estimate(B,V,obs),e,m
def estimate(B,V,obs):
 # The original scalar form is evaluated in the observed basis. Power is evaluated back in the physical basis.
 n=B.n;vw=V.reshape(1,4,-1);w0=B.w
 gram=g.form(obs,obs,w0);rhs=g.form(obs,vw,w0).ravel()
 c=np.linalg.solve(gram,rhs)
 F=c[:n];Rr=c[n:];fp=B.U@F;bp=B.M@Rr
 q=B.L@np.linalg.solve(B.fwd[:2,:2],B.fwd[:2]@F)
 b=B.H@np.linalg.solve(B.hh[:2,:2],B.hh[:2]@Rr)
 # Second, positive-definite fit, weighting H_t by the known background admittance.
 wt=(np.sqrt(w0)*np.array([1,1,1/1.5,1/1.5])[:,None]).ravel()
 A=obs.reshape(len(obs),-1)*wt[None,:];Y=V.ravel()*wt
 sub=np.linalg.solve(A.conj()@A.T,A.conj()@Y)
 f2=B.U@sub[:n];b2=B.M@sub[n:]
 lsf=B.L@np.linalg.solve(B.fwd[:2,:2],B.fwd[:2]@sub[:n])
 lsr=B.H@np.linalg.solve(B.hh[:2,:2],B.hh[:2]@sub[n:])
 r=vw-(c@obs.reshape(len(c),-1)).reshape(1,4,-1)
 r2=Y-sub@A
 return dict(fwd=norm(fp)**2,bwd=norm(bp)**2,fund=norm(q)**2,bfund=norm(b)**2,fwd_ls=norm(f2)**2,bwd_ls=norm(b2)**2,fund_ls=norm(lsf)**2,bfund_ls=norm(lsr)**2,observable_cond=np.linalg.cond(gram),coeff=ri(c),forward=ri(fp),backward=ri(bp),fundamental=ri(q),bfundamental=ri(b),weighted_residual=norm(r2)/max(norm(Y),1e-30),unaccounted_flux=g.form(r,r,w0).item().real,orthogonality_remainder=norm(g.form(obs,r,w0)))
def case(k,d,j):
 m=load(d/'meta.json');h=m['h'];sg=m['dir'];ph=0 if sg==1 else 180
 data=load(P/'control_fields'/(k+'.json'))
 position=data['summary']['position_pass']
 dt=timestep(d);planes=[];Z=m['main']
 for row in data['fields']:
  name=row['label']
  z=Z[0] if name=='in' else Z[1] if name=='out' else (0. if name=='c0' else Z[1]+h*int(name[1])/8)
  u=(z-m['domain_z'][0])/h
  x,y,V,par=tangent(d,m['monitors'][name+'_dft'],ph,m['half'],m['pol'])
  model=cached(tuple(x),tuple(y),m['width'])
  res,e,mh=axial(model,V,h,dt,u,sg,m['width'])
  v=m['mode'] if m['ported']=='FILE' else m['pol']
  pred=mh[v]/e[v]
  ratio0=row['eh_effective_ratio']
  entry=dict(id=k,plane=name,z=z,phase_cell=u%1.,h=h,dt=dt,tau=temporal(dt),geometry_position_ok=position,forward_fit_uncorrected=row['positive'],backward_fit_uncorrected=row['negative'],uncorrectedR=db(ratio(row['negative'],row['positive'])),deembeddedR=db(ratio(res['bwd'],res['fwd'])),least_squares_R=db(ratio(res['bwd_ls'],res['fwd_ls'])),native_flux=row['raw_flux'],native_to_dft=row['native_to_dft'],eh_ratio_observed=ratio0,eh_ratio_predicted=abs(pred),relative_amplitude_error=ratio0/abs(pred)-1,phase_observed=row['eh_phase_deg'],phase_predicted=np.angle(pred,deg=True),phase_error_deg=(row['eh_phase_deg']-np.angle(pred,deg=True)+180)%360-180,scalar_flux_factor=(e[v].conj()*mh[v]).real,**res)
  planes.append(entry)
 r={q['plane']:q for q in planes};a,b=r['in'],r['out']
 measure=lambda q:10*np.ptp(np.log10([w[q]for w in planes])) if min(w[q]for w in planes)>0 else None
 s=dict(id=k,global_explicit=m.get('global_explicit',False),position_pass=position,h=h,pol=m['pol'],width=m['width'],mode=m['mode'],dir=sg,n_ports=len(planes),max_eh_ratio_error=max(abs(q['relative_amplitude_error']) for q in planes),max_eh_phase_error=max(abs(q['phase_error_deg']) for q in planes),raw_forward_span_db=measure('forward_fit_uncorrected'),corrected_span_db=measure('fwd'),LS_span_db=measure('fwd_ls'),raw_R_input=a['uncorrectedR'],corrected_R_input=a['deembeddedR'],LS_R_input=a['least_squares_R'],IL_guide=il(b['fwd'],a['fwd']),IL_fund=il(b['fund'],a['fund']),IL_guide_LS=il(b['fwd_ls'],a['fwd_ls']),input_odd_fraction=1-a['fund']/a['fwd'] if a['fwd']>1.e-18 else None,scale_variation_db=measure('native_to_dft'),absolute_admission=False)
 return s,planes
def run():
 folder=P/'yee_fits';folder.mkdir(exist_ok=True);summary=[];planes=[]
 for k,d,j in jobs('pnx_%'):
  f=P/'control_fields'/(k+'.json')
  if not f.exists():continue
  p=folder/(k+'.json')
  if not p.is_file() or p.stat().st_mtime_ns<max(f.stat().st_mtime_ns,Path(__file__).stat().st_mtime_ns):save(p,case(k,d,j))
  s,r=load(p);summary.append(s);planes+=r
 table(P/'yee_summary.csv',summary);table(P/'yee_fields.csv',planes)
 print('Yee reconstruction',len(summary),len(planes))
if __name__=='__main__':run()

