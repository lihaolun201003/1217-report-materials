"""Weak-guidance sensitivity only. Exact constant-coupler solution, not a full device assertion."""
from sem_probes import *
from scipy.interpolate import PchipInterpolator
angles=[0.,7.5,15.,22.5,30.,37.5,45.,60.,75.,90.]
targets=[-30,-40,-50,-60]
fractions=[0.,1e-5,1e-4,1e-3,.0035,.01,.03,.1,1.]
def summarize():
 # Physical reflection in y flips a local Y-odd eigenfunction. The raw global-parity signs are preserved.
 table_in=read(D/'sem_direct/direct_summary.csv')
 for r in table_in:
  if r['direct_signed_k']:
   raw=float(r['direct_signed_k']);v=raw*(-1. if r['mode']=='Y' else 1.)
   r.update(global_even_minus_odd_over_2=raw,local_signed_k=v,local_sign_matched=v*float(r['model_k'])>0)
   agree=r['local_sign_matched'] and abs(float(r['db_change']))<=1 and r['direct_numerically_resolved']=='True'
   r['local_metric_status']='CONVERGED' if agree else 'UNCONVERGED' if r['direct_numerically_resolved']=='True' else 'UNRESOLVED'
   r['phase_convention']='odd Y changes sign on reflection' if r['mode']=='Y' else 'even under y-reflection'
  else:r['local_metric_status']='UNRESOLVED'
 table('direct_local_basis.csv',table_in)
def sv(k):return np.linalg.eigvalsh([[k[1],k[2]],[k[2],k[3]]])
def wave(k,L):
 lam,U=np.linalg.eigh([[k[1],k[2]],[k[2],k[3]]])
 y=np.zeros((3,3));y[0,0]=math.sin(k[0]*L);y[1:,1:]=(U*np.sin(lam*L))@U.T
 return y
def group(k,L):
 M=wave(k,L)
 v=np.sum(M*M,axis=0)
 singular=np.sin(sv(k)*L)**2
 return *v,float(max(singular)),float(min(singular)),M
def kernel(c,d,phi,n=64):
 a=math.radians(phi)
 x=d*math.cos(a);y=d*math.sin(a)
 k=c.evaluate(x,y,n=n)
 if abs(x)<1e-11 or abs(y)<1e-11:k[2]=0.
 return k
def grids(c):
 rows=[];mixed=[];summary=[];phases=[];matrix=[];controls=[];actual=[]
 for d in spacings:
  for a in angles:
   k=kernel(c,d,a);q=kernel(c,d,a,n=96);u=sv(k);svmax=max(abs(u))
   controls.append(dict(d=d,a=a,k0=k[0],kXX=k[1],kXY=k[2],kYY=k[3],max_k_odd=svmax,
     rel_k_quadrature=np.max(abs(q-k))/svmax,weak_design=bool(d>=25),phase_match='identical cores, same beta',eligible_board_spacing=d>=50))
   if d==10 and a==45:continue # near-touching corners, outside the stable weak model
   for mm in lengths:
    z=1000.*mm
    f,x,y,o,omin,M=group(k,z)
    base=dict(distance_um=d,length_mm=mm,orientation_xy_deg=a,weak_model_region=d>=25,legal_distance=d>=50,evidence='ideal scalar weak guidance; no polarization splitting or bends')
    rows.append(dict(**base,fundamental=db(f),X_odd=db(x),Y_odd=db(y),optimal_odd=db(o),minimum_odd=db(omin),fund_linear=f,x_linear=x,y_linear=y,odd_max_linear=o))
    if a in [0.,22.5,45.,90.]:
     for p in fractions:
      # Unknown relative phase between orthogonal fundamental and higher subspaces
      # does not affect their sum in the isolated phase-matched block model.
      mixed.append(dict(distance_um=d,length_mm=mm,orientation_xy_deg=a,odd_fraction=p,conditional_worst_db=db((1.-p)*f+p*o),X_mix_db=db((1.-p)*f+p*x),Y_mix_db=db((1.-p)*f+p*y),conditional_best_db=db((1.-p)*f+p*omin),weak_region=d>=25))
    if d in [25,35,50,60,80] and mm in [1,10,50,100] and a in [0,22.5,45,90]:
     for phi in range(0,360,15):
      v=np.array([math.sqrt(.99),math.sqrt(.005),math.sqrt(.005)*np.exp(1j*math.radians(phi))])
      r=M@v;t=abs(r)**2
      phases.append(dict(distance_um=d,length_mm=mm,orientation_xy_deg=a,phase_Y_minus_X_deg=phi,odd_fraction=.01,total_db=db(sum(t)),X_db=db(t[1]),Y_db=db(t[2])))
 table('initial_sweep.csv',rows);table('mixed.csv',mixed);table('phase_xy.csv',phases);table('kernels.csv',controls)
 for a in read(BO/'states28/incident.csv'):
  if a['priority_pair']!='True' or a['sense']!='co':continue
  dx,dy,L=[float(a[q]) for q in ('dx_um','dy_um','length_um')]
  k=c.evaluate(dx,dy)
  xx=np.asarray(json.loads(a['f']));r=xx[:,0]+1j*xx[:,1];w=1j*wave(k,L)@r
  p=abs(r)**2
  phase=np.exp(1j*np.array([c.meta[0]['beta'],c.meta[1]['beta'],c.meta[1]['beta']])*L)
  w=w*phase
  actual.append(dict(board=a['board'],source=a['source'],receiver=a['receiver'],event=a['event'],input_model=a['level'],x_um=dx,y_um=dy,L_mm=L/1e3,odd_fraction=p[1:].sum()/sum(p),input=a['f'],output=json.dumps(np.column_stack((w.real,w.imag)).tolist()),guided_db=db(np.vdot(w,w).real),fund_db=db(abs(w[0])**2),counterfactual_pure_db=db(math.sin(k[0]*L)**2),interpretation='local co-directional event before receiver suffix; source normalization retained'))
 table('actual_local.csv',actual)
 tol=max(r['rel_k_quadrature']for r in controls)
 print('initial',len(rows),len(mixed),len(actual),'peak norm discrepancy',tol,flush=True)
 return tol
def thresholds(c):
 # Use all lengths up to L. Compute exact maximum for each pure two-mode block.
 # For a mixture, sum of separate maxima is conservative only within this model.
 # Locate largest root by monotone bisection on the decreasing weak-coupling tail.
 # Azimuth sweep covers a C4v octant. No claim outside these sampled orientations.
 az=np.arange(0,45.01,2.5)
 ds=np.r_[np.arange(10,30,.5),np.arange(30,100.01,.25)]
 raw=[];maxs=[]
 for d in ds:
  ev=np.stack([kernel(c,d,a) for a in az])
  pref=np.abs(ev[:,0]);odd=np.array([max(abs(sv(k)))for k in ev])
  raw.append(dict(d=d,max_k0=max(pref),k0_angle=az[np.argmax(pref)],min_k0=min(pref),max_kodd=max(odd),odd_angle=az[np.argmax(odd)],min_kodd=min(odd)))
  maxs.append([max(pref),max(odd)])
 table('radial_envelope.csv',raw)
 maxs=np.array(maxs)
 assert np.all(np.diff(maxs[ds>=15],axis=0)<0)
 interp=PchipInterpolator(ds,np.log(maxs),axis=0)
 checks=[]
 for d in (15.119,22.913,34.62,40.56,47.0625,50.123,59.57,71.82,86.31):
  tests=[kernel(c,d,t,n=96) for t in np.arange(0,45.001,1.25)]
  v=[max(abs(q[0]) for q in tests),max(max(abs(sv(q))) for q in tests)]
  err=20*np.log10(v/np.exp(interp(d)))
  checks.append(dict(d=d,delta_F_db=err[0],delta_odd_db=err[1]))
 table('holdout.csv',checks)
 ans=[]
 for end in lengths+[108.75]:
  for p in fractions:
   def risk(d):
    k=np.exp(interp(d))
    pf,po=np.sin(np.minimum(np.pi*.5,k*end*1e3))**2
    return pf*(1-p)+po*p
   loss=db(risk(50.))
   for target in targets:
    th=10**(.1*target)
    if risk(10)<=th:gap=10.;tag='left-censored'
    elif risk(100)>th:gap=None;tag='above sampled range'
    else:gap=brentq(lambda u:risk(u)-th,10.,100.);tag='root'
    ans.append(dict(max_length_mm=end,odd_fraction=p,target_dB=target,spacing_model_um=gap,scenario_50um_db=loss,passes_50um=loss<=target,classification=tag,weak_model_screen_ge25um=gap is not None and gap>=25,board_rule_min_um=50,model='sampled worst orientation, separate sin² envelopes, zero detuning',absolute_design_approved=False))
 table('thresholds.csv',ans)
 save('methods.json',dict(source=sha(D/'spectral.py'),mode=c.meta,angles=az.tolist(),distance_count=len(ds),lengths=lengths,fractions=fractions,extrapolation=False))
def main():
 summarize();c=Core(16,96.,True)
 tol=grids(c)
 thresholds(c)
 print('complete',tol)
def submit():
 d=D/'sem_scan';d.mkdir(exist_ok=True)
 job=dict(id='sem_sweep',lane='num',cmd=['python','../sweep.py','run'],cwd=d.relative_to(R).as_posix(),expects=['initial_sweep.csv','thresholds.csv','mixed.csv','kernels.csv','methods.json','actual_local.csv'],priority=3,ram=260,threads=1,deps=['sem_probe_direct','sem_probe_board'],timeout=3000)
 atomic(D/'sweep.queue.jsonl',lambda f:f.write_text(json.dumps(job)+'\n'))
if __name__=='__main__':
 if len(sys.argv)>1:main()
 else:submit()

