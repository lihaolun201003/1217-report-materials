from skew import *
J=np.diag([1.,1.,-1.])
def compare(a,b):
 x=op(a);y=op(b)
 return abs(20*math.log10(x/y)) if x and y else None
def ensure():
 p=DIR/'pilot2'
 assert load(p/'task.json')['state']=='COMPLETED'
 assert max(float(a['relative_error'])for a in read(p/'parallel_limit.csv'))<1e-8
 assert max(float(a['error'])for a in read(p/'fourier_convergence.csv'))<1e-10
def survey(out,C,T):
 sums=[];checks=[];phase=[];mix=[];infs=[]
 for d in spacings:
  # Include every original spacing and dwell at 50, 40, 60 and a short-gap positive control.
  longer=(lengths+[5.75]) if d in [15,25,35,40,45,50,55,60,65,75,100]else [1,10,100]
  angular=angles+[15,20,30,45,60,75,90] if d in [25,40,50,60,100]else [0,.01,.1,.5,1,2,5]
  for ang in sorted(angular):
   if ang>0:
    V,ll=C.infinite(d,ang);S,other=T.infinite(d,ang)
    err=op(S-V);errscale=op(V)
    rev,logs=C.infinite(d,ang,True);r2,alt=T.infinite(d,ang,True)
    rw=op(rev);q=op(r2-rev)
    infs.append(dict(d=d,angle_deg=ang,max_dB=dba(errscale**2),full_transpose_after_Y=op(V-J@V.T@J),
      odd_db=dba(op(V[:,1:])**2),X_db=dba(pwr(V[:,1]).sum()),Y_db=dba(pwr(V[:,2]).sum()),F_db=dba(pwr(V[:,0]).sum()),
      amplitude_error=err,mesh_change=compare(V,S),log10_co_maxelement_power_db=float(np.nanmax(ll)),
      counter_logarithmic_asymptotic_largest_element_db=float(np.nanmax(logs)),counter_power_db=dba(rw**2)if rw>1e-140 else None,
      counter_amplitude_error=q if rw>1e-140 else None,counter_mesh_change=compare(rev,r2) if rw>1e-140 else None,
      counter_status='UNRESOLVED',scope='infinite skew scalar first Born, log values show exponential order only, no extrapolation to bent devices',matrix=pack(V)))
   for l in sorted(longer):
    L=1000*l
    M,meth,bd,n=C.finite(d,ang,L)
    row=summarize(d,L,ang,M,meth,bd,n)
    # Upper scale reflects only numerical cancellation in this integration.
    # Independent order and period change reported separately; no board upper bound.
    U,m2,b2,n2=T.finite(d,ang,L,density=1.6)
    abs_err=op(M-U);ratio=compare(M,U)
    face=J@M.T@J
    s=op(M);u0=op(U)
    symmetry=op(M-face)/s if s else None
    coarse=op(M[:,1:]);fine=op(U[:,1:])
    delta_odd=compare(M[:,1:],U[:,1:])
    is_weak=bool(d>=25 and max(s,u0)<.03)
    ok=bool(is_weak and min(s,u0)>1e-12 and abs_err<.01*min(s,u0) and ratio is not None and ratio<.05 and delta_odd is not None and delta_odd<.05)
    reason='first-order window model; ends, bends and nonorthogonality not resolved'
    row.update(p20_denser_error=abs_err,operator_delta_db=ratio,odd_delta_db=delta_odd,window_frame_relative=symmetry,
      status='PARTIALLY_VALIDATED' if ok else 'UNRESOLVED' if min(s,u0)<=1e-12 else 'UNCONVERGED',scope_diagnostic=reason,
      screened_odd_db=row['optimal_odd_db'] if ok else None,screened_one_percent_db=row['odd_power_1pct_incoherent_db'] if ok else None)
    sums.append(row)
    if ang==0 or d==50:
     guard=dict(d_um=d,L_mm=l,yaw_deg=ang,n16=n,n20=n2,method=meth,op_p16=s,op_p20=u0,absolute_amplitude_difference=abs_err,status=row['status'])
     if ang==0:
      ks=C.c.evaluate(0,d)
      exact=np.max(abs(np.sin(np.array([ks[1],ks[3]])*L)))
      guard.update(parallel_sine_odd_db=db(exact**2),parallel_born_odd_db=db(coarse**2),born_minus_unitary_db=db((coarse/exact)**2)if exact else None)
     else:guard.update(infinite_op=op(V),finite_vs_infinite=op(M-V),finite_bound=bd)
     checks.append(guard)
    if d in [40,50,60] and l in [1,5.75,10,50,100] and ang in (0,.03,.1,.3,1,3,5):
     for angle in [0,45,90]:
      xodd=np.array([0,math.cos(math.radians(angle)),math.sin(math.radians(angle))])
      for p in [.0001,.0035,.01,.1]:
       F=M[:,0]*math.sqrt(1-p);W=M@xodd*math.sqrt(p)
       u=np.vdot(F,W);base=np.vdot(F,F).real+np.vdot(W,W).real
       obs=dict(d_um=d,length_mm=l,angle_deg=ang,odd_XY_angle=angle,fraction=p,incoherent_db=dba(base),
         guided_lower_scenario_db=dba(base-2*abs(u)),guided_upper_scenario_db=dba(base+2*abs(u)),interference_range_db=db((base+2*abs(u))/(base-2*abs(u))) if base>2*abs(u) else None,
         phase_for_max_deg=-np.degrees(np.angle(u)) if abs(u)>1.e-10*base else None,screen=row['status'])
       mix.append(obs)
       if p==.01 and d==50 and angle==90:
        for di in range(0,360,15):
         received=F+np.exp(1j*np.radians(di))*W
         phase.append(dict(**obs,phase_Y_minus_F_deg=di,received_modes_db=dba(pwr(received).sum()),received_F_db=dba(pwr(received[0])),received_Y_db=dba(pwr(received[2]))))
  print('finished',d,len(sums),flush=True)
  if d in [25,50,100]:save_tbl(out,'checkpoint_'+str(d),sums)
 save_tbl(out,'summary',sums);save_tbl(out,'parallel_check',checks);save_tbl(out,'phase_trace',phase);save_tbl(out,'phase_envelopes',mix);save_tbl(out,'infinite',infs)
def launch():
 ensure();tag='survey';folder=DIR/tag;folder.mkdir(exist_ok=True,parents=True)
 j=dict(id='skew_'+tag,lane='num',cmd=['python','../../skew_survey.py','run'],cwd=folder.relative_to(R).as_posix(),
        expects=['summary.csv','parallel_check.csv','phase_trace.csv','phase_envelopes.csv','infinite.csv','receipt.json'],
        priority=4.62,threads=1,ram=440,timeout=16000,deps=['skew_pilot2'],group='skew',limit=1)
 atomic(D/'skew_survey.queue.jsonl',lambda f:f.write_text(json.dumps(j)+'\n'))
if __name__=='__main__':
 if sys.argv[1]=='plan':launch()
 else:
  ensure();w=Path.cwd();C=Transfer(Core(16,96,refine=True));T=Transfer(Core(20,128,refine=True))
  survey(w,C,T)
  save(w/'receipt.json',dict(spectral=sha(D/'spectral.py'),skew=sha(D/'skew.py'),run=sha(Path(__file__)),test_1=C.c.meta,test_2=T.c.meta))
