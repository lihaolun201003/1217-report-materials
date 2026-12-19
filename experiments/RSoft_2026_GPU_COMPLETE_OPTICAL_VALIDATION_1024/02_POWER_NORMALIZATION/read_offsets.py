"""Test a preregistered Yee interpolation model by entrance/exit ratios, no fitted phase."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
HQ=Path(__file__).resolve().parent
def calc():
 rows=[]; groups=[]; status=[]
 for k,d,j in jobs('offset_%'):
  m=load(d/'meta.json')
  h,pol,half,zmin=m['grid'],m['pol'],m['half'],m['domain'][2][0]+m['shift']*m['grid']
  with (d/'out.tmn').open() as f:
   nums,mask,ci=[[int(i) for i in f.readline().split(':')[1].split()] for _ in range(3)]
   mat=np.loadtxt(f)
  t=mat[:,0];s=mat[:,1:]; assert np.isfinite(mat).all() and np.all(np.diff(t)>0) and np.ptp(mask)==0 and mask[0]==128 and len(ci)==27
  assert abs(m['stop']-t[-1])<.45
  def avg(i):
   a=t[-1]-(i+1)*8*1.31;b=a+8*1.31
   x=np.r_[a,t[(t>a)&(t<b)],b]
   return np.array([np.trapezoid(np.interp(x,t,q*abs(q)),x)/(b-a) for q in s.T])
  power=avg(0);prev=avg(1)
  assert min(power)>.01
  # Adjacent sample phasor product: E(z) and H(z) interpolated from staggered grids.
  # If one is at a node and the other halfway, amplitude ratio cos(beta*h/2).
  # At each quarter cell, the real flux weighting involves both complex factors.
  beta=2*np.pi*1.503743545/1.31
  dt=float(re.search(r'Auto Time Step = ([\d.]+)',(d/'log.txt').read_text())[1])
  byee=2/h*np.arcsin(1.503743545*h/dt*np.sin(math.pi*dt/1.31))
  def pred(u,beta=beta):
   def w(v):
    f=v-math.floor(v)
    return (1-f)*np.exp(-1j*beta*h*f)+f*np.exp(1j*beta*h*(1-f))
   return float((w(u)*w(u-.5).conjugate()).real)
  ph=np.array([(b['z']-zmin)/h for b in m['planes']])
  factor=np.array([pred(u) for u in ph])
  il=-10*np.log10(power/power[0])
  model=-10*np.log10(factor/factor[0])
  residual=il-model
  dy=np.array([pred(u,byee) for u in ph]);dmodel=-10*np.log10(dy/dy[0]);dres=il-dmodel
  rep=(power.reshape(3,9)[:,4:9]/power.reshape(3,9)[:,:5])
  lines=[]
  for idx,p in enumerate(m['planes']):
   assert p['id']==ci[idx]
   lines.append(dict(case=k,port=ci[idx],grid_um=h,half=half,pol=pol,ct=m['stop'],pml=m['pml_um'],shift=m['shift'],z_um=p['z'],ref_um=p['ref'],offset_grid=p['frac'],fraction_mod_half=ph[idx]%.5,net_flux=power[idx],previous_flux=prev[idx],native_IL_db=il[idx],linear_Yee_prediction_db=model[idx],diagnostic_residual_db=residual[idx],dt_um=dt,beta_yee=byee,discrete_Yee_db=dmodel[idx],discrete_error_db=dres[idx]))
  rows+=lines
  groups.append(dict(id=k,h=h,half=half,pol=pol,prec=m['precision'],ct=m['stop'],pml=m['pml_um'],shift=m['shift'],peak_to_peak_dB=float(np.ptp(il)),h_over_2_repeat_dB=float(np.max(abs(10*np.log10(rep)))),temporal_max_dB=float(max(abs(10*np.log10(power/prev)))),max_residual_dB=float(max(abs(residual))),rms_residual_dB=float(np.sqrt(np.mean(residual**2))),measured_input_output_dB=float(il[18]),theory_input_output_dB=float(model[18]),max_spread_at_fixed_z_band_dB=float(max(np.ptp(il.reshape(3,9),axis=1))),all_matched_half_grid_in_dB=float(np.ptp(il[np.isclose(np.mod(ph-ph[0]+.25,.5),.25,atol=2e-7)])),discrete_max_abs_db=max(abs(dres)),discrete_rms_db=np.sqrt(np.mean(dres**2)),absolute_qualification=False))
  status.append(dict(id=k,status='PARTIALLY_VALIDATED' if groups[-1]['h_over_2_repeat_dB']<.005 else 'UNCONVERGED',evidence=HQ.name+'/offset_summary.csv',reason='固定几何、同一光场的半格重复性。线性插值只作机理诊断。'))
 table(HQ/'offset_planes.csv',rows);table(HQ/'offset_summary.csv',groups);table(HQ/'offset.science.csv',status)
 print(groups)
if __name__=='__main__':calc()

