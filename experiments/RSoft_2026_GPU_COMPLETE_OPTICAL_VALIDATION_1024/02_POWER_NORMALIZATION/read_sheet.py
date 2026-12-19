"""Linear sheet decomposition. Keep absolute readbacks, source-only hypothesis and residuals separate.
The sheet model does not replace incident-field measurements at a waveguide port.
"""
from launch_sheet import *
from yee import timestep,w,theta,temporal,neffs
from statistics import median
def estimate(row):
 k=row['id'];n=float(row['n1']);h=float(row['h']);dt=float(row['dt']);d=D/'fresnel'/k
 m=load(d/'meta.json');j=load(d/'task.json');flag=m.get('test_family','original')
 free=source(h,dt,n,m.get('neff'));p0=free['actuator_power'];r0=free['back_to_front_db']
 q=source(h,dt,n,m.get('neff'),(m.get('neff')or n)/n)
 x=float(row['incident_magnitude'])
 # Correct raw rear/input monitor ratio for different grid phases before comparing to the sheet ratio.
 tt=float(theta(h,dt,n));mn=m['probes'][0]['z'];mx=m.get('rear_z',-10.8)
 def corr(u):
  ph=(u-m['zmin'])/h
  return float((w(ph,tt)*w(ph-.5,tt).conjugate()).real*temporal(dt))
 z=db(float(row['backward_external_fraction'])*corr(mn)/corr(mx))
 a=db(x*x/p0);b=z-r0 if r0 is not None else None
 af=db(x*x/q['actuator_power']);ab=z-q['back_to_front_db']if q['back_to_front_db']is not None else None
 fg=abs(a)<=.005;bg=bool(b is not None and abs(b)<=1.)
 return dict(id=k,family=flag,source_phase_index=m.get('neff'),n=n,dt=dt,h=h,pol=m['pol'],precision_requested=m['fp'],backend=m['backend'],
   type='prospective' if flag!='original' else ('derivation' if m['tag']=='normal' else 'independent_control'),observed_forward_db=db(x*x),predicted_forward_db=free['bias_db'],power_delta_db=a,
   measured_rear_raw_db=db(float(row['backward_external_fraction'])),rear_grid_ratio_db=db(corr(mn)/corr(mx)),observed_rear_db=z,predicted_rear_db=r0,rear_delta_db=b,
   alternative_delta_db=af,alternative_rear_delta_db=ab,grid_half_phase=free['half_grid_rad'],specified_half_phase=free['analytic_step_rad'],phase_difference=free['phase_error_rad'],single_sheet_factor=p0,
   forward_error_below_005=fg,back_error_below_1=bg if b is not None else None,
   null_case=r0 is None,interior_blank_db=row['corrected_R_db'],uniform_rms=row['field_uniformity'],relative_span=float(row['F_spread'])/x,
   status='PARTIALLY_VALIDATED' if fg and (bg or r0 is None) else 'UNCONVERGED',
   scope='incident sheet on homogeneous medium at specified grid, no certified device floor',design=m['design_sha'],observed=j['outputs']['out.tmn'])
def correct(gp):
 k=gp['id'];d=D/'standards'/k[len('pnx_'):];m=load(d/'meta.json');dt=timestep(d);h=m['h']
 if m.get('normalization_scheme')!=2 or m.get('p0_idx')!=0 or m['width'] not in [4,7]:return None
 # Scalar interpolation assumes one axial k and is only defined for the analytic fundamental.
 # Ported files including mixtures have a separately audited six-mode transfer operator.
 if not gp.get('scalar_Yee_to_nominal_dB'):return None
 n=neffs(m['width']);idx=m.get('mode')or 0
 n0=n[idx]if abs(idx)<len(n) else None
 if n0 is None:return None
 tests={}
 near=source(h,dt,1.5)['bias_db'];guide=source(h,dt,n0)['bias_db']
 for lbl,col in [('scalar','scalar_Yee_to_nominal_dB'),('guide','guide_Yee_to_nominal_dB')]:
  v=float(gp[col])
  tests[lbl+'_Yee_db']=v;tests[lbl+'_minus_clad_db']=v-near;tests[lbl+'_minus_mode_db']=v-guide
 # Estimate how much of the corrected power is carried by positive guided modes.
 containment=float(gp['guide_Yee_input'])/float(gp['scalar_Yee_input'])
 raw=float(gp['raw_to_nominal_dB'])
 return dict(id=k,launch=gp['launch'],width=m['width'],mode=idx,pol=m['pol'],sign=m['dir'],half=m['half'],h=h,dt=dt,n_ref=n0,
   explicit_sheet=False,clad_sheet_db=near,modal_sheet_db=guide,readback_db=raw,**tests,
   fitted_to_corrected_scalar_db=db(containment),basis_relative_field_residual=gp['guide_fwd_residual'],interpolation_contribution_db=raw-tests['scalar_Yee_db'],
   residual_equals_guide_minus_scalar_db=tests['guide_Yee_db']-tests['scalar_Yee_db'],
   abs_scalar_residual_below_005=abs(tests['scalar_minus_mode_db'])<=.005,abs_guided_residual_below_005=abs(tests['guide_minus_mode_db'])<=.005,
   scope='isolated homogeneous model, extrapolation to finite port for diagnosis only, no fitted gain; measured residual includes modal mismatch and radiation',absolute_admitted=False)
def main():
 cohort=read(D/'sheet_preregistered.csv')
 if (D/'sheet_stability.json').exists():
  assert sha(D/'sheet_addendum.csv')==load(D/'sheet_stability.json')['forecast_sha']
  cohort+=read(D/'sheet_addendum.csv')
 keys={q['id'] for q in cohort}
 assert sha(D/'sheet_preregistered.csv')==load(D/'sheet_hypothesis.json')['registered_before_execution']
 rows=[];checks=[]
 for v in read(D/'fresnel_summary.csv'):
  if float(v['delta'])!=0:continue
  y=estimate(v);rows.append(y)
  if v['id'] in keys:
   b=next(f for f in cohort if f['id']==v['id'])
   assert abs(y['predicted_forward_db']-float(b['bias_db']))<1e-9 and y['design']==b['ind']
   checks.append(y)
 metrics=[]
 for v in read(D/'power_calibration.csv'):
  trial=correct(v)
  if trial:metrics.append(trial)
 table(D/'sheet_tests.csv',rows);table(D/'sheet_waveguide.csv',metrics)
 summary=[]
 for name,filt in [('derived',lambda r:r['type']=='derivation'),('prospective_nominal',lambda r:r['type']=='prospective' and r['source_phase_index']is None),
   ('phase_override',lambda r:r['type']=='prospective' and r['source_phase_index']is not None),('other_control',lambda r:r['type']=='independent_control')]:
  sel=[q for q in rows if filt(q)]
  if not sel:continue
  b=[abs(r['rear_delta_db']) for r in sel if r['rear_delta_db']is not None]
  summary.append(dict(group=name,n=len(sel),mismatch_forward=sum(not r['forward_error_below_005']for r in sel),
   max_abs_forward_db=max(abs(r['power_delta_db']) for r in sel),median_abs_forward_db=median(abs(r['power_delta_db']) for r in sel),
   rear_non_null=len(b),max_abs_rear_db=max(b) if b else None,n_analytic_null=len(sel)-len(b),mismatch_rear=sum(v>1 for v in b)))
 table(D/'sheet_validation.csv',summary)
 print('measured',len(rows),'prospective',len(checks),'raw guides',len(metrics))
if __name__=='__main__':main()
