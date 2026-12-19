"""Adjudicate each observable. A phase-corrected power ratio is not an SI calibration.
Reference: FullWAVE FDTD 2026, 5.B and Appendix D, printed pp. 66, 281–282.
Use the physical unit value specified in that manual for Z0 when available; CODATA here.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from poynting import *
from scipy.constants import physical_constants
Z0=physical_constants['characteristic impedance of vacuum'][0]
def mag(x):return abs(float(x)) if x is not None else None
def span(y):return max(y)-min(y) if len(y)>1 else None
def run():
 rows=[];ext=[];nom={};sy={};sci={};screen=[]
 for k,d,j in jobs('pnx_%'):
  p=P/'control_fields'/(k+'.json');u=P/'yee_fits'/(k+'.json')
  if not p.is_file() or not u.is_file():continue
  m=load(d/'meta.json');a=load(p)['summary'];s,b=load(u)
  assert a['tmn_sha']==j['outputs']['out.tmn']
  z={r['plane']:r for r in b};f=z['in'];o=z['out']
  raw=m.get('p0_idx',1)==0;scheme=m.get('normalization_scheme');unit=m.get('power_unit',0)
  ok=m.get('global_explicit',False) and a['position_pass'] and a['excitation_family_pass']
  fam=m['ported']=='WGMODE' and m['mode']==0
  if not ok:
   sci[k]=dict(id=k,status='UNCONVERGED',reason='未通过显式激励、方向或模系检查。保留试件，不进入标定。',evidence='02_POWER_NORMALIZATION/standards_results.csv')
   continue
  # The S0=1 run predicts the uncorrected DFT integral without any fit.
  # In all normalized runs the same raw DFT is retained. Derive a scale to compare relative powers.
  scale=2. if raw else f['native_to_dft']
  pin=m['power']/2*(Z0 if unit==1 else 1.) if raw and scheme==2 else (None if raw else 1.)
  # At S0=1 the native flux covers the simulated aperture, while tangent() reconstructs both halves.
  # Unit Power is applied on the simulated aperture. Leave both absolute readings available.
  domain_fraction=.5 if m['half'] else 1.
  factor=domain_fraction if raw else scale
  test=lambda v:db(ratio(v,pin)) if pin else None
  data=dict(id=k,h=m['h'],width=m['width'],dir=m['dir'],pol=m['pol'],half=m['half'],mode=m['mode'],launch=m['ported'],scheme=scheme,unit=unit,requested=m['power'],p0_idx=m.get('p0_idx',1),
            simulated_fraction=domain_fraction,mirrored_DFT_V2=a['net_in_dft'] if raw else None,mirrored_guide_V2=f['fwd'] if raw else None,nominal_mirrored_mean_V2=pin/domain_fraction if raw and pin else None,native_half_mean_V2=a['net_input']/2 if raw else None,raw_scale_checked=raw,absolute_units='average V^2' if raw else 'fraction of normalized launch',
            nominal_mean=pin,observed_native=f['native_flux']*(.5 if raw else 1.),observed_dft=factor*a['net_in_dft'],
            observed_dft_out=factor*a['net_out_dft'],
            observed_mean_W=domain_fraction*a['net_in_dft']/Z0 if raw else None,mirrored_mean_W=a['net_in_dft']/Z0 if raw else None,
            scalar_Yee_input=f['native_flux']/f['scalar_flux_factor']*(.5 if raw else 1.),
            guide_Yee_input=f['fwd']*factor,guide_Yee_output=o['fwd']*factor,fund_Yee_input=f['fund']*factor,odd_Yee_input=(f['fwd']-f['fund'])*factor,
            guide_Yee_LS_input=f['fwd_ls']*factor,LS_fit_change_dB=db(f['fwd_ls']/f['fwd']),
            DFT_to_native=f['native_to_dft'],DFT_scale_span_dB=s['scale_variation_db'],
            raw_scale_error_full_assumption=max(abs(r['native_to_dft']/2-1)for r in b) if raw else None,raw_scale_error_max=max(abs(r['native_to_dft']/(2*domain_fraction)-1) for r in b) if raw else None,
            guide_fwd_residual=f['weighted_residual'],aperture_change_dB=a['native_aperture_change'],sign_error=a['sign_error'],
            box_error=a['box_relative'],six_error=a['six_relative'],native_IL=a['native_flux_IL'],corrected_IL=s['IL_guide'],LS_IL=s['IL_guide_LS'],
            corrected_span_dB=s['corrected_span_db'],temporal_dB=a['temporal_dB'],R_signed_form_dB=s['corrected_R_input'],R_LS_dB=s['LS_R_input'],basis_IL_change=a['basis_IL_delta'],
            input_odd_fraction=s['input_odd_fraction'],output_odd_fraction=1-o['fund']/o['fwd'],absolute_admission=False)
  data['scalar_Yee_to_nominal_dB']=test(data['scalar_Yee_input']) if fam else None
  data['guide_Yee_to_nominal_dB']=test(data['guide_Yee_input'])
  data['raw_to_nominal_dB']=test(data['observed_native'])
  data['R_fit_disparity_dB']=abs(s['corrected_R_input']-s['LS_R_input']) if s['corrected_R_input'] is not None and s['LS_R_input'] is not None else None
  data['raw_mean_validation']=raw and data['raw_scale_error_max']<=.001
  data['ratio_pass']=bool(a['screen_pass'] and max(mag(s[i])for i in ['IL_guide','IL_guide_LS','corrected_span_db'])<=.005)
  data['absolute_power_unverified']='S0=1 missing' if not raw else 'launch amplitude arbitrary' if pin is None else 'grid, complete vector subspace and independent scale required'
  rows.append(data);nom[k]=data
  for r in b:
   ext.append({**{j:data[j]for j in ['id','h','width','launch','mode','p0_idx','unit','scheme','requested','absolute_units','nominal_mean']},
      'plane':r['plane'],'z':r['z'],'raw_mean':r['native_flux']*(.5 if raw else 1.),
      'flux_factor_guided_plane_wave':r['scalar_flux_factor'],'guide_fwd':factor*r['fwd'],'guide_fund':factor*r['fund'],'guide_bwd':factor*r['bwd'],
      'guide_fwd_ls':factor*r['fwd_ls'],'guide_bwd_ls':factor*r['bwd_ls'],'fit_residual':r['weighted_residual']})
  sy[k]=s
  sci[k]=dict(id=k,status='PARTIALLY_VALIDATED' if data['ratio_pass'] else 'UNCONVERGED',reason=a['failed'] or '局部功率比对照。绝对入射功率与低反射单列。',evidence='02_POWER_NORMALIZATION/power_calibration.csv')
 def compare(group,metric,keys,criterion,lim,action=None,mandatory=True):
  present=[k for k in keys if k in nom and nom[k][metric] is not None]
  ys=[float(nom[k][metric]) for k in present]
  if not ys:value=None
  elif criterion=='range':value=span(ys)
  elif criterion=='max_abs':value=max(abs(z)for z in ys)
  elif criterion=='power_range_db':value=span([db(y)for y in ys])
  elif action:value=action(ys) if len(keys)==len(ys) else None
  valid=len(keys)==len(ys)
  state='UNCONVERGED' if value is not None and abs(value)>lim else 'CONVERGED' if value is not None and valid else 'PARTIALLY_VALIDATED' if ys else 'NOT_STARTED'
  screen.append(dict(group=group,metric=metric,criterion=criterion,threshold=lim,value=value,n=len(ys),expected=len(keys),status=state,inputs='|'.join(present),missing='|'.join(k for k in keys if k not in present),mandatory=mandatory))
  return state=='CONVERGED'
 core=['pnx_global_w7_g120_s1','pnx_global_w7_g120_s-1','pnx_w7_g100_s1','pnx_w7_g100_s-1']
 ctrl=['pnx_'+v for v in ('TE','TEneg','half','halfTE','pml','late','wide','fp64','shift','phase','power4','dt')]
 common=core+ctrl;full=[k for k in common if k not in ('pnx_half','pnx_halfTE')]
 keys=[('native_IL',.005),('corrected_IL',.005),('LS_IL',.005),('corrected_span_dB',.005),('aperture_change_dB',.005),('temporal_dB',.005),('basis_IL_change',.005),('DFT_scale_span_dB',.005),('sign_error',.001),('six_error',.001),('box_error',.001)]
 passing=[compare('7um_relative_lossless',metric,full if metric in ('six_error','box_error') else common,'max_abs',lim) for metric,lim in keys]
 passing+=[compare('7um_relative_lossless',metric,common,'range',.005) for metric in ('native_IL','corrected_IL','LS_IL')]
 # Adjudicate only the nominal forward and reverse straight calibration, not every control as a separate convergence.
 if all(passing) and all(nom[k]['ratio_pass'] for k in common):
  for k in core:sci[k].update(status='CONVERGED',reason='仅无损 7 μm 短直波导相对 IL，±z、h 0.12/0.10 及 12 组控制。绝对功率、反射、散射均不随此项通过。',evidence='02_POWER_NORMALIZATION/calibration_gates.csv')
 fine=core+['pnx_w7_g080_s1','pnx_w7_g080_s-1','pnx_w7_g150_s1','pnx_w7_g150_s-1']
 for group,kk in [('7um_extended_grid',fine),('4um_single_spatial', ['pnx_w4_g'+str(h).zfill(3)+'_s'+str(sg)for h in [150,120,100,80] for sg in [1,-1]]+['pnx_wide4'])]:
  for m,lim in keys:compare(group,m,kk,'max_abs',lim)
  compare(group,'corrected_IL',kk,'range',.005)
  compare(group,'guide_Yee_input',kk,'power_range_db',.005,mandatory=False)
 for metric in ['guide_Yee_to_nominal_dB','scalar_Yee_to_nominal_dB']:
  compare('7um_absolute_reference',metric,core,'max_abs',.005)
 compare('7um_absolute_reference','guide_Yee_input',core,'power_range_db',.005)
 compare('7um_reverse_power_screen','R_fit_disparity_dB',core,'max_abs',1.)
 keys1=['pnx_raw_nom1','pnx_raw_nom4']
 for unit in [0,1]:
  qq=['pnx_raw_s2_u%d_p%s'%(unit,u)for u in ('0.5','2')]
  keys1+=qq
  compare('P0_x4_unit%d'%unit,'observed_dft',qq,'ratio_to_four_dB',.005,lambda ys:db(ys[1]/ys[0]/4))
 for val in ['0.5','2']:
  q=['pnx_raw_s2_u%d_p%s'%(unit,val)for unit in [0,1]]
  compare('V2_vs_W_p'+val,'observed_dft',q,'ratio_to_Z0_dB',.005,lambda ys:db(ys[1]/ys[0]/Z0))
 compare('default_P0_x4','observed_dft',keys1[:2],'ratio_to_four_dB',.005,lambda ys:db(ys[1]/ys[0]/4))
 compare('DFT_vs_half_native','raw_scale_error_max',keys1,'max_abs',.001)
 rawmesh=['pnx_raw_s2_h150','pnx_raw_s2_u0_p2','pnx_raw_s2_h100','pnx_raw_s2_h80']
 for group,kk in [('unit_power_mesh',rawmesh),('unit_power_modes',['pnx_raw_s2_mode%d'%i for i in range(6)])]:
  for m0 in ['guide_Yee_to_nominal_dB','corrected_IL','LS_IL','aperture_change_dB','LS_fit_change_dB']:
   compare(group,m0,kk,'max_abs',.005)
  compare(group,'raw_scale_error_max',kk,'max_abs',.001)
  compare(group,'guide_Yee_input',kk,'power_range_db',.005)
 for metric in ['guide_Yee_to_nominal_dB','corrected_IL','LS_fit_change_dB']:
  compare('unit_power_controls',metric,['pnx_raw_s2_'+s for s in ['u0_p2','half','shift','reverse','TE']],'max_abs',.005)
 symtests=[]
 for label,half,full,expected in [
   ('peak','sym_peak','nom1',1.),('unit_power_same','s2_half','s2_u0_p2',2.),('unit_power_compensated','sym_powerhalf','s2_u0_p2',1.),
   ('unit_W_compensated','sym_powerhalf_W','s2_u1_p2',1.),('quarter_power','sym_powerp05','s2_u0_p0.5',2.),
   ('TE','sym_TE','s2_TE',2.),('reverse','sym_rev','s2_reverse',2.),('h150','sym_h150','s2_h150',2.),('h100','sym_h100','s2_h100',2.)]:
  k='pnx_raw_'+half;v='pnx_raw_'+full
  r=dict(case=label,half=k,full=v,expected_mirrored_ratio=expected,status='NOT_STARTED')
  if k in nom and v in nom:
   u,t=nom[k],nom[v]
   ratio0=u['mirrored_DFT_V2']/t['mirrored_DFT_V2']
   g0=u['mirrored_guide_V2']/t['mirrored_guide_V2']
   r.update(half_aperture_native=u['observed_native'],half_reflected_dft=u['mirrored_DFT_V2'],full_dft=t['mirrored_DFT_V2'],measured_ratio=ratio0,error_db=db(ratio0/expected),guide_error_db=db(g0/expected),guide_ratio=g0,monitor_ratio=u['DFT_to_native'],IL_difference_db=u['corrected_IL']-t['corrected_IL'])
   r['status']='CONVERGED' if u['raw_mean_validation'] and t['raw_mean_validation'] and max(abs(r[a]) for a in ['error_db','guide_error_db','IL_difference_db'])<=.005 else 'UNCONVERGED'
  symtests.append(r)
 table(P/'symmetry_calibration.csv',symtests)
 table(P/'power_calibration.csv',rows);table(P/'power_planes.csv',ext);table(P/'calibration_gates.csv',screen)
 table(P/'standards.science.csv',sci.values())
 save(P/'calibration_method.json',dict(Z0=Z0,scale='S0=1 native monitor times 0.5 V^2; SI time mean in W is this value divided by Z0. DFT uses 0.5 Re(E x H*). Native S0=1 integrates simulated domain. Output includes simulated-domain powers plus mirrored full-domain DFT and nominal powers. Halve the unit-power request in a half-domain match.',rule='Compare absolute flux before fitted basis. Relative IL and nominal launch are separate. Continuum-vs-discrete launch comparisons do not rescale outputs or clip values above one.',uncertainty='Per-observable max deviations and sampled spread, not confidence bounds. Measured backward amplitude lacks an independent positive control.'))
 print('eligible',len(rows),'relative',all(passing),'raw',sum(v['raw_scale_checked']for v in rows))
if __name__=='__main__':run()

