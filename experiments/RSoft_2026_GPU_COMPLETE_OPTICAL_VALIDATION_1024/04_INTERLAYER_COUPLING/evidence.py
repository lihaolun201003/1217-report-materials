"""Measurand-specific checks. Keep scalar convergence separate from the native observation limit."""
from pathlib import Path
import sys,collections
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
D=Path(__file__).resolve().parent;S=D/'sem_scan'
def f(x):return float(x) if x not in (None,'') else None
def audit():
 v=collections.defaultdict(list);rows=[];stats=[]
 for r in read(D/'spectral_trial2/trial.csv'):v[r['dx'],r['dy']].append(r)
 for (dx,dy),rs in v.items():
  a,=filter(lambda u:u['order']=='16',rs);b,=filter(lambda u:u['order']=='18',rs)
  def block(u):
   return np.array([[float(u['kxx']),float(u['kxy'])],[float(u['kxy']),float(u['kyy'])]])
  A1=block(a);A2=block(b)
  kdiff=float(np.linalg.norm(A1-A2,2)/np.linalg.norm(A2,2))
  err0=abs(db((float(a['k0'])/float(b['k0']))**2))
  err1=20*math.log10(1+kdiff)
  beta=max(abs(f(a[k])-f(b[k]))for k in ['neff0','neff1'])
  # Tighter than the requested 1 dB power criterion. Resolves numerical repeatability of this kernel only.
  ok=bool(max(err0,err1)<.01 and beta<1e-8 and np.linalg.norm(A1-A1.T)<1.e-16)
  rows.append(dict(dx=dx,dy=dy,number=len(rs),p=16,q=18,half_p=96,half_q=120,delta_n_eff=beta,delta_0_db=err0,relative_odd_spectral_norm=kdiff,odd_20log1p_db=err1,status='CONVERGED' if ok else 'UNCONVERGED',scope='continuum ideal scalar single-site fields and weak-coupling kernel, no finite device or material claim'))
 table(D/'scalar_order_window.csv',rows)
 hold=read(S/'holdout.csv');H=max(abs(f(r[k]))for r in hold for k in ('delta_F_db','delta_odd_db'))
 kernels=read(S/'kernels.csv');Q=max(abs(f(v['rel_k_quadrature']))for v in kernels)
 direct=read(S/'direct_local_basis.csv')
 observations=[]
 for r in direct:
  observations.append(dict(id='sem_probe_direct',observable=f"d={r['sep']} mode={r['mode']}",value=r['local_signed_k'],unit='1/um',status=r['local_metric_status'],scope='two-core scalar transverse splitting and perturbative check, local modes share orientation',error_metric='20 log10 absolute coupling ratio',error=r['db_change'],floor=r['direct_spread_floor'],evidence='04_INTERLAYER_COUPLING/sem_scan/direct_local_basis.csv'))
 table(D/'scalar_observables.csv',observations)
 ok=bool(len(rows)==10 and all(u['status']=='CONVERGED'for u in rows))
 def record(k,decision,scope,ref):
  stats.append(dict(id=k,status=decision,evidence=D.name+'/'+ref,reason=scope))
 record('sem_cmt_2','CONVERGED' if ok else 'UNCONVERGED','仅 10 个偏移点孤芯标量模与弱耦合核的谱元阶次、外窗联合变化。并非原生或实板串扰。','scalar_order_window.csv')
 record('sem_probe_direct','PARTIALLY_VALIDATED','多间距双芯直接标量劈裂，逐模收敛与未分辨分列。','scalar_observables.csv')
 record('sem_probe_board','PARTIALLY_VALIDATED','局部解析直段上的有符号耦合系数，需核对前后程。','sem_board/local_coefficients.csv')
 record('sem_sweep','PARTIALLY_VALIDATED','仅相位匹配标量转移，短间距近似限制、导模缺失与偏振另列。','sem_scan/initial_sweep.csv')
 table(D/'spectral.science.csv',stats)
 save(D/'kernel_validation.json',dict(order_window_domains=len(rows),max_quadrature_relative_change=Q,holdouts=len(hold),max_holdout_db=H,direct_scalar_checks=len(direct),converged_splittings=sum(x['local_metric_status']=='CONVERGED'for x in direct),unresolved=[(u['sep'],u['mode'])for u in direct if u['local_metric_status']!='CONVERGED'],weak_model_claim=False,backaction=False,scope='solve accuracy inside each ideal model only'))
 return stats
def fem_comparison():
 sections=read(D/'fem_sections.csv')
 by={(r['id'],r['band'],r['length_mm']):r for r in sections}
 rows=[]
 pairs=[('fem_pair50','fem_pair50m','mesh+window'),('fem_pair50m','fem_pair50mw','window'),('fem_pair50m','fem_a50_fine','mesh'),('fem_pair50','fem_a50_ord2','order+mesh'),('fem_a50_ord2','fem_a50_ord2M','second-order-mesh'),('fem_pair50','fem_a50_float','precision'),('fem_pair50','fem_p50_origin','translation'),('fem_pair50','fem_a50_x','rotation'),('fem_pair50','fem_a50_rot','azimuth'),('fem_pair178','fem_pair178m','mesh+window')]
 for ref,tgt,which in pairs:
  for (ident,mode,length),r in by.items():
   if ident!=ref or (tgt,mode,length) not in by:continue
   s=by[tgt,mode,length]
   aa,bb=[f(u['conditional_odd_or_fund_max_dB'])for u in (r,s)]
   ok=aa is not None and bb is not None
   delta=abs(aa-bb) if ok else None
   metric='mode-optimal guided transfer on the given length. The optimizing vectors may differ.'
   rows.append(dict(test=which,reference=ref,comparison=tgt,group=mode,L_mm=length,ref_db=aa,comparison_db=bb,absolute_difference_db=delta,
   min_display_margin_db=min(float(x['candidate_margin_dB']) for x in [r,s] if x.get('candidate_margin_dB')) if all(u.get('candidate_margin_dB')for u in [r,s]) else None,
   local_delta_pass=bool(ok and delta<=1),status='UNRESOLVED' if not ok else ('PARTIALLY_VALIDATED' if delta<=1 else 'UNCONVERGED'),scope=metric,terminal_absolute=False))
 table(D/'section_controls.csv',rows)
def native():
 observations=[];by=collections.defaultdict(dict)
 masks={}
 for r in read(S/'initial_sweep.csv'):
  a=float(r['orientation_xy_deg']);d=float(r['distance_um']);L=float(r['length_mm'])
  masks[d,a,L]=r
 fem={}
 for r in read(D/'fem_sections.csv'):
  if r['precision'].startswith('double') and r['order']=='1' and f(r['dx'])==0 and f(r['dy']) and r['localization_pass']=='True' and r['display_pass']=='True':
   fem.setdefault((f(r['dy']),f(r['length_mm']),r['band']),[]).append(r)
 for r in read(D/'parallel_native.csv') if (D/'parallel_native.csv').exists() else []:
  x=f(r['dx']);y=f(r['dy']);L=f(r['L_um'])/1000
  d=f(r['distance']);a=math.degrees(math.atan2(y,x))
  if r['third']=='True' or r['input'] not in ('0','Y') or a not in [0.,90.]:continue
  target='fundamental' if r['input']=='0' else 'Y_odd'
  trans=masks.get((d,a,L),{})
  models=fem.get((d,L,'fundamental' if target=='fundamental' else 'higher'),[]) if a==90 else []
  model=sorted(models,key=lambda z:(f(z['h']),-f(z['pad'])))[0]if models else {}
  fpol=f(model.get('Ey_db' if target=='fundamental' else 'Ey_Y_db'))
  cmt=f(trans.get(target));val=f(r.get('screened_local_db'))
  message='scalar model compared with a scalar continuous forward run. Full-vector Ey diagnostic is separately labeled.'
  observations.append(dict(id=r['id'],tier=r['tier'],length_mm=L,gap=d,angle=a,source_mode=target,bpm_db=val,blank_db=r['blank_db'],margin_db=r['margin_db'],whole_path_margin_db=r['whole_path_margin'],spectral_reference_db=cmt,vector_Ey_candidate_db=fpol,FemSIM_section_id=model.get('id'),delta_bpm_scalar_db=(val-cmt if val is not None and cmt is not None else None),delta_bpm_vector_db=(val-fpol if val is not None and fpol is not None else None),status=r['status'],scope=message))
  by[(d,a,L,target)][r['tier']]=r
 table(D/'cross_model.csv',observations)
 contrasts=[]
 for (d,a,L,mode),tiers in by.items():
  if len(tiers)<2:continue
  for level,q in tiers.items():
   if level=='M' or 'M' not in tiers:continue
   u=tiers['M'];on=f(q['screened_local_db']);ref=f(u['screened_local_db'])
   delta=abs(on-ref)if on is not None and ref is not None else None
   contrasts.append(dict(d=d,a=a,L=L,mode=mode,reference=u['id'],comparison=q['id'],tier=level,reference_db=ref,test_db=on,delta_db=delta,
   status='UNRESOLVED' if delta is None else 'PARTIALLY_VALIDATED' if delta<=1 else 'UNCONVERGED',absolute_xt=False))
 table(D/'continuous_controls.csv',contrasts)
if __name__=='__main__':
 audit();fem_comparison();native();print(load(D/'kernel_validation.json'))
