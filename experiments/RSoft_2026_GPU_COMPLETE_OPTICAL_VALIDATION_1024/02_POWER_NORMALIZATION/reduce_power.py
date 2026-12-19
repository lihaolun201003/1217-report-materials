"""Native time series, six-face closure, global-component DFT, symmetry and Poynting-metric bidirectional projections."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
G=H/'RSoft_OPTICAL_VALIDATION_PHASE5/G_fullwave_power_normalization'
sys.path.insert(0,str(G));import reduce_g as g
HQ=Path(__file__).resolve().parent;B=R/'01_GPU_BENCHMARK'
def keyname(d):
 for name in ('meta.json','history.json','case.json'):
  if (d/name).exists():return load(d/name)
 raise FileNotFoundError(d)
def native(d):
 m=keyname(d); t,s,mask=g.scalar_series(d)
 assert np.all(np.isfinite(t)) and all(np.all(np.isfinite(a)) for a in s.values()) and abs(t[-1]-m['stop'])<.5
 r=m['monitors']
 def sample(k):
  return {name:g.window(t,s[i],t[-1]-k*8*1.31,1.31) for name,i in r.items() if i in s}
 z=sample(0);pre=sample(1)
 def il(q):return -db(q['out6']/q['in6'])
 uncorrected=sum(z[k] for k in ['xp','xm','yp','ym']) if 'xp' in z else None
 # Phase 5 G produced theta=-90 at +Y and theta=+90 at -Y. Both point inward.
 side=z['xp']+z['xm']-z['yp']-z['ym'] if 'xp' in z else None
 rec=dict(grid_um=m['grid'],half=m['half'],polarization_code=m.get('pol',1),cross=m['crossing'],stop_um=m['stop'],ct_end=t[-1],dt_sample=float(np.median(np.diff(t))),IL_flux_db=il(z),IL_flux_2_db=-db(z['out2']/z['in6']),IL_overlap_db=-db(z['out_overlap']/z['in_overlap']),window_delta_db=abs(il(z)-il(pre)),aperture_span_db=abs(db(z['out6_18']/z['out6_13'])),plane_delta_db=abs(db(z['out6']/z['out2'])),side_flux=side,side_raw_sum=uncorrected,y_normal_convention='yp and ym are inward, reversed in side_flux',six_face_residual=(side+z['out6']+z['zm'])/z['in6'] if side is not None else None,reverse_sign_error=abs(z['zm']+z['in6']) if 'zm' in z else None,**z)
 return rec
def field(d,m,interp):
 g.PARITY_Y=np.array([-1,1,-1,1,-1,1])*(1 if m.get('pol',1)==1 else -1)
 if m['half'] and 'FDTD_BC_ANTISYMMETRIC' in (d/'design.ind').read_text():g.PARITY_Y*=-1
 out=[]; pdata=[]
 for key in ['in_fields','out_fields','rev_fields']:
  x,y,f,head=g.port(d,m['monitors'][key]);der='direct'
  if m['half']:y,f,der=g.signs(y,f)
  pdata.append(f)
  assert np.isfinite(f).all()
  if key=='rev_fields':break
  v=f[g.TANGENTIAL]
  S=g.flux(v)
  proj=g.modal(y,x,v,interp)
  row=dict(port=key,parity=der,x_min=x[0],x_max=x[-1],y_min=y[0],y_max=y[-1],nx=len(x),ny=len(y),flux=g.integrate(S,x,y),simpson=g.simps(S,x,y),**proj)
  step=re.search(r'Auto Time Step = ([\d.]+)',(d/'log.txt').read_text(errors='replace'))
  if step:
   dphi=np.pi*float(step[1])/1.31
   for k,sign in [('lead',1),('lag',-1)]:
    b=v.copy();b[2:]*=np.exp(sign*1j*dphi);row[k+'_trial']=g.integrate(g.flux(b),x,y)
  out.append(row)
 x,y=out
 q=dict(IL_dft_db=-db(y['flux']/x['flux']),IL_6fit_db=-db(y['projected_fwd_6']/x['projected_fwd_6']),IL_fundfit_db=-db(y['projected_fund_pair']/x['projected_fund_pair']),candidate_backward_output_db=db(y['projected_back_6']/x['projected_fwd_6']),quad_delta_db=abs(db(y['flux']/x['flux'])-db(y['simpson']/x['simpson'])),reverse_data_order_L2=g.difference(pdata[1],pdata[2][:,:,::-1]))
 return out,q
def main():
 inp,hashes=g.vectors()
 rows=[];ports=[];status=[];errors=[]
 cache=HQ/'derived_v3_normals';cache.mkdir(exist_ok=True)
 for k,d,j in jobs():
  if not k.startswith(('bench_','pn_','fp_')) or not (d/'out.tmn').exists():continue
  try:
   rec=cache/(k+'.json')
   if not rec.exists():
    meta=keyname(d);v=native(d);a,b=field(d,meta,inp)
    v.update(b,source_sha=sha(d/'out.tmn'))
    if k.startswith('bench_'):
     ref=Path(j['origin']).parent; hist=native(ref)
     v.update(historic_IL_db=hist['IL_flux_db'],delta_2026_2020_db=v['IL_flux_db']-hist['IL_flux_db'],historic_tmn_sha=sha(ref/'out.tmn'))
    save(rec,dict(id=k,summary=v,port=a))
   data=load(rec);v=data['summary']
   assert v['source_sha']==j['outputs']['out.tmn']
   ports.extend(dict(id=k,**p) for p in data['port'])
   issues=[]
   if v['half'] and 'FDTD_BC_ANTISYMMETRIC' in (d/'design.ind').read_text():issues.append('negative_control_antisymmetric_y')
   if not v['cross']:
    for col in ['IL_flux_db','IL_flux_2_db','window_delta_db','plane_delta_db','IL_fundfit_db','IL_6fit_db','IL_dft_db']:
     if abs(v[col])>.005:issues.append(col)
    if v['six_face_residual'] is not None and abs(v['six_face_residual'])>.001:issues.append('six_face_residual')
   result='UNCONVERGED' if issues else 'PARTIALLY_VALIDATED'
   rows.append(dict(id=k,status=result,absolute_admitted=False,failed_checks='|'.join(issues),**v))
   status.append(dict(id=k,status=result,evidence=HQ.name+'/power_by_case.csv',reason='; '.join(issues) or 'Port diagnostic. No absolute acceptance.'))
  except Exception as err:
   import traceback
   traceback.print_exc()
   errors.append(dict(id=k,detail=repr(err)))
 table(HQ/'power_by_case.csv',rows);table(HQ/'complex_port_projections.csv',ports);table(HQ/'power.science.csv',status)
 save(HQ/'power_checks.json',dict(trials=len(rows),errors=errors,basis_hashes=hashes,accepted_absolute=0))
 print('extracted',len(rows),'errors',errors)
 assert not errors
if __name__=='__main__':main()

