"""Evaluate physical-support time monitor, DFT flux and twelve-mode fits separately.
Finite support and extrapolation are different observables; never post-scale measurements.
"""
from yee import *
from launch_sheet import source
def take(k,d,j,f,forecast):
 key=P/'delivery_cache'/(k+'.json')
 assert sha(d/'design.ind')==f['ind_sha'] and sha(d/'meta.json')==f['metadata_sha']
 assert forecast<j['start']
 support=load(d/'meta.json')
 digest=''.join(sha(P/a) for a in ('read_delivery.py','poynting.py','yee.py','launch_sheet.py'))+f['ind_sha']+j['outputs']['out.tmn']
 if key.is_file():
  saved=load(key)
  if saved['key']==digest:return saved['rows']
 dt=timestep(d);m=support;ids=support['support_monitors']
 t,win=twindows(d,m['stop'],m['periods'])
 rows=[]
 phase=0 if m['dir']>0 else 180
 h=m['h'];s=m['dir'];ch=m['mode']
 for name,z in zip(['in','c0','out'],[m['main'][0],0,m['main'][1]]):
  u=(z-m['domain_z'][0])/h
  i=ids[name+'_dft']
  x,y,v,tag=tangent(d,i,phase,False,m['pol'])
  assert all(sha(d/f'out_m{i}_f1_{q}.dat')==j['outputs'][f'out_m{i}_f1_{q}.dat']for q in ('ex','ey','ez','hx','hy','hz'))
  b=cached(tuple(x),tuple(y),7)
  p,e,H0=axial(b,v,h,dt,u,s)
  b2=cached(tuple(x),tuple(y),7,'independent')
  alt,_,_=axial(b2,v,h,dt,u,s)
  E=v.reshape(1,4,-1);w=b.w;raw=g.form(E,E,w)[0,0].real
  flux=.5*(v[0].conj()*v[3]-v[1].conj()*v[2]).real
  simpson=float(g.simps(flux,x,y));assert abs(raw-np.sum(flux.ravel()*w))<1e-8
  native=win[0][ids[name]]*.5
  tv=max(abs(db(w0[ids[name]]*.5/native))for w0 in win)
  alpha=(e[ch].conj()*H0[ch]).real
  # Lattice and time alignment for a pure mode. Mixed fields require solving the vector system.
  direct=raw/alpha
  ideal=float(f['prediction']);target=float(f['target'])
  aperture=max(abs(abs(val)-m['extent'])for val in [x[0],x[-1],y[0],y[-1]])
  basis=unpack(p['coeff'])[:6];positive=p['fwd']
  angles=np.angle(basis[ch],deg=True)
  ratio=cached(tuple(x),tuple(y),7).fwd
  diag=(ratio@basis)[ch]
  purity=abs(diag)**2/(ratio[ch,ch].real*positive)
  rows.append(dict(id=k,arm=name,h=h,dt=dt,actual_step_match=abs(dt-float(f['dt']))<1.e-7,mode=ch,direction=s,pol=m['pol'],compensated=m['source_compensation'],
    plane_z=z,support=m['extent'],pml=m['pml'],support_diff_max=aperture,xmin=x[0],xmax=x[-1],ymin=y[0],ymax=y[-1],samples=len(x)*len(y),
    nominal_raw=m['power']/2,target=target,prediction=ideal,sheet_bias=f['ratio_db'],calibrated_via_power_input=True if m['source_compensation']else False,
    observed_raw_native=native,integrated_raw_EH=raw,integrated_raw_simpson=simpson,raw_disparity_db=db(raw/native),quadrature_delta_db=db(raw/simpson),
    interpolation_factor=alpha,temporal_fraction=temporal(dt),independent_net=direct,native_net=native/alpha,
    deembedded_forward=positive,deembedded_backward=p['bwd'],modal_power_net=positive-p['bwd'],projected_guide_W=positive/376.730313668,
    launch_angle_deg=angles,purity=purity,fit_residual=p['weighted_residual'],flux_unassigned=p['unaccounted_flux'],
    through_fraction_fund=p['fund']/positive,incident_minus_net_db=db(positive/direct),guide_delta_to_forecast=db(positive/ideal),net_delta_to_forecast=db(direct/ideal),
    guide_delta_to_target=db(positive/target),net_delta_to_target=db(direct/target),guide_LS_db=db(p['fwd_ls']/positive),guide_other_basis_db=db(alt['fwd']/positive),
    backward_db=db(p['bwd']/positive),temporal_delta_db=tv,age_since_lock_s=j['start']-forecast,input_sha=f['ind_sha'],monitor_sha=j['outputs']['out.tmn'],
    absolute_accepted=False,scope='Non-PML support, V squared time mean, scalar net for pure mode only. No extrapolation to infinite aperture.'))
 save(key,dict(key=digest,rows=rows));return rows
def main():
 allrows=[];done=[];source={}
 for f in P.glob('delivery_*.json'):
  if f.stem not in ('delivery_pilot','delivery_support','delivery_file10'):continue
  lock=load(f);index=f.with_suffix('.csv')
  assert lock['plan_sha']==sha(index)
  for row in read(index):source[row['id']]=(row,lock['epoch'])
 checks={v['id']:v for v in read(P/'standards_results.csv')}
 for k,d,j in jobs('pnx_raw_%'):
  if k not in source:continue
  q=take(k,d,j,*source[k]);allrows+=q
  f=q[0];a=q[-1]
  def mx(col):return max(abs(x[col])for x in q)
  energy=checks.get(k,{})
  orig_ok=energy.get('screen_pass')=='True'
  acceptance={'grid':all(x['actual_step_match'] and x['support_diff_max']<1e-6 for x in q),
    'raw_scale':mx('raw_disparity_db')<=.001,'integration':mx('quadrature_delta_db')<=.005,'source':mx('guide_delta_to_forecast')<=.005,
    'net':mx('net_delta_to_forecast')<=.005,'equality':mx('incident_minus_net_db')<=.005,'time':mx('temporal_delta_db')<=.005,
    'fit':mx('guide_LS_db')<=.005 and mx('guide_other_basis_db')<=.005,'delivered':mx('guide_delta_to_target')<=.005 and mx('net_delta_to_target')<=.005,
    'position':bool(energy.get('position_pass')=='True'),'narrow_check':orig_ok}
  ok=all(v for k1,v in acceptance.items()if k1 not in ['delivered','position','narrow_check'])
  done.append(dict(id=k,mode=f['mode'],h=f['h'],dir=f['direction'],support=f['support'],pml=f['pml'],adjusted=f['compensated'],support_forecast_pass=ok,
   delivered_unity_pass=ok and acceptance['delivered'],local_all_pass=all(acceptance.values()),missing='|'.join(l for l,v in acceptance.items()if not v),
   guide_input_db=f['guide_delta_to_target'],net_input_db=f['net_delta_to_target'],IL_guide_db=il(a['deembedded_forward'],f['deembedded_forward']),IL_net_db=il(a['independent_net'],f['independent_net']),
   guide_to_forecast_max=mx('guide_delta_to_forecast'),net_to_forecast_max=mx('net_delta_to_forecast'),guide_to_target_max=mx('guide_delta_to_target'),net_to_target_max=mx('net_delta_to_target'),
   raw_max=mx('raw_disparity_db'),quadrature_max=mx('quadrature_delta_db'),projection_max=max(mx('guide_other_basis_db'),mx('guide_LS_db')),
   min_purity=min(x['purity'] for x in q),max_time=mx('temporal_delta_db'),unassigned_max=mx('flux_unassigned'),observed_support_diff=mx('support_diff_max'),
   launch=f['nominal_raw'],age=f['age_since_lock_s'],narrow_failures=energy.get('failed'),absolute_accepted=False))
 table(P/'support_flux.csv',allrows);table(P/'support_gates.csv',done)
 print('support measurement cases',len(done),'local screens',sum(v['local_all_pass'] for v in done))
if __name__=='__main__':main()
