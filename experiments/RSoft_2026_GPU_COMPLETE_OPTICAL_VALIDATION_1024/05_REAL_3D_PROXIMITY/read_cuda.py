"""Reduce c128 field propagation at fixed physical stations.
Respect null trajectories: an L2 ratio to a field several hundred dB down is not a practical tolerance.
Retain the literal relative result and the incident-normalized absolute result separately.
"""
from gpu_open import *
from collections import defaultdict
def recover(k,d,ans,proof):
 with np.load(proof['cpu_source'],allow_pickle=False) as ref,np.load(d/'trajectory.npz',allow_pickle=False) as trial:
  assert sha(proof['cpu_source'])==proof['cpu_sha'] and np.array_equal(ref['x'],trial['x']) and np.array_equal(ref['y'],trial['y'])
  A=ref['samples'];B=trial['samples'];h=ans['h']
  assert A.shape==B.shape and max(abs(A[:,0]-B[:,0]))<1e-6
  si=np.sqrt(A[0,1]);assert abs(si-1)<1e-7
  aL2=np.linalg.norm(trial['output']-ref['output'])*h/si
  eL2=np.linalg.norm(ref['output'])*h/si
  power=np.max(abs(A[:,1]-B[:,1]))
  mA=A[:,8:14]+1j*A[:,14:20];mB=B[:,8:14]+1j*B[:,14:20]
  mod=np.max(abs(mA-mB));rx0=A[:,5:8].sum(axis=1);rx1=B[:,5:8].sum(axis=1)
  sel=rx0>1.e-14;assert np.any(sel)
  shift=np.max(abs(10*np.log10(rx1[sel]/rx0[sel])))
  assert abs(power-proof['max_total_power_diff'])<1e-12 and abs(mod-proof['max_abs_modal_complex_diff'])<1e-12
  pass_abs=bool(aL2<1e-8 and power<1e-8 and mod<1e-8 and shift<.001)
  return dict(id=k,board=ans['board'],tier=ans['tier'],active=ans['active'],original_cpu_s=proof['cpu_original_s'],gpu_wave_s=ans['runtime_s'],
    timing_quotient=proof['cpu_original_s']/ans['runtime_s'],cpu_norm_rel_incident=eL2,error_relative_to_incident=aL2,
    error_relative_to_remaining=proof['end_field_relative_L2'],cpu_pointwise_pass=proof['cpu_xcheck'],flux_error=power,max_modal_error=mod,max_dB_change_above_minus140=shift,
    above_threshold_count=int(sel.sum()),frames=len(sel),status_absolute_arithmetic='PASS' if pass_abs else 'UNCONVERGED',residual_db=db(aL2*aL2),
    scope='numerical arithmetic agreement, same discrete differential operator; no optical or equal-load claim',cpu_sha=proof['cpu_sha'],gpu_sha=ans['output_sha'])
def station(k1,k2,ans,x,y):
 b=ans['board'];t=ans['tier'];q=load(op.D/op.BOARDS[b]/'C/projection.json')
 assert np.array_equal(x[:,0],y[:,0])
 assert np.max(abs(x[x[:,0]<q['prefix_um']-2000,1:5]-y[y[:,0]<q['prefix_um']-2000,1:5]))<1.e-7
 assert np.isfinite(x).all() and np.isfinite(y).all()
 on=x[:,5:8].sum(1);off=y[:,5:8].sum(1)
 p1=x[:,8:14]+1j*x[:,14:20];p2=y[:,8:14]+1j*y[:,14:20]
 assert np.max(abs(abs(p1)**2-x[:,2:8]))<1e-10 and np.max(abs(abs(p2)**2-y[:,2:8]))<1e-10
 for tag,z in [('entry',q['prefix_um']),('common_end',q['peel_um']),('plus_5mm',q['peel_um']+5000.),('plus_5750',q['peel_um']+5750.),('receiver_end',x[-1,0])]:
  idx=int(np.argmin(abs(x[:,0]-z)));win=abs(x[:,0]-x[idx,0])<=50.0001
  noise=max(np.max(off[win]),np.ptp(on[win]))
  margin=db(on[idx]/noise) if noise>0 else None
  a=p1[idx,3:6];f=p2[idx,3:6]
  # Unknown relative phase-only triangle estimates, not a physical bound or a background subtraction.
  G=np.linalg.norm(a);V=np.linalg.norm(f)
  lo=db((G-V)**2)if G>V else None
  hi=db((G+V)**2)if G+V>0 else None
  yield dict(board=b,source=q['source'],receiver=q['victim'],tier=t,variant=ans['variant'],active=k1,blank=k2,port=tag,s_um=x[idx,0],delta_to_target_um=x[idx,0]-z,
   live_db=db(on[idx]),blank_db=db(off[idx]),noise_db=db(noise),margin_db=margin,span_db=db(np.ptp(on[win])),peak_blank_db=db(max(off[win])),points=int(win.sum()),
   fund_db=db(x[idx,5]),odd_x_db=db(x[idx,6]),odd_y_db=db(x[idx,7]),incident_odd_fraction=(x[idx,3]+x[idx,4])/x[idx,2:5].sum() if x[idx,2:5].sum()>1e-22 else None,
   coherent_difference_diagnostic_db=db(np.linalg.norm(a-f)**2),triangle_low_scenario_db=lo,triangle_high_scenario_db=hi,
   phase_reference='common excitation, global split-step phase; hypothetical background sensitivity only',
   a_re_im=json.dumps(np.stack([a.real,a.imag],axis=-1).tolist()),b_re_im=json.dumps(np.stack([f.real,f.imag],axis=-1).tolist()),
   station_status='PARTIALLY_VALIDATED'if margin is not None and margin>=10 else'UNRESOLVED',absolute_xt=False)
def solve():
 groups=defaultdict(dict);sc=[];ar=[];stations=[];pairs=[];allans={}
 for k,d,j in jobs('cuop_%',False):
  if not k.startswith('cuop_') or not (d/'answer.json').is_file():continue
  if j.get('state')!='COMPLETED' and k!='cuop_same_Z2177_C_active':continue
  f=Q/'pilot_recovery.json'if k=='cuop_same_Z2177_C_active'else d/'receipt.json'
  if not f.exists():continue
  ans=load(d/'answer.json')
  assert sha(d/'trajectory.npz')==ans['output_sha']
  pr=load(f);dev=load(d/'device.json');assert dev['dtype']=='complex128' and not dev['tf32']
  allans[k]=ans
  if ans['variant']=='same':
   arithmetic=recover(k,d,ans,pr)
   ar.append(arithmetic)
   if j.get('state')=='COMPLETED':
    sc.append(dict(id=k,status='CONVERGED' if pr['cpu_xcheck'] and arithmetic['status_absolute_arithmetic']=='PASS'else'PARTIALLY_VALIDATED' if arithmetic['status_absolute_arithmetic']=='PASS'else'UNCONVERGED',evidence='cuda_arithmetic.csv',reason='仅测试同一离散算子的 CPU/GPU 算术一致性。保留对末端残差场与入射场的两种误差。'))
   continue
  key=tuple(ans[n] for n in ['board','tier','variant','h','dz','pad','outer','lap','absorber','reference_n','matched_n','geometry','mode','code'])
  groups[key][ans['active']]=(k,d)
 for key,r in groups.items():
  if len(r)!=2:continue
  (k1,d1),(k2,d2)=r[True],r[False];ans=allans[k1]
  with np.load(d1/'trajectory.npz') as f,np.load(d2/'trajectory.npz') as other:
   assert np.array_equal(f['x'],other['x']) and np.array_equal(f['y'],other['y'])
   S=list(station(k1,k2,ans,f['samples'],other['samples']))
  stations.extend(S);end=S[-1]
  ref={v['tier']:v for v in read(D/'open_pair_results.csv')if v['board']==ans['board']}
  def diff(tag):return None if tag not in ref else end['live_db']-float(ref[tag]['output_db'])
  pairs.append(dict(board=end['board'],source=end['source'],receiver=end['receiver'],tier=ans['tier'],variant=ans['variant'],on=k1,off=k2,h=ans['h'],dz=ans['dz'],outer=ans['outer'],absorber=ans['absorber'],lap=ans['lap'],reference_n=ans['reference_n'],common_db=S[1]['live_db'],common_margin_db=S[1]['margin_db'],
    plus5_db=S[2]['live_db'],plus5_margin_db=S[2]['margin_db'],end_db=end['live_db'],end_margin_db=end['margin_db'],delta_to_F_db=diff('F'),delta_to_MW_db=diff('MW'),end_status=end['station_status'],absolute_xt=False,
    active_sha=ans['output_sha'],blank_sha=allans[k2]['output_sha']))
  sc.extend(dict(id=k,status=end['station_status'],evidence='cuda_stations.csv',reason='同一离散开边界，独立标量。接收末端背景与±50 μm 位置扰动。共行面另列。')for k in [k1,k2])
 for name,items in [('arithmetic',ar),('pairs',pairs),('stations',stations)]:table(D/f'cuda_{name}.csv',items)
 table(D/'cuda.science.csv',sc)
 # Release paired aperture extensions only once the discrete operator has been checked on two boards and two widths.
 if len(ar)>=3 and all(q['status_absolute_arithmetic']=='PASS' for q in ar) and not(D/'cuda_FW.queue.jsonl').exists():
  todo=[]
  for i,b in enumerate(['Z1778','Z2177']):
   for v in [True,False]:
    todo.append(controls(b,'FW',v,11.78+i*.07+(.001 if not v else 0),'wide'))
  file('FW',todo)
 print('CPU/GPU controls',len(ar),'live+blank',len(pairs),'stations',len(stations))
if __name__=='__main__':solve()

