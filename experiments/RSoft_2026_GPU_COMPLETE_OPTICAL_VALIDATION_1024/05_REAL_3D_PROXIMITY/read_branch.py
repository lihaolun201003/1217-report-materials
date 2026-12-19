"""Trace the 367/196 and 323/197 disagreement. No difference of independent powers used as XT."""
from pathlib import Path
import sys,collections,traceback
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
sys.path.insert(0,str(V/'scripts'))
import branch_audit as ba
from postbeam import read_field,ortho_projector
D=Path(__file__).resolve().parent;U=D/'branches';CACHE=D/'branch_diagnostics';CACHE.mkdir(exist_ok=True)
def delta(p,q):return db(p/q) if p is not None and q is not None and p>0 and q>0 else None
def ampmetric(v):return float(np.vdot(v,v).real)
def decode(k,d,j):
 num=k.startswith('brn_')
 if num:
  cfg=load(d/'outcome.json');m=load(U/cfg['parent']/'branch.json');end=cfg['end']
  assert sha(d/'trajectory.npz')==cfg['sha_npz']==j['outputs']['trajectory.npz']
  with np.load(d/'trajectory.npz')as f:pts=f['samples']
  z=pts[:,0];ps=pts[:,2];win=pts[:,1]
  rec=pts[:,5:8];amp=pts[:,11:14]+1j*pts[:,17:20]
  assert np.max(abs(abs(amp)**2-rec))<1.e-12
  diff=None;reference=None;tail=cfg['sha_npz']
  info=dict(scope='FFT_measured_field',bc='quartic_absorber',padding=m['pad'],outer=cfg['outer_um'],damping=cfg['damping'],h=m['mesh'],dz=cfg['step'],launch_norm=pts[0,1],input_sha=cfg['sha_incident'],mask_radius=m['mask_radius'],design_origin=None,linked_native=cfg['parent'])
 else:
  m=load(d/'branch.json')
  assert j['outputs']['out.mon']==sha(d/'out.mon') and j['outputs']['out.fld']==sha(d/'out.fld') and j['inputs']['design.ind']==m['design_sha']
  v=np.loadtxt(d/'out.mon',skiprows=5);z=v[:,0]
  assert np.isfinite(v).all() and v.shape[1]==(11 if m['kind']=='replay' else 14) and abs(z[0]-m['start_um'])<.01
  assert abs(z[-1]-m['end_um'])<=m['dz']+.02
  reference=None;end=m['end_um'];tail=j['outputs']['out.mon']
  if m['kind']=='replay':
   scale=1./v[0,1];parent=Path(m['original_execution']).parent
   assert sha(parent/'out.mon')==m['archive_mon_sha'] and sha(parent/'design.ind')==m['design_sha']
   previous=np.loadtxt(parent/'out.mon',skiprows=5)
   reference=previous[-1,8:11].sum()/previous[0,1]
  else:
   assert sha(d/'incident.fld')==m['incident_selected_sha']
   scale=m['initial_window']*(m['selected_norm']/m['original_norm'])/v[0,2]
  x,y,u,zf=read_field(d/'out.fld')
  P,area,dev=ortho_projector(tuple(x-m['dx']),tuple(y-m['dy']))
  field=ampmetric(P@u.ravel())*scale
  win=v[:,2]*scale;ps=v[:,1]*scale;rec=v[:,8:11]*scale
  amp=np.sqrt(rec)*np.exp(1j*np.deg2rad(v[:,11:14])) if m['kind']=='restart' else None
  diff=delta(field,rec[-1].sum())
  info=dict(scope='BeamPROP_'+m['kind'],bc=m['bc'],padding=m['pad'],outer=None,damping=None,h=m['mesh'],dz=m['dz'],launch_norm=win[0],input_sha=m.get('incident_selected_sha'),mask_radius=m.get('mask_radius'),design_origin=m['design_sha'],linked_native=None,
   z_file=zf,projected_output_db=db(field),gram_dev=dev,file_power_ratio_db=delta(ampmetric(u)*area*scale,win[-1]),scale_factor=scale)
 assert np.all(np.diff(z)>0)
 at=z-m['peel_um'];signal=rec.sum(axis=1)
 report=dict(id=k,board=m['board'],tier=m['tier'],active=m['receiver'],selection=m['selection'],**info,peel=m['peel_um'],declared_terminal=m['terminal_um'],end_um=end,terminal=abs(end-m['terminal_um'])<.01,
  measured_end=z[-1],at_peel_db=db(signal[np.argmin(abs(at))]),start_rx_db=db(signal[0]),sample_end_db=db(signal[-1]),end_fund_db=db(rec[-1,0]),end_oddY_db=db(rec[-1,2]),sample_output_window_db=db(win[-1]),prior_2020_db=db(reference),version_delta_db=delta(signal[-1],reference),independent_projection_delta_db=diff,
  sha_measurement=tail,entrance_fraction=m.get('selected_norm',1.)/m.get('original_norm',1.),source_relaunch_db=delta(ps[0],m.get('initial_source')) if m['selection']=='total' else None,receiver_relaunch_db=delta(signal[0],m.get('initial_receiver'))if m['selection']=='total' else None)
 raw=dict(z=z,offset=at,power=rec,source_power=ps,window=win)
 if amp is not None:raw['receiver_complex']=amp
 np.savez_compressed(CACHE/(k+'.npz'),**raw)
 return report
def pairwise(k,items,stats):
 a,b=items[True],items[False]
 assert a['selection']==b['selection'] and a['terminal']==b['terminal']
 with np.load(CACHE/(a['id']+'.npz')) as x,np.load(CACHE/(b['id']+'.npz'))as u:
  s=x['offset'];ap=x['power'].sum(axis=1);bp=u['power'].sum(axis=1)
  assert np.array_equal(s,u['offset'])
 q=ba.temporal(s*.001,ap,bp)
 # Simpler and reproducible equal-station comparison. Interpolate power in linear units only.
 for key,distance in [('5000',5000.),('5750',5750.),('5950',5950.)]:
  ix=int(np.searchsorted(s,distance));assert 0<ix<len(s)
  q['fixed_'+key+'_active_db']=db(float(np.interp(distance,s,ap)))
  q['fixed_'+key+'_blank_db']=db(float(np.interp(distance,s,bp)))
  q['fixed_'+key+'_bracket_width']=s[ix]-s[ix-1]
  q['fixed_'+key+'_bracket_active_span_db']=abs(delta(ap[ix-1],ap[ix])) if min(ap[ix-1],ap[ix])>0 else None
 tail=s>=s[-1]-50.;floor=max(max(bp[tail]),np.ptp(ap[tail]),np.ptp(bp[tail]))
 gap=delta(ap[-1],floor)
 local=gap is not None and gap>=10
 status='PARTIALLY_VALIDATED' if local else 'UNRESOLVED'
 scope={v:a[v] for v in ('scope','tier','board','bc','padding','outer','damping','h','dz','mask_radius','selection','terminal','end_um')}
 where='branch_fft_pairs.csv' if a['scope'].startswith('FFT')else 'branch_pairs.csv'
 for c in (a,b):
  stats.append(dict(id=c['id'],status=status,evidence=D.name+'/'+where,reason='同一前程接续或原生全程复核。末 50 μm 通过背景筛选不等于路径与模型已验证。'))
 return dict(case_id=k,**scope,active_id=a['id'],blank_id=b['id'],on_end_db=db(ap[-1]),blank_end_db=db(bp[-1]),local_end_floor_db=db(floor),local_margin_db=gap,local_end_pass=local,
  terminal_candidate_db=db(ap[-1]) if a['terminal'] and local and a['selection'] in ('intact','total') else None,reference_input=a['input_sha'],reference_input_blank=b['input_sha'],
  end_minus_2020_db=a['version_delta_db'],active_projection_delta_db=a['independent_projection_delta_db'],**q,status=status,absolute_board=False)
def groups(rows):
 # The unmasked input is independent of the taper radius. Re-use the same observed field trace by ID.
 rows=rows+[dict(v,mask_radius=r)for v in rows if v['board']=='Z2177' and v['selection']=='total' and v['tier']=='C' and v['mask_radius']==18 for r in (14,22)]
 for r in rows:
  if r['selection']!='total' or r['scope']=='BeamPROP_replay':continue
  look={q['selection']:q for q in rows if all(q[t]==r[t] for t in ['board','tier','active','scope','bc','padding','outer','damping','h','dz','end_um','mask_radius'])}
  if not set(look)>={'source','total','other'}:continue
  fields=[]
  for n in ('total','source','other'):
   with np.load(CACHE/(look[n]['id']+'.npz'))as v:
    if fields:assert np.array_equal(z,v['z'])
    z=v['z'];fields.append(v['receiver_complex'])
  full,near,far=fields
  err=full-(near+far)
  for length in [5750.,6000.,'exit']:
   if length=='exit' and not r['terminal']:continue
   i=-1 if length=='exit' else int(np.argmin(abs(z-r['peel']-length)))
   a,b,c=[ampmetric(x[i]) for x in fields]
   interference=float(2.*np.vdot(near[i],far[i]).real)
   yield dict(id=r['id'],source_arm=look['source']['id'],residual_arm=look['other']['id'],label=length,actual_offset_um=z[i]-r['peel'],board=r['board'],active=r['active'],tier=r['tier'],scope=r['scope'],window=r['padding'],mask_radius=r['mask_radius'],
    all_db=db(a),source_only_db=db(b),other_only_db=db(c),coherent_cross_linear=interference,full_sum_replayed_db=db(b+c+interference),complex_reconstruction_error_relative_db=delta(ampmetric(err[i]),a),split_error_abs_w=ampmetric(err[i]),
    qualified_split=bool(ampmetric(err[i])<a*.01),note='linear observation of masked input fields, propagation geometry unchanged, not a power-background subtraction')
def audit2020():
 rows=[];paths=[]
 for tag in ba.BOARDS:
  for r in ba.full(tag,True):
   rows.append(r)
   obs=read(ba.D/ba.BOARDS[tag]/'continuous_checks.csv')
   v=next(s for s in obs if s['location']=='output' and s['tier']==r['tier'])
   pts={}
   for code in ['on','off']:
    d=ba.S/v[code+'_path']
    p=ba.monitor(d,v[code+'_monitor_sha']);q=load(ba.D/ba.BOARDS[tag]/v['tier']/'projection.json')
    pts[code]=p[:,8:11].sum(axis=1)/p[0,1];pts['z']=p[:,0]-q['peel_um']
   np.savez_compressed(CACHE/f"legacy_{tag}_{v['tier']}.npz",**pts)
 table(D/'branch_2020_all.csv',rows)
def main():
 if not (D/'branch_2020_all.csv').exists():audit2020()
 rows=[];independent=[];info=[];errs=[];stats=[];paired=collections.defaultdict(dict)
 for k,d,j in list(jobs('brx_%'))+list(jobs('brn_%')):
  try:
   key=k.rsplit('_',1)[0];rec=CACHE/(k+'.json')
   if not rec.exists() or rec.stat().st_mtime_ns<Path(__file__).stat().st_mtime_ns:save(rec,decode(k,d,j))
   result=load(rec);info.append(result);paired[key][result['active']]=result
  except Exception as ex:traceback.print_exc();errs.append([k,repr(ex)])
 for key,u in paired.items():
  if len(u)<2:continue
  try:
   q=pairwise(key,u,stats)
   (independent if key.startswith('brn_')else rows).append(q)
  except Exception as ex:traceback.print_exc();errs.append([key,repr(ex)])
 table(D/'branch_individual.csv',info);table(D/'branch_pairs.csv',rows);table(D/'branch_fft_pairs.csv',independent);table(D/'branch.science.csv',stats)
 table(D/'source_decomposition.csv',list(groups(info)))
 comparison=[]
 for f in independent:
  for v in rows:
   if f['reference_input']!=v['reference_input']or f['reference_input_blank']!=v['reference_input_blank']:continue
   if f['tier']!=v['tier'] or f['board']!=v['board'] or f['selection']!=v['selection']:continue
   for section in ['fixed_5000_active_db','fixed_5750_active_db','fixed_5950_active_db','fixed_5750_blank_db'] + (['on_end_db','blank_end_db'] if abs(f['end_um']-v['end_um'])<.02 else []):
    if f[section] is None or v[section] is None:continue
    comparison.append(dict(fft=f['case_id'],bp=v['case_id'],board=v['board'],location=section,bc=v['bc'],mesh=v['h'],padding=v['padding'],outer=f['outer'],bp_db=v[section],fft_db=f[section],bp_minus_fft_db=v[section]-f[section],matched_full_input=f['selection']=='total',same_selected_input=True,absolute_valid=False))
 table(D/'branch_method_delta.csv',comparison)
 save(D/'branch_checks.json',dict(n_individual=len(info),n_paired_bp=len(rows),n_paired_fft=len(independent),errors=errs))
 print(len(info),len(rows),len(independent),errs[:3]);assert not errs
if __name__=='__main__':main()

