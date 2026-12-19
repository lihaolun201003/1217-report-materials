"""Measured quantities for 2026 replicas of phase 3 and long-domain controls.
Keep registered old time windows for compatibility, plus signed power and separate six-mode traces.
Blank subtraction is not a power estimator. No estimate below the blank/drift screen is reported as XT.
"""
from pathlib import Path
import collections,sys,traceback
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
D=Path(__file__).resolve().parent
def positions(txt):
 a=re.findall(r'(?m)^time_monitor[ \t]+(\d+)([\s\S]*?)end time_monitor',txt)
 return [dict(re.findall(r'([\w.]+)\s*=\s*(.*)',x)) for i,x in a]
def decode(d,m):
 txt=(d/'design.ind').read_text()
 mon=positions(txt)
 assert len(mon)==int(m['monitor_count'])
 log=(d/'log.txt').read_text(errors='replace')
 assert all(k in log for k in ['Using GPU Enabled Code','GPU Device=0','Actual Computation Time'])
 with (d/'out.tmn').open() as f:
  ids,types,ci=[[int(x)for x in f.readline().split(':')[1].split()]for _ in range(3)]
  a=np.loadtxt(f,ndmin=2)
 t=a[:,0]
 assert len(t)>100 and abs(t[-1]-float(m['stop_ct_um']))<.7 and a.shape[1]==len(ids)+1 and np.isfinite(a).all() and np.all(np.diff(t)>0)
 assert len(set(ids))==len(ids)
 q={}
 for k,(i,kind) in enumerate(zip(ids,types),1):
  u=mon[i-1]
  assert kind==int(u['monitoroutputmask']) and kind in [128,1024],(i,kind,u)
  v=np.sign(a[:,k])*a[:,k]**2 if kind==128 else a[:,k]**2
  q[str(i)]=[float(np.mean(v[(t>=b*t[-1])&(t<c*t[-1])]))for b,c in [(.82,1.001),(.65,.82)]]
 waves=[dict(n=i,x=float(f.get('begin.x',0)),z=float(f['begin.z']),phi=float(f.get('phi',0)),width=float(f['begin.width'])) for i,f in enumerate(mon,1)]
 return dict(meas=q,coords=waves,n=int(len(t)),ct=t[-1],dt=float(np.median(np.diff(t))),n_scalars=len(ids),n_field_exports=len(list(d.glob('out_m*_f*_ey.dat'))),sha=sha(d/'out.tmn'))
def get(data,keys):
 return np.array([data['meas'][str(k)] for k in keys]).sum(axis=0)
def aratio(data,out,pin):
 ps=get(data,pin)
 return get(data,out)/ps if np.min(ps)>0 else np.full(2,np.nan)
def evaluate(base,active,blank,name,plane,scope,out,pin):
 item=dict(**base,port=name,plane=plane,scope=scope,output_ids='|'.join(map(str,out)),input_ids='|'.join(map(str,pin)))
 p=aratio(active,out,pin);c=aratio(blank,out,pin)
 tip=active['coords'][out[0]-1]
 sep=math.radians(base['angle_deg'])
 dist=math.hypot(tip['x'],tip['z'])
 # Placement from the deck. Exact for an unshifted crossing via origin. Also apply independent geometry check on translated cases.
 clear=dist*math.sin(sep)-.5*tip['width']*abs(math.cos(sep))-3.5
 item.update(z_um=tip['z'],x_um=tip['x'],phi_deg=tip['phi'],distance_from_origin_um=dist,radial_clearance_um=clear,
              input_min=float(min(np.min(get(v,pin)) for v in [active,blank])),input_late=get(active,pin)[0],input_blank_late=get(blank,pin)[0],
              absolute_xt_db=None,terminal_status='UNRESOLVED',status='invalid_input')
 if not np.isfinite(np.r_[p,c]).all():return item
 item.update(pair_tail=p[0],blank_tail=c[0],pair_previous=p[1],blank_previous=c[1],pair_raw_db=db(p[0]),blank_raw_db=db(c[0]))
 if min(np.r_[p,c])<0:item['status']='signed_flux_only';return item
 if name=='P2':
  if min(*p,*c)<=0:return item
  il=-db(p[0]/c[0])
  item.update(excess_db=il,window_drift_db=abs(il+db(p[1]/c[1])),status='relative_only')
 else:
  floor=max(c[0],abs(c[1]-c[0]),abs(p[1]-p[0]))
  if name=='P1-':floor=max(abs(c[1]-c[0]),abs(p[1]-p[0]),c[0])
  margin=db(p[0]/floor) if floor>0 else None
  good=bool(margin is not None and margin>=10 and clear>0 and item['input_min']>=.01 and scope!='flux')
  item.update(raw_margin_db=margin,observed_floor_db=db(floor),detection_threshold_db=db(10*floor),conditional_candidate_db=db(p[0]) if good else None,status='conditional_screen_only' if good else 'UNRESOLVED')
 if item['input_min']<.01:item['status']='invalid_input'
 if clear<=0:item['status']='aperture_requires_geometry_review'
 return item
def compare(base,p,c):
 out=[]
 if base['series']=='compact':
  for scope,q,b in [('fund',[4],[2]),('flux',[5],[3]),('two_m00_m01',[6,7],[8,9]),('TM',[12],[10]),('odd_receiving_TM_launch',[13],[10])]:
   out.append(evaluate(base,p,c,'P2',1,scope,q,b))
  return out
 for j in range(3):
  for name,num in [('P2',1),('P3',3),('P4',5),('P1-',7)]:
   for off,kind in enumerate(['fund','flux']):
    out.append(evaluate(base,p,c,name,j,kind,[10*j+num+off],[10*j+9+off]))
 for name,start in [('P2',31),('P3',37),('P4',43),('P1-',55)]:
  out.append(evaluate(base,p,c,name,1,'six_relative',list(range(start,start+6)),list(range(49,55))))
 if p['n_scalars']==64:
  out.append(evaluate(base,p,c,'P4_launch',-1,'fund',[63],[61]))
  out.append(evaluate(base,p,c,'P4_launch',-1,'flux',[64],[62]))
 return out
def bpm(d,m):
 with (d/'out.mon').open()as f:
  hdr=[f.readline().strip().split(':')for i in range(5)]
  assert [q[0] for q in hdr]==['Monitor #','Monitor Path','Monitor Type','Monitor Tilt','Monitor Mode']
  assert hdr[1][1].split()=='1 0 1 1 2 2 2'.split()
  assert hdr[2][1].split()==['FILE_POWER','TOTAL_POWER']+['FILE_POWER']*5
  a=np.loadtxt(f,ndmin=2)
 assert a.shape[1]==8 and len(a)>20 and np.all(np.diff(a[:,0])>0) and np.isfinite(a).all()
 # MONITOR_FILE_POWER in this design stores the native power column.
 return dict(z=a[:,0].tolist(),P1=a[:,1].tolist(),Psum=a[:,2].tolist(),P3=a[:,[1,3,4]].sum(axis=1).tolist(),side=a[:,5:8].sum(axis=1).tolist(),sha=sha(d/'out.mon'))
def bpmpair(v,a,b):
 assert a['z']==b['z']
 out=[]
 for ii in [-1,-2,-3]:
  for name,ix in [('fund','P1'),('guided_three','P3'),('total','Psum'),('other_arm','side')]:
   p0='P3' if ix=='side' else ix
   pair=a[ix][ii]/a[p0][0];blank=b[ix][ii]/b[p0][0]
   out.append(dict(**v,scope=name,z_um=a['z'][ii],input=a[p0][0],blank_input=b[p0][0],pair_norm=pair,blank_norm=blank,relative_il_db= -db(pair/blank) if min(pair,blank)>0 and ix!='side' else None,side_margin_db=db(pair/blank) if min(pair,blank)>0 and ix=='side' else None,status='scalar_forward_diagnostic',source_verified=False,source_scope='legacy local-only launch; emitted modal content assessed at first plane, file-source equivalence not established'))
 return out
def main():
 cache=D/'controls_cache';cache.mkdir(exist_ok=True)
 objects={};issues=[];index=[];stats=[];bw=[];fw=[];summary=[]
 original=read(D/'migration_ledger.csv');revised=read(D/'launch_revision.csv') if (D/'launch_revision.csv').is_file() else []
 raw_roles={(u['source'],u['case_id'],u['role']):u for part in ['P3','P4']for u in read(D/'reconstructed'/(part+'_roles.csv'))}
 external={};replaced={u['old_task']for u in revised if u['old_task']==u['task']}
 original=[r for r in original if r['task'] not in replaced]
 for row in original+revised:
  if row['task'].startswith(('fw_','p1h_z_')):
   u=raw_roles[row['source'],row['case_id'],row['role']]
   if 'gl_design_sha'in row:check=row['gl_design_sha']
   else:
    header=b'fdtd_gpu = 1\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\nfdtd_float = 1\n'
    check=hashlib.sha256(header+(D/'reconstructed'/u['relative_ind']).read_bytes()).hexdigest()
   external[row['task']]=dict(**u,registered_2026_sha=check,launch_scope='global_and_local' if 'gl_design_sha' in row else 'legacy_local')
 for k,d,j in jobs():
  if not k.startswith(('angf_','angz_','angb_','compact_')) and k not in external:continue
  if d.parent not in [D/'roles',D/'declared'] and k not in external:continue
  try:
   m=external[k] if k in external else load(d/'meta.json');file=cache/(k+'.json');is_bp=k.startswith('angb_')
   assert sha(d/'design.ind')==m['registered_2026_sha']
   if not file.exists() or file.stat().st_mtime_ns<Path(__file__).stat().st_mtime_ns:save(file,bpm(d,m) if is_bp else decode(d,m))
   data=load(file)
   assert data['sha']==j['outputs']['out.mon' if is_bp else 'out.tmn']
   objects[k]=(m,data)
   index.append(dict(id=k,declared_source=m.get('launch_scope','legacy_local'),design_sha=m['registered_2026_sha'],case=m.get('case_id',m.get('label')),role=m['role'],grid=m.get('dx_um',m.get('grid_size')),angle=m['angle_deg'],sha=data['sha'],elapsed=j['elapsed'],nsamples=data.get('n',len(data.get('z',[]))),scalars=data.get('n_scalars'),exports=data.get('n_field_exports')))
  except Exception as exc:issues.append(dict(id=k,error=repr(exc)));traceback.print_exc()
 mappings=collections.defaultdict(dict)
 for v in original:
  if v['task'] in objects:mappings[(v['source'],v['case_id'])][v['role']]=v['task']
 for v in revised:
  if v['task'] in objects:mappings[(v['source']+'_GL',v['case_id'])][v['role']]=v['task']
 for k,(m,data) in objects.items():
  if not k.startswith('compact_') or m['role']!='pair':continue
  mappings[('compact',k)]={'pair':k,'control':'compact_a90_g10_ref_tm'}
 for (series,name),vv in mappings.items():
  if set(vv)!={'pair','control'} or not all(k in objects for k in vv.values()):continue
  try:
   m,p=objects[vv['pair']];_,c=objects[vv['control']]
   base=dict(series=series,launch_scope=m.get('launch_scope','legacy_local'),case_id=name,angle_deg=float(m['angle_deg']),h_um=float(m.get('dx_um')or m.get('grid_size')or next(r['h']for r in read(D/'migration_ledger.csv')if r['task']==vv['pair'])),control=vv['control'],pair=vv['pair'],signal=m.get('signal',m.get('condition_scope','compact')),primary_basis=m.get('launch_type',''),half_y=m.get('half_y',''),ct=m.get('stop_ct_um',''))
   verdict='PARTIALLY_VALIDATED'
   if vv['pair'].startswith('angb_'):
    bw.extend(bpmpair(base,p,c))
   else:
    q=compare(base,p,c);fw.extend(q)
    keep=[r for r in q if r['scope']=='fund' and r['port']=='P2']
    il=[r['excess_db']for r in keep if r.get('excess_db') is not None]
    span=float(np.ptp(il)) if len(il)==3 else None
    minpin=min(r['input_min']for r in keep)
    gate=bool(len(il)==3 and span<=.005 and minpin>=.01 and all(a['status']=='relative_only' and a['window_drift_db']<=.005 for a in keep) and m.get('clear_all_apertures')=='True')
    if not gate:verdict='UNCONVERGED' if series!='compact' else 'PARTIALLY_VALIDATED'
    summ=dict(**base,minimum_fund_input=minpin,P2_span_db=span,clear_all=m.get('clear_all_apertures'),clear_modal=m.get('clear_modal_apertures'),full_three_plane_relative_gate=gate,absolute_xt_admitted=False)
    for r in q:
     if r['plane']!=1 or r['scope'] not in ('fund','six_relative','TM'):continue
     key=r['port']+'_'+r['scope']
     for field in ('excess_db','window_drift_db','raw_margin_db','conditional_candidate_db','status'):
      if field in r:summ[key+'_'+field]=r.get(field)
    summary.append(summ)
   for k in vv.values():
    if k not in external:stats.append(dict(id=k,status=verdict,evidence=D.name+('/bp_wide.csv' if k.startswith('angb_') else '/roles_summary.csv'),reason='同协议匹配参考和时间窗。孔径、矢量模功率及网格另审，禁止做绝对串扰。'))
  except Exception as exc:issues.append(dict(id=name,error=repr(exc)));traceback.print_exc()
 table(D/'role_index.csv',index);table(D/'roles.science.csv',stats);table(D/'roles_summary.csv',summary);table(D/'roles_ports.csv',fw);table(D/'bp_wide.csv',bw)
 save(D/'roles_checks.json',dict(decoded=len(objects),fw_pairs=len(summary),bpm_observations=len(bw),issues=issues))
 print(len(objects),len(summary),len(bw),issues[:4]);assert not issues
if __name__=='__main__':main()
