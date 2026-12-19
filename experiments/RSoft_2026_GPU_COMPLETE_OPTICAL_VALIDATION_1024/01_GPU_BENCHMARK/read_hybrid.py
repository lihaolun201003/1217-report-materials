"""Compare elapsed time for paired work at identical precision. Independently recompute gates."""
from metrics import *
def main():
 lock=load(D/'hybrid_lock.json')
 assert lock['digest']==sha(D/'hybrid_plan.csv')
 refs=read(D/'hybrid_plan.csv')
 native={};obs={};groups=[];pairs=[];science=[];summary=[]
 q=read(R/'RESOURCE_USAGE.csv');sample=([float(r['epoch'])for r in q],q)
 with sqlite3.connect(A/'jobs.sqlite',timeout=25)as c:
  tasks={k:(s,t,z,json.loads(m),json.loads(d or '{}'))for k,s,t,z,m,d in c.execute("select id,state,start,end,spec,details from jobs where (lane='gpu' or id glob 'speed_cpu_xbench*') and start is not null")}
 def complete(k):return k in tasks and tasks[k][0]=='COMPLETED'
 def root(k):return R/tasks[k][3]['cwd']
 def gate(k):
  if k in native:return native[k]
  d=root(k);j=tasks[k][4];dat=extract(d)
  q=load(d/'case.json')
  cpu=next((i for i in tasks if i.startswith('speed_cpu_xbench') and complete(i) and load(root(i)/'case.json')['physics_digest']==q['physics_digest']),None)
  if not cpu:
   ref_key=next(r['native_control']for r in refs if k in (r['native'],r['native_control']))
   if not complete(ref_key):return None
  else:ref_key=cpu
  ref=extract(root(ref_key));abs_flux=max(abs(dat[x]/ref[x]-1)for x in ['in6','out6']);change=abs(dat['IL_flux_db']-ref['IL_flux_db'])
  err=max(abs(dat[x])for x in ['IL_flux_db','plane_delta_db','window_delta_db'])
  f=(d/'log.txt').read_text(errors='replace')
  ok=err<.005 and abs_flux<1.e-4 and change<5.e-5 and 'GPU Device=0'in f and 'Using GPU Enabled Code'in f and not j.get('exclude_timing',False)
  native[k]=dict(native_pass=ok,comparand=ref_key,cpu_checked=cpu is not None,grid=q['grid'],native_error_db=err,native_relative=abs_flux,native_IL_change=change,native_sha=sha(d/'design.ind'))
  return native[k]
 def span(names):
  t=min(tasks[k][1]for k in names);z=max(tasks[k][2]for k in names)
  outsider=[k for k,(_,a,b,s,j)in tasks.items()if s['lane']=='gpu'and k not in names and a<z and (b is None or b>t)]
  both=min(tasks[k][2]for k in names)-max(tasks[k][1]for k in names)
  share=both/min(tasks[k][2]-tasks[k][1]for k in names)
  return dict(start=t,end=z,wall=z-t,overlap=both,simultaneous_fraction=share,other='|'.join(outsider),timing_gate=not outsider and share>=.5,**resource(subset(sample,t,z)))
 for row in refs:
  k=row['cuda'];f=row['native'] or row['native_control'];mode=bool(row['native'])
  if not(complete(k) and complete(f)):continue
  g=gate(f)
  if g is None:continue
  assert g['native_sha']==row['control_sha']
  d=root(k);a=load(d/'receipt.json');proof=load(d/'device.json')
  assert sha(d/'parameters.json')==row['cfg_sha']
  timing=span([k,f] if mode else [k]);solo={} if mode else span([f])
  tr=timing['wall']+solo.get('wall',0.)
  tech=g['native_pass'] and a['cpu_xcheck'] and row['script_sha']==proof['source_sha'] and not tasks[k][4].get('exclude_timing')
  eligible=bool(tech and timing['timing_gate'] and solo.get('timing_gate',True))
  info=dict(group=row['key'],level=row['level'],rep=int(row['rep']),mode='mixed' if mode else 'serial',cuda=k,fdtd=f,
    valid=eligible,arithmetic=bool(tech),elapsed_total_s=tr,work_pairs_per_hour=3600/tr if eligible else None,
    fdtd_elapsed=tasks[f][2]-tasks[f][1],cuda_elapsed=tasks[k][2]-tasks[k][1],cuda_field_L2=a['end_field_relative_L2'],cuda_modal=a['max_abs_modal_complex_diff'],
    cuda_correct=a['cpu_xcheck'],cuda_cpu_sha=a['cpu_sha'],cuda_setup=proof['setup_s'],cuda_runtime=load(d/'answer.json')['runtime_s'],
    gpu_fw_alone=solo.get('gpu_pct_mean'),**g,**timing)
  groups.append(info)
  for task in [k]+([f]if mode else []):
   science.append(dict(id=task,status='PARTIALLY_VALIDATED'if tech else 'UNCONVERGED',reason='同一离散任务的独立 CUDA 算术与 FullWAVE 无损相对功率检验，CPU 参照和重叠时段另列。',evidence='01_GPU_BENCHMARK/hybrid_observed.csv'))
  obs[row['level'],row['rep'],mode]=info
 for tag in ['M','L']:
  select=[]
  for rep in ['1','2']:
   m=obs.get((tag,rep,True));s=obs.get((tag,rep,False))
   if not m or not s:continue
   assert s['native_sha']==m['native_sha'] and s['cuda_cpu_sha']==m['cuda_cpu_sha']
   ok=m['valid'] and s['valid']
   gain=s['elapsed_total_s']/m['elapsed_total_s']
   pairs.append(dict(level=tag,rep=rep,admissible=ok,cpu_checked=m['cpu_checked'] and s['cpu_checked'],serial_total=s['elapsed_total_s'],mixed_total=m['elapsed_total_s'],
    serial_pairs_h=s['work_pairs_per_hour'],mixed_pairs_h=m['work_pairs_per_hour'],throughput_ratio=gain if ok else None,fdtd_cost_ratio=m['fdtd_elapsed']/s['fdtd_elapsed'],
    fft_cost_ratio=m['cuda_elapsed']/s['cuda_elapsed'],overlap_s=m['overlap'],overlap_fraction=m['simultaneous_fraction'],gpu_mixed=m['gpu_pct_mean'],gpu_solo_fft=s['gpu_pct_mean'],
    gpu_solo_fdtd=s['gpu_fw_alone'],cpu_mixed=m['cpu_pct_mean'],cpu_solo_fft=s['cpu_pct_mean'],grid=m['grid'],source=m['group'],control=s['group']))
   if ok:select.append(pairs[-1])
  if select:
   val=[p['throughput_ratio']for p in select]
   admit=all(p['cpu_checked']for p in select) and len(select)>=2
   rates=[float(q['median_h'])for q in read(D/'size_scaling.csv')if q['size']==tag and q['precision']=='single'and q['cpu_check']=='True' and int(q['valid_reps'])>0]
   # Compare against the fastest *already observed* equal-work native throughput, not only a serial baseline.
   adjusted=[]
   if rates:
    for item in select:
     r=obs[tag,item['rep'],False]
     adjusted.append((r['cuda_elapsed']+3600/max(rates))/item['mixed_total'])
   promote=bool(admit and adjusted and st.median(adjusted)>1.04 and min(adjusted)>1.0)
   summary.append(dict(level=tag,fastest_native_h=max(rates) if rates else None,ratio_vs_best_observed=st.median(adjusted)if adjusted else None,worst_vs_best_observed=min(adjusted)if adjusted else None,prefer_cuda_partner=promote,n=len(select),fully_checked=admit,median_speedup=st.median(val),worst_speedup=min(val),parallel_recommended=admit and st.median(val)>1.05 and min(val)>1.0,
    scope='same workload class, no extrapolation to >30M, including initialization and output transfer'))
 table(D/'hybrid_observed.csv',groups);table(D/'hybrid_pairs.csv',pairs);table(D/'hybrid_summary.csv',summary)
 table(D/'hybrid.science.csv',science)
 save(A/'hybrid_policy.json',dict(at=time.time(),data=summary,conditional=True))
 print('groups',len(groups),'pairs',len(pairs),summary)
if __name__=='__main__':main()
