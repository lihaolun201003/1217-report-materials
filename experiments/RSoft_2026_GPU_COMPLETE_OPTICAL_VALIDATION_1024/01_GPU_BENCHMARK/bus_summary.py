"""GPU and NVML memory-activity samples. Memory busy is not a % of peak GB/s.
Keep complete sampling summaries beside the diagnostic subset with proven monitor advancement.
"""
from pathlib import Path
import sys,statistics,sqlite3,bisect,collections
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent
def lookup(epoch,times,pool,window):
 k=bisect.bisect_left(times,epoch)
 if not times:return {}
 x=min((max(k-1,0),min(k,len(times)-1)),key=lambda u:abs(times[u]-epoch))
 return pool[x]if abs(times[x]-epoch)<=window else {}
def f(v,lo=None,hi=None):
 try:n=float(v)
 except:return None
 return n if math.isfinite(n)and(lo is None or n>=lo)and(hi is None or n<=hi)else None
def pct(v,p):
 if not v:return None
 r=sorted(v);i=(len(v)-1)*p;h=int(i)
 return r[h] if h==i else r[h]+(i-h)*(r[h+1]-r[h])
def report(q):
 z=dict(n=len(q),first=q[0]['time'],last=q[-1]['time'])
 for k in ['gpu','mem','W','C','sm','MiB','cpu','host_free','gpu_width']:
  a=[t[k]for t in q if t[k]is not None]
  z.update({k+'_mean':statistics.mean(a)if a else None,k+'_max':max(a) if a else None,k+'_min':min(a) if a else None,k+'_p10':pct(a,.1),k+'_p90':pct(a,.9),k+'_n':len(a)})
 for key,val in [('gpu',90),('mem',90),('cpu',85)]:
  a=[t[key]for t in q if t[key]is not None]
  z[key+'_target_fraction']=sum(x>=val for x in a)/len(a) if a else None
 for k in ['power_cap','thermal_sw','thermal_hw','power_brake_hw']:
  z[k+'_samples']=sum(t[k]=='Active'for t in q);z[k+'_reported']=sum(t[k]in ('Active','Not Active')for t in q)
 return z
def run():
 with sqlite3.connect(A/'jobs.sqlite',timeout=15) as c:
  tasks={k:json.loads(j) for k,j in c.execute("select id,spec from jobs where lane='gpu' and start is not null")}
 census=read(A/'gpu_bus.csv');host=read(R/'RESOURCE_USAGE.csv')
 stamps=[float(t['epoch'])for t in host]
 samples=[];timeline=[];last={}
 for ln in (A/'gpu_activity.jsonl').read_text().splitlines():
  try:msg=json.loads(ln)
  except ValueError:continue
  now=msg['epoch'];cur={x['id']:x for x in msg['busy']}
  moving=[]
  for k,q in cur.items():
   if k not in last or now-pt>16:continue
   if q['tmn_time'] and last[k]['tmn_time'] and q['tmn_time']>last[k]['tmn_time'] and (not q['requested_ct'] or .03<=q['tmn_time']/q['requested_ct']<=.97):moving.append(k)
  timeline.append(now);samples.append(dict(moving=moving));pt=now;last=cur
 result=[];classes=collections.defaultdict(list);per=collections.defaultdict(list)
 for r in census:
  if not r.get('epoch') or r.get('running') is None:continue
  epoch=float(r['epoch']);system=lookup(epoch,stamps,host,1.2)
  status=lookup(epoch,timeline,samples,5.)
  names=[k for k in r['running'].split('|') if k in tasks]
  native=[k for k in names if 'fullwave' in tasks[k]['cmd'][0].lower()]
  accel=[k for k in names if k not in native];moves=[k for k in status.get('moving',[])if k in native]
  phase='mixed' if native and accel else 'fullwave'if native else 'CUDA'if accel else 'no_gpu_job'
  stage='progress' if moves else 'other_or_unobserved'
  q=dict(epoch=epoch,time=r['time'],phase=phase,stage=stage,fullwave=len(native),cuda=len(accel),progress=len(moves),gpu_width=len(names),
    gpu=f(r['gpu_pct'],0,100),mem=f(r['memory_busy_pct'],0,100),W=f(r['W'],0.,140.),C=f(r['temp_C'],0,110),sm=f(r['sm_MHz'],0,4100),MiB=f(r['used_MiB'],0,8192),
    cpu=f(system.get('cpu_pct'),0,100),host_free=f(system.get('ram_available_mib'),0),pcie_gen=r['pcie_gen'],pcie_width=r['pcie_width'],
    native_ids='|'.join(native),cuda_ids='|'.join(accel),progress_ids='|'.join(moves))
  for k in ['power_cap','thermal_sw','thermal_hw','power_brake_hw']:q[k]=r[k]
  result.append(q)
  for tag in ['all',phase,phase+'_w'+str(len(names))]:classes[tag].append(q)
  if names:classes['has_gpu_job'].append(q)
  if moves:
   for tag in ['advancing',phase+'_advancing',phase+'_advancing_w'+str(len(names))]:classes[tag].append(q)
  for k in names:
   per[k,'all'].append(q)
   if k in moves:per[k,'advancing'].append(q)
   if len(names)==1 and k in moves:per[k,'advancing_alone'].append(q)
 if not result:return
 for w in (5,15,60):
  classes['last_%smin'%w]=[q for q in result if q['epoch']>=result[-1]['epoch']-w*60]
 table(D/'bus_aligned.csv',result)
 table(D/'bus_aggregate.csv',[dict(interval=k,**report(v))for k,v in classes.items()])
 table(D/'bus_jobs.csv',[dict(id=k,subset=s,**report(v))for (k,s),v in per.items()])
 save(D/'bus_evidence.json',dict(first=result[0]['time'],last=result[-1]['time'],samples=len(result),reporting_offset_s=5,advance='Consecutive active .tmn timestamps increasing over <=16 s, latest in [3%,97%] of nominal cT. Subset only, does not define overall utilization. Per-job samples overlap when sharing GPU.',caveats='NVML memory utilization is activity time, not a fraction of theoretical bandwidth. Running IDs include host preparation, teardown and synchronization. Temperature, reason flags and watts are point samples, not guarantees between samples. Missing values retained. Values >140W excluded from power mean only.'))
 print(len(result),len(per))
if __name__=='__main__':run()
