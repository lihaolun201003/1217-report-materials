"""GPU seconds shared by the concurrently resident FullWAVE jobs.
Calibration uses measured start/end intervals, not a division by a nominal GPU process cap.
Rates are local empirical quantiles; queue additions, holds and calendar outages are excluded.
"""
from record import *
from collections import defaultdict
from bisect import bisect_left
import statistics as st
def share(tests,now):
 counts=defaultdict(int)
 for k,job in tests.items():
  a,b=job['start'],job['end']
  if not a:continue
  counts[a]+=1;counts[b or now]-=1
 union=0.;cumulative=0;active=0;prev=min(counts) if counts else now;acc={}
 for stamp,step in sorted(counts.items()):
  if active:union+=stamp-prev;cumulative+=(stamp-prev)/active
  acc[stamp]=cumulative;active+=step;prev=stamp
 assert active==0
 for v in tests.values():
  a,b=v['start'],v['end']
  v['occupancy_s']=acc[b or now]-acc[a] if a else 0.
  v['mean_residency_factor']=v['wall']/v['occupancy_s'] if v['occupancy_s'] else None
 assert abs(sum(v['occupancy_s']for v in tests.values())-union)<1e-4
 return union
def family(k):
 if k.startswith('bfit_cuda_'):return 'cuda_route_FFT'
 if k.startswith('cuop_')or(k.startswith('hymix_')and k.endswith('_fft')):return 'cuda_open_FFT'
 if k.startswith(('port_','quad_','cplf_','trwave_','axfw_','longflux_')):return 'crossing_dft'
 if k.startswith(('fw_','angf_','angz_','compact_','p1h_')):return 'overlap'
 if k.startswith(('pnx_','offset_')):return 'straight_dft'
 return 'benchmark'
def fit(tests,now):
 busy=share(tests,now);samp=[];p=[]
 workload=R/'07_COMPLETE_ROUTE_PROPAGATION/cuda_grid/workload.csv'
 cuda={r['id']:r for r in read(workload)} if workload.is_file() else {}
 def describe(v):
  # Cost is estimated cells x time steps. A startup component avoids scaling very short
  # cases to the full long-domain size. Keep setup inside the estimate.
  v['type']=family(v['id'])
  if v['id'] in cuda:
   v['precision']='complex128'
   v['weight']=float(cuda[v['id']]['fft_gcell']or 1.)
  v['band']='large' if v['ram']>2280 or v['vram']>3100 else 'medium' if v['ram']>950 else 'small'
  v['valid_sample']=v['valid'] and v['weight']>0 and v['occupancy_s']>0
  v['lt']=math.log(max(v['weight'],.01))
  v['lm']=math.log(max(v['ram'],1))
  v['effective_s_per_Gcell']=v['occupancy_s']/v['weight'] if v['valid_sample'] else None
  if v['valid_sample']:samp.append(v)
 for v in tests.values():describe(v)
 past=[v for v in samp if v['precision']=='single' and v['band']=='large']
 keys=['p25','median','p75'];tot=defaultdict(float);by={}
 for v in tests.values():
  if v['state'] not in ('NOT_STARTED','RUNNING') or not v['enabled']:continue
  def dist(b):
   return abs(b['lt']-v['lt'])+.5*abs(v['lm']-b['lm'])+(.0 if v['type']==b['type'] else 1.45)+(.0 if v['precision']==b['precision']else 1.6)+(.0 if v['band']==b['band']else .35)
  accel=v['type'].startswith('cuda')
  pool=[x for x in samp if (x['type']==v['type'] if accel else not x['type'].startswith('cuda'))]
  samples=sorted(pool,key=dist)[:12]
  if len(samples)<3:continue
  ext=sum(s['type']==v['type'] and s['precision']==v['precision'] and .5<=s['weight']/v['weight']<=2 for s in samples)
  bucket=v['type'],v['band'],v['precision']
  if bucket not in by:by[bucket]=dict(instrument=v['type'],band=v['band'],precision=v['precision'],n=0,running=0,extrapolated=0,p25_h=0.,median_h=0.,p75_h=0.)
  r=by[bucket];r['n']+=1;r['running']+=int(v['state']=='RUNNING');r['extrapolated']+=int(ext<3)
  estimate=[]
  for b in samples:
   # Carry 4 seconds of setup or at most 15% of the measured accelerator share.
   overhead=min(.15*b['occupancy_s'],4.)
   t=(b['occupancy_s']-overhead)*v['weight']/b['weight']+overhead
   # No credit for precision equivalence when the training set is sparse. The row is marked extrapolated.
   estimate.append(max(.05*t,t-v['occupancy_s']))
  rec=dict(id=v['id'],family=v['type'],band=v['band'],precision=v['precision'],priority=v['priority'],Gcell_updates=v['weight'],spent_share=v['occupancy_s'],neighbors=len(samples),local_matching=ext,extrapolated=ext<3,closest=samples[0]['id'],largest_sample=max(x['weight'] for x in samples))
  quantities=st.quantiles(estimate,n=4,method='inclusive')
  if accel:
   rec.update(Gcell_updates=None,kind='independent complex FFT, separate from electromagnetic cell updates')
   if v['id'] in cuda and cuda[v['id']]['empirical_typical_s']:
    item=cuda[v['id']];elapsed=[float(item['empirical_'+name+'_s'])for name in ['low','typical','high']]
    ratios=[b['occupancy_s']/b['wall']for b in pool if b['wall']>0]
    share_s=st.quantiles(ratios,n=4,method='inclusive')
    quantities=[max(.05*a*c,a*c-v['occupancy_s'])for a,c in zip(elapsed,share_s)]
    matches=int(item['same_n_point_count']or 0)
    r['extrapolated']+=int(matches<3)-int(ext<3)
    rec.update(fft_gcell=v['weight'],cuda_concurrency_fraction=share_s[1],cuda_empirical_wall_s=elapsed[1],local_matching=matches,extrapolated=matches<3,kind='FFT empirical low/typical/high * observed job share quantiles',input_ref='07_COMPLETE_ROUTE_PROPAGATION/cuda_grid/workload.csv')
  for z,quantity in zip(keys,quantities):
   r[z+'_h']+=quantity/3600;tot[z]+=quantity/3600;rec[z+'_s']=quantity
  p.append(rec)
 acc=[0,0,0]
 for r in sorted(p,key=lambda x:(x['priority'],x['id'])):
  for i,z in enumerate(keys):
   acc[i]+=r[z+'_s']/3600;r[z+'_cumulative_h']=acc[i]
 table(A/'gpu_occupancy_training.csv',sorted(samp,key=lambda x:x['start']))
 table(A/'gpu_service_forecast.csv',sorted(p,key=lambda x:(x['priority'],x['id'])))
 table(A/'gpu_service_bands.csv',by.values())
 count=sum(int(r['extrapolated'])for r in p)
 return dict(**tot,model='observed integral of reciprocal GPU concurrency per process; 12 nearest rate controls by log(work), log(RAM), protocol, requested precision and size. Independent FFT route forecasts use empirical time and overlap per batch. Other FFT uses same-tool observations. Extrapolated when <3 factor-of-two controls',nmodel=len(p),extrapolated=count,calibration=len(samp),scale_matched=len(p)-count,busy_h=busy/3600)
if __name__=='__main__':print('Run eta.py')

