from record import *
import statistics as st
def update(raw,ctx,pairs):
 d=Path(__file__).resolve().parent
 batch=[r for r in ctx if '_xbench_'in r['cohort']]
 if not batch:return
 table(d/'size_waves.csv',batch)
 analysis=[];opts={}
 for tag in ('M','L'):
  for prec in ('single','double'):
   group=[r for r in batch if r['precision']==prec and '_xbench_'+tag+'_' in r['cohort']]
   outcomes={}
   for w in (1,2,3,4):
    data=[r for r in group if r['backend']=='gpu' and r['n']==w and r['cohort_eligible'] and r['actual']==r['lossless_screen']]
    if not data:continue
    rates=[r['lossless_screen_per_hour']for r in data]
    row=dict(size=tag,grid=data[0]['grid'],precision=prec,width=w,valid_reps=len(data),n=sum(x['actual']for x in data),
      median_h=st.median(rates),min_h=min(rates),max_h=max(rates),gpu_mean=st.mean(x['gpu_pct_mean']for x in data if x['gpu_pct_mean'] is not None),
      cpu_check=all(q['cpu_reference']for q in data),physics_sha=data[0]['physics_sha'],cohorts='|'.join(x['cohort']for x in data))
    analysis.append(row);outcomes[w]=row
   if prec=='single' and all(w in outcomes and outcomes[w]['valid_reps']>=2 for w in (1,2)):
    values=[r for r in outcomes.values() if r['valid_reps']>=2]
    best=max(values,key=lambda x:x['median_h'])
    opts[tag]=dict(chosen=best['width'],median_h=best['median_h'],cpu_checked=all(x['cpu_check']for x in values),tested=[x['width']for x in values],
      classes='M 9–17 MCells; L 17–30 MCells',basis='same-device separated FDTD, two verified batches each; independent CPU work active')
 table(d/'size_scaling.csv',analysis)
 table(d/'size_speedup.csv',[r for r in pairs if '_xbench_' in r.get('cpu','')])
 save(A/'size_policy.json',dict(updated=time.time(),proposals=opts))

