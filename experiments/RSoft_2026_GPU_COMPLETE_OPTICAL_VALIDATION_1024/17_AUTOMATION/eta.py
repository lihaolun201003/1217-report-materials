"""Mixed-work queue ETA, no assignment of zero time to unknown workloads.
Report IQR across measured throughput, not a confidence interval. One calibration per solver family."""
from record import *
import occupancy
from collections import defaultdict,Counter
import statistics as st
def number(v):return float(v) if v not in ('',None) else None
def classify(k,spec,book):
 d=R/spec['cwd'];lane=spec['lane'];cmd=spec['cmd'][0].lower()
 if k in book:
  r=book[k];n=number(r['m_equivalent_steps'] or r['fft_m_equivalent_steps'])
  if n and n>0:return lane+'_'+r['model'],n
 if lane=='gpu'and k.startswith('bfit_cuda_'):
  return 'gpu_complex128_FFT_wall_s',number(fftwork.get(k,{}).get('empirical_typical_s'))or 1.
 if lane=='gpu'and cmd!='fullwave.exe':return 'gpu_open_boundary_FFT',1.
 if cmd=='fullwave.exe':
  if 'index_profile=1' in spec['cmd']:return 'index_slice',1.
  # Estimate the number of cell updates from the planned deck. Never call a predicted value an actual grid size.
  try:
   f=d/'design.ind';text=f.read_text(errors='ignore')
   vals={a:float(b)for a,b in re.findall(r'(?m)^([a-z0-9_]+)\s*=\s*([-+0-9.eE]+)\s*$',text) if b not in ('.','e','E','+','-')}
   h=vals['grid_size'];P=vals.get('fdtd_pml_width_x',2);z=vals.get('fdtd_pml_width_z',2)
   ny=1 if 'FDTD_BC_SYMMETRIC' in text or 'FDTD_BC_ANTISYMMETRIC' in text else 2
   cells=(1+(vals['boundary_max']-vals['boundary_min']+2*P)/h)*(1+(vals['boundary_max_y']-vals['boundary_min_y']+ny*vals.get('fdtd_pml_width_y',2))/vals.get('grid_size_y',h))*(1+(vals['domain_max']-vals['domain_min']+2*z)/vals.get('step_size',h))
   auto={.24:.109167,.2:.109167,.18:.081875,.16:.081875,.15:.081875,.14:.0655,.12:.0655,.10:.0545833,.08:.0409375}
   steps=vals['fdtd_stop_time']/vals.get('fdtd_time_step',auto.get(round(h,5),h*.515))
   cost=cells*steps*1e-9
   family='branch' if k.startswith(('port_','quad_','trwave_','longflux_','axfw_','cplf_')) else 'crossing' if k.startswith(('fw_','angf_','compact_')) else 'planes' if k.startswith(('pnx_','offset_')) else 'straight'
   if lane=='cpu':family='T'+str(spec.get('threads',1))
   return lane+'_FDTD_'+family,cost
  except Exception:return lane+'_FDTD_unknown',1.
 if cmd=='femsim.exe':return 'fem',max(1,(spec.get('ram',650)/450)**1.16)
 if cmd=='bsimw32.exe':
  if 'index_profile=1' in spec['cmd']:return 'index_slice',1.
  if k.startswith(('exp_','cp_','exit_','turn741_','angb_','brx_','bridge_','p8_','p1h_','board_')):
   try:
    content=(d/'design.ind').read_text(errors='ignore')
    vals={a:float(b)for a,b in re.findall(r'(?m)^([a-z0-9_]+)\s*=\s*([-+0-9.eE]+)\s*$',content) if b not in ('.','e','E','+','-')}
    z=[float(x) for x in re.findall(r'(?:begin|end)\.z\s*=\s*([-+0-9.eE]+)',content)]
    cells=(1+(vals['boundary_max']-vals['boundary_min'])/vals['grid_size'])*(1+(vals['boundary_max_y']-vals['boundary_min_y'])/vals.get('grid_size_y',vals['grid_size']))
    for a in spec['cmd']:
     if a.startswith(('domain_min=','domain_max=','step_size=')):
      tag,value=a.split('=',1);vals[tag]=float(value)
    zlength=vals.get('domain_max',max(z))-vals.get('domain_min',min(z))
    work=cells*zlength/vals['step_size']*1e-6
    if work>0:
     band='local' if work<40 else 'middle' if work<600 else 'extended'
     return 'multiguide_BPM_Msteps_'+band,work
   except Exception:pass
   return 'multiguide_BPM_unscaled',1.
  return 'other_BPM',1.
 if lane=='num':return ('open' if k.startswith('open_') else 'num_'+k.split('_')[0]),1.
 return 'post',1.
fftwork={}
def compute():
 global fftwork
 fftbook=R/'07_COMPLETE_ROUTE_PROPAGATION/cuda_grid/workload.csv'
 fftwork={r['id']:r for r in read(fftbook)} if fftbook.exists()else {}
 bp=R/'06_SPATIAL_BEND_CONVERGENCE/dispatcher_costs.csv'
 book={r['id']:r for r in read(bp)} if bp.exists() else {}
 q=defaultdict(list);gpu_tests={};start=time.time();caps=load(A/'capacity.json')
 if (A/'throughput_policy.json').exists():
  choice=load(A/'throughput_policy.json')
  if choice.get('qualified') and caps.get('adaptive_gpu',True):caps['gpu']=choice['gpu']
 with sqlite3.connect(A/'jobs.sqlite',timeout=25) as db:
  for k,state,spec,t,z,det,prio in db.execute("select id,state,spec,start,end,details,priority from jobs"):
   j=json.loads(spec);lane=j['lane'];o=json.loads(det or '{}');family,weight=classify(k,j,book)
   wall=(z or start)-t if t else 0
   enabled=not any(k.startswith(p) for p in caps.get('block',[]))
   if state!='NOT_STARTED':enabled=True
   q[lane,family].append(dict(id=k,state=state,weight=weight,wall=wall,enabled=enabled,threads=j.get('threads',1),valid=(not o.get('exclude_timing') and state=='COMPLETED' and wall>.1 and not k.startswith(('bpm_pool','profile_')) and (j.get('threads',1)==1 or 'FDTD' in family))))
   if lane=='gpu':
    gpu_tests[k]=dict(q[lane,family][-1],start=t,end=z,ram=j.get('ram',250),vram=j.get('vram',450),priority=prio,precision=j.get('precision_requested','single'))
  for k,v in book.items():
   if v['stage']=='RESERVE' and v['lane'] in caps:
    q[v['lane'],'RESERVE_'+v['model']].append(dict(id=k,state='RESERVE',weight=number(v['m_equivalent_steps'] or v['fft_m_equivalent_steps']) or 1.,wall=0,enabled=False,valid=False))
 family_rows=[];by={}
 for (lane,fam),data in q.items():
  sampler=q.get((lane,lane+'_'+fam.split('_',1)[-1]),data) if fam.startswith('RESERVE_') else data
  rates=sorted(v['wall']/v['weight'] for v in sampler if v['valid'])
  waiting=[r for r in data if r['state'] in ('RUNNING','NOT_STARTED','RESERVE')]
  info=dict(queue=lane,family=fam,n=len(data),running=sum(x['state']=='RUNNING'for x in data),unfinished=len(waiting),enabled=sum(x['enabled']for x in waiting),weighted_pending=sum(x['weight']for x in waiting),training=len(rates))
  known=len(rates)>=3
  if known:
   v=st.quantiles(rates,n=4,method='inclusive')
   for i,z in enumerate(['p25','median','p75']):
    info[z+'_rate_s']=v[i]
    info[z+'_proc_h']=sum(max(w['weight']*v[i]-w['wall'],.05*v[i]*w['weight']) for w in waiting if w['enabled'] or fam.startswith('RESERVE_'))/3600.
  family_rows.append(info)
 for lane in ('cpu','gpu','num','post'):
  a=[r for r in family_rows if r['queue']==lane and not r['family'].startswith('RESERVE_')]
  n=sum(r['enabled'] for r in a)
  by[lane]=dict(wait=n,nmodel=sum(r['enabled']for r in a if 'median_proc_h'in r),limit=caps[lane],**{key:sum(r.get(key+'_proc_h',0)for r in a)/max(caps[lane],1) for key in ('p25','median','p75')})
 estimate=occupancy.fit(gpu_tests,start)
 if estimate['nmodel']:
  by['gpu']['nominal_slot_model_h']=by['gpu']['median']
  by['gpu'].update(estimate)
 table(A/'time_models.csv',family_rows);save(A/'eta.json',dict(generated=time.time(),queues=by,elapsed=time.time()-start))
 print(by)
if __name__=='__main__':compute()

