"""Service-time, numerical equivalence, and load summaries. Physical convergence is a separate cohort."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import collections,statistics as st,numpy as np
D=Path(__file__).resolve().parent
P=R/'02_POWER_NORMALIZATION'
sys.path.insert(0,str(P))
from reduce_power import native as extract
FIELDS=['cpu_pct','gpu_pct','used_mib','watts','temp_C','clock_MHz','ram_available_mib','read_MBs','write_MBs']
def subset(t,a,b):
 import bisect
 return t[1][bisect.bisect_left(t[0],a):bisect.bisect_right(t[0],b)]
def resource(data):
 q={'n_samples':len(data),'power_flagged':sum(float(u['watts'])>140 for u in data if u['watts'].replace('.','').isdigit())}
 for col in FIELDS:
  g=[float(u[col]) for u in data if re.fullmatch(r'[0-9.\-]+',u[col])]
  if col=='watts':g=[v for v in g if 0<=v<=140]
  q.update({col+'_mean':st.mean(g) if g else None,col+'_peak':max(g) if g else None})
 return q
def compute():
 data=read(R/'RESOURCE_USAGE.csv');sample=([float(r['epoch']) for r in data],data)
 bad=[dict(r,reason='NVML reports power above device maximum of 140 W, exclude power only')for r in data if r['watts'].replace('.','').isdigit() and float(r['watts'])>140]
 if bad:table(D/'flagged_samples.csv',bad)
 with sqlite3.connect(A/'jobs.sqlite') as c:
  states={k:(s,json.loads(q),t,z) for k,s,q,t,z in c.execute('select id,state,spec,start,end from jobs where start is not null')}
 def count(t):
  x=[states[k][1]['cmd'][0].lower() for k in t['running'].split('|') if k in states]
  return [x.count(y) for y in ['fullwave.exe','bsimw32.exe','femsim.exe']]
 for t in data:t['loads']=count(t)
 table(D/'observed_native_occupancy.csv',[dict(time=x['time'],FullWAVE=x['loads'][0],BeamPROP=x['loads'][1],FemSIM=x['loads'][2],total=sum(x['loads']),license_seats='not metered') for x in data])
 ctx=[];raw=[];matching={};physical=[];bycohort=collections.defaultdict(list)
 pmap={u['id']:u for u in read(P/'power_by_case.csv')}
 cache=D/'rate_cache';cache.mkdir(exist_ok=True)
 for k,d,j in jobs():
  if not k.startswith(('hymix_','bench_','speed_','fp_','pn_','offset_','profile_','fw_','port_','pnx_','pref_','angf_','angz_','angb_','cplf_','pw_','quad_','p1h_','cplx_','turn741_')):continue
  if j['cmd'][0].lower() not in ['fullwave.exe','bsimw32.exe']:continue
  lg=d/'log.txt'
  l=lg.read_text(errors='replace') if lg.is_file() else ''
  def search(regex,dt=float,default=None):
   m=re.search(regex,l)
   return dt(m[1]) if m else default
  cell=search('MCells = ([.0-9]+)'); rate=search(r'MCells/sec = ([.0-9]+)')
  nt=search(r'NT=(\d+)',int)
  sim=search(r'Actual Computation Time = ([.0-9]+) min')
  init=search(r'GPU Initialization Time = .*WALL = ([.0-9]+)')
  detected='GPU Device=0' in l and 'Using GPU Enabled Code' in l
  x=subset(sample,j['start'],j['end'])
  coh=j.get('cohort','')
  row=dict(id=k,exclude_timing=j.get('exclude_timing',False),time_source=j.get('timing_provenance','observed host wall clock'),cohort=coh,backend=j['lane'],solver=search(r'SimTool: ([^\n]+)',str),version=search(r'Version:\s*([^\n]+)',str),gpu_confirmed=detected,requested_threads=j.get('threads'),profile=j.get('prefs',{}).get('kind','default'),threads_peak=j.get('threads_peak'),max_busy_threads=j.get('active_workers_max'),requested_precision=j.get('precision_requested','default'),start=j['start'],end=j['end'],wall_seconds=j['elapsed'],solver_seconds=sim*60 if sim else None,init_seconds=init*60 if init else None,mcells=cell,time_steps=nt,mcell_per_s=rate,cpu_seconds=j.get('cpu_seconds'),peak_rss=j.get('max_rss_mib'),peak_native_processes=max([sum(t['loads']) for t in x],default=None),concurrent_gpu_peak=max([sum(states.get(key,(0,{}))[1].get('lane')=='gpu' for key in t['running'].split('|')) for t in x],default=None),license_count='unknown',**resource(x),physical_admission='see science verdict',design_sha=j.get('inputs',{}).get('design.ind'),output_sha=j['outputs'].get('out.tmn',j['outputs'].get('out.mon')))
  if k in pmap:
   s=pmap[k]
   for f in ['grid_um','IL_flux_db','window_delta_db','IL_6fit_db','delta_2026_2020_db']:row[f]=s.get(f)
   if k.startswith('bench_'):matching[k]=row
  if coh and not j.get("hybrid"):
   meta=load(d/'case.json');f=cache/(k+'.json')
   if not f.exists():
    q=extract(d)
    save(f,dict(**q,digest=sha(d/'out.tmn')))
   v=load(f);assert v['digest']==row['output_sha']
   row.update(width=j['cohort_width'],grid_um=v['grid_um'],IL_flux_db=v['IL_flux_db'],plane_delta_db=v['plane_delta_db'],window_delta_db=v['window_delta_db'],input_flux=v['in6'],output_flux=v['out6'],physics_sha=meta['physics_digest'],geometry_sha=meta['geometry_digest'])
   row['lossless_diagnostic_pass']=all(abs(row[q])<.005 for q in ['IL_flux_db','window_delta_db','plane_delta_db'])
   bycohort[coh].append(row);physical.append(row)
  raw.append(row)
 for q in physical:
  key=q['physics_sha']
  cpu=next((r for r in physical if r['physics_sha']==key and r['backend']=='cpu'),None)
  match=cpu if cpu else next(r for r in physical if r['physics_sha']==key and r['backend']=='gpu')
  # Within each identical physics/precision group. Also compare with independent CPU of historical deck under explicit defaults.
  q['reference']=match['id']
  q['relative_max_io']=max(abs(q[k]/match[k]-1) for k in ['input_flux','output_flux'])
  q['delta_reference_db']=q['IL_flux_db']-match['IL_flux_db']
  q['numerically_repeatable']=q['relative_max_io']<1e-4 and abs(q['delta_reference_db'])<5e-5 and (q['backend']=='cpu' or q['gpu_confirmed'])
  q['cpu_cross_checked']=cpu is not None
  q['physical_admission']='straight diagnostics only'
 table(R/'GPU_BENCHMARK.csv',raw)
 for c,q in bycohort.items():
  n=q[0]['width'];w=min(x['start'] for x in q);z=max(x['end'] for x in q);duration=z-w
  # Detect overlap with another CPU/GPU FullWAVE cohort, keep all failed cohorts in the archive.
  other=[k for k,(state,j,jw,jz) in states.items() if j.get('cohort')!=c and j['lane']==q[0]['backend'] and j['cmd'][0].lower()=='fullwave.exe' and jw<z and (not jz or jz>w)]
  simultaneous=min(x['end'] for x in q)-max(x['start'] for x in q)
  passed=sum(bool(x['numerically_repeatable']) for x in q)
  verified=sum(bool(x['numerically_repeatable'] and x['lossless_diagnostic_pass']) for x in q)
  accepted=len(q)==n and not other and simultaneous>0 and passed==n
  ctx.append(dict(cohort=c,aligned='_aligned_' in c,backend=q[0]['backend'],physics_sha=q[0]['physics_sha'],precision=q[0]['requested_precision'],n=n,t=q[0]['requested_threads'],actual=len(q),repeatable=passed,lossless_screen=verified,cpu_reference=all(x['cpu_cross_checked'] for x in q),isolated_same_backend=not other,other_jobs='|'.join(other),overlap_s=simultaneous,cohort_eligible=accepted,grid=q[0]['grid_um'],wall_s=duration,median_task_s=st.median(x['wall_seconds'] for x in q),equivalent_per_hour=3600*passed/duration,lossless_screen_per_hour=3600*verified/duration,**resource(subset(sample,w,z))))
 table(D/'waves.csv',ctx)
 return raw,ctx,matching

