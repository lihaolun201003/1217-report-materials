from resume_open import R,HQ,V
import sys,shutil,json
sys.path.insert(0,str(V/'scripts'))
import exposure_check as e
from beam import BFILES
q=[];jobs={r['name']:r for r in e.cread(V/'evidence/frozen_jobs.csv') if r['series']=='exposure_checks'}
for i,t in [(530,'F'),(312,'pad'),(530,'pad'),(312,'F'),(312,'M'),(530,'M'),(312,'C'),(530,'C')]:
 c=e.geometry(i)
 h,dz,pad=e.OPTIONS[t]
 f=e.S/'extended_modes'/t/'incident.dat'
 assert f.exists()
 for active in (True,False):
  role='live' if active else 'blank'
  src=e.decks(c,t,active)
  pre=[]
  for kind in ['index','bpm']:
   name=f"{kind}_test_{i}_{t}_{role}"
   hist=jobs[name]
   assert e.sha(src)==hist['design_sha256'],name
   d=HQ/'exposure_checks'/name;d.mkdir(exist_ok=True,parents=True)
   (d/'design.ind').write_bytes(src)
   for a in BFILES:shutil.copyfile(e.BASIS/a,d/a)
   shutil.copyfile(f,d/'incident.dat')
   e.jwrite(d/'original.json',dict(history=hist,geometry=c,mode=e.sha(f),tier=t,active=active,mesh=[h,dz,pad]))
   args=['index_profile=1',f"domain_min={c['L']/2}",f"domain_max={c['L']/2}",'slice_display_mode=DISPLAY_CONTOURMAPXY'] if kind=='index' else [f'monitor_step_size={dz}']
   out=['out.ipf'] if kind=='index' else ['out.mon','out.fld']
   key='exp_'+name
   q.append(dict(id=key,lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']+args,cwd=d.relative_to(R).as_posix(),expects=out,priority=12 if len(q)<12 else 31,ram=145,threads=1,timeout=12000,deps=list(pre)))
   pre.append(key)
print(len(q))
(HQ/'exposure.queue.jsonl').write_text(''.join(json.dumps(j)+'\n' for j in q))

