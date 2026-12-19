"""Exact migration of frozen four angles, then h=0.08 and integer angle extension. Only local field copies are hard-linked."""
from pathlib import Path
import hashlib,sys,os,shutil,json,csv,math
R=Path(__file__).resolve().parents[1];HQ=Path(__file__).resolve().parent
E=Path.home()/'HISTORICAL_ROOT/1217-report-materials/experiments'
H=E/'RSoft_CROSSING_ANGLE_CONVERGENCE';P=R.parent/'experiments/RSoft_OPTICAL_VALIDATION_PHASE3'
sys.path.insert(0,str(H/'04_mesh_convergence'))
import p0_run as p
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def basis():
 a=HQ/'mode';a.mkdir(exist_ok=True)
 for f in (P/'00_baseline_audit/orthogonal_reference_fields').glob('mode_*'):
  dest=a/f.name
  if not dest.exists():shutil.copyfile(f,dest)
  assert sha(dest)==sha(f)
 assert len(list(a.glob('mode_*')))==36
 return a
def create(angle,h,pair,g,prefix='same',priority=20,precision=1,extra='',override=None,extra_meta=None,dep=None):
 name=f'{prefix}_a{angle:g}_g{h:.2f}_'+('pair' if pair else 'control')
 d=HQ/'jobs'/name;d.mkdir(exist_ok=True,parents=True)
 original=p.design_for(angle,h,pair) if override is None else override
 for f in g.glob('mode_*'):
  tgt=d/f.name
  if not tgt.exists():os.link(f,tgt)
 origsha=hashlib.sha256(original).hexdigest()
 key=(p.case_name(angle,h),'pair' if pair else 'control')
 old={ (x['case_id'],x['variant']):x['input_sha256'] for x in csv.DictReader((H/'04_mesh_convergence/p0_native_attempts.csv').open(encoding='utf-8-sig')) if x['status']=='success'}
 if key in old and prefix=='same':assert old[key]==origsha,(key,origsha,old[key])
 data=(f'fdtd_gpu = 1\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\nfdtd_float = {precision}\n'+extra).encode()+original
 ind=d/'design.ind'
 if not ind.exists():ind.write_bytes(data)
 assert sha(ind)==hashlib.sha256(data).hexdigest()
 meta=dict(angle_deg=angle,h=h,pair=pair,series=prefix,original_sha256=origsha,previous_input_match=old.get(key)==origsha,stop=150,planes=[8.,10.,12.],x=18.,z=18.,y=10.,pml=2.,half=True,precision=precision)
 if extra_meta:meta.update(extra_meta)
 (d/'meta.json').write_text(json.dumps(meta,indent=2))
 ram,vram=estimate(meta)
 return dict(id='fw_'+name,lane='gpu',cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],cwd=d.relative_to(R).as_posix(),expects=['out.tmn','log.txt','out.txt'],priority=priority,threads=1,ram=ram,vram=vram,timeout=14000,deps=dep or [],precision_requested='single' if precision else 'double',gpu_limit=1 if h<=.10 else 2)
def estimate(m):
 h=m['h'];k=m['pml']
 cells=(2*(m['x']+k)/h+1)*(2*(m['z']+k)/h+1)*((m['y']+k)/h+1)*(1 if m['half'] else 2)
 mult=1 if m['precision'] else 1.88
 return 200+round(cells*mult*65/2**20),300+round(cells*mult*90/2**20)
def save(jobs,label,ready=True):
 f=HQ/(label+('.queue.jsonl' if ready else '.pending.jsonl'))
 tmp=f.with_suffix('.tmp');tmp.write_text(''.join(json.dumps(x)+'\n' for x in jobs)); tmp.replace(f)
 print(f.name,len(jobs),max(j['ram'] for j in jobs),max(j['vram'] for j in jobs))
def main():
 g=basis();jobs=[]
 for i,(a,h) in enumerate([(60,.18),(45,.18),(90,.18),(75,.18),(45,.10),(75,.10),(90,.10),(60,.10),(45,.08),(75,.08),(90,.08),(60,.08)]):
  for j,paired in enumerate([False,True]):
   jobs.append(create(a,h,paired,g,priority=(14+i*.01 if h==.18 else 20+i*.1)+.004*j))
 save(jobs,'p0')
if __name__=='__main__':main()

