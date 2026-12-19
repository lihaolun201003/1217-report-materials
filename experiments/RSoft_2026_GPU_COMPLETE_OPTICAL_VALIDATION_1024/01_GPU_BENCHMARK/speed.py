"""Matched FullWAVE throughput windows. All use the calibrated straight-guide domains.
Groups define one wave of GPU or CPU fullwave processes, while unrelated work stays active.
Multiple runs test reproducibility across different co-resident tasks. No CPU affinity here."""
from pathlib import Path
import sys,shutil
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent
def new(lane,g,prec,n,width,round_id,idx,order):
 src=D/f'bench_straight_g{g:03d}_gpu' if g in [24,18] else R/'02_POWER_NORMALIZATION/pn_120_1_1'
 cohort=f'{lane}_g{g:03d}_f{prec}_t{n}_w{width}_r{round_id}'
 name='speed_'+cohort+'_'+str(idx)
 d=D/'waves'/name;d.mkdir(parents=True,exist_ok=True)
 srcind=(src/'design.ind').read_text()
 common='\n'.join(x for x in srcind.splitlines() if not x.startswith(('fdtd_gpu','fdtd_float','fdtd_mpi_enable')))+'\n'
 phys=f'fdtd_float = {prec}\n'+common
 design=f'fdtd_gpu = {int(lane=="gpu")}\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\n'+phys
 f=d/'design.ind'
 if not f.exists():f.write_text(design,encoding='ascii')
 assert f.read_text()==design
 j=load(next(q for q in [src/'case.json',src/'meta.json'] if q.is_file()))
 j.update(cohort=cohort,src=src.name,threads=n,wave=width,prec=prec,lane=lane,physics_digest=hashlib.sha256(phys.encode()).hexdigest(),geometry_digest=hashlib.sha256(common.encode()).hexdigest())
 save(d/'case.json',j)
 mem={24:230,18:370,12:570}[g]*(1.7 if prec==0 else 1.)
 return dict(id=name,lane=lane,cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0',f'num_threads={n}'],cwd=d.relative_to(R).as_posix(),expects=['out.tmn','log.txt','out.txt','out_m*_f1_ey.dat'],priority=1.6+.001*order+.0001*idx,threads=n,ram=round(mem),vram=round(mem+265),timeout=12800,deps=[],profile='home',cohort=cohort,cohort_width=width,precision_requested='single' if prec else 'double',group=lane+'_speed',limit=width,gpu_limit=width)
def build():
 jobs=[]
 def wave(lane,g,n,w,p=1,b=1):
  k=len(jobs)
  jobs.extend(new(lane,g,p,n,w,b,i,k) for i in range(w))
 for g in [24,18,12]:
  for n,w in [(1,1),(4,1),(1,2),(2,1)]:wave('cpu',g,n,w)
  for w in ([1,2,4,1] if g!=18 else [1,4,2,1]):
   count=sum(j['cohort'].startswith(f'gpu_g{g:03d}_f1_t1_w{w}_') for j in jobs)
   wave('gpu',g,1,w,b=count+1)
  if g!=12:
   wave('gpu',g,1,2,b=2);wave('gpu',g,1,4,b=2)
 for g in [24,18,12]:
  for l in ['cpu','gpu']:wave(l,g,2 if l=='cpu' else 1,1,p=0)
 atomic(D/'speed.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n' for j in jobs)))
 print(len(jobs))
if __name__=='__main__':build()

