"""Full-domain 3D FDTD, independent CPU/GPU matched workloads.
The lossless monitor gate and exact per-wave physics hashes are retained.
The adapted test duration is part of the geometry key; no timing is pooled with a different model.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent
P=D/'waves/speed_gpu_aligned_g012_f1_t1_w1_r1_0'
def job(level,lane,fp,threads,width,rep,ix,priority):
 h,x,y,z,p,out={'M':(.12,12,11.04,13.08,2.04,6.12),'L':(.10,13,12,14,2.0,6.1)}[level]
 prefix=f'{lane}_xbench_{level}_f{fp}_t{threads}_w{width}_r{rep}'
 key='speed_'+prefix+'_'+str(ix)
 d=D/'waves'/key;d.mkdir(exist_ok=True,parents=True)
 physical=(P/'design.ind').read_text()
 common='\n'.join(l for l in physical.splitlines() if not l.startswith(('fdtd_gpu','fdtd_float','fdtd_mpi_enable','fdtd_bc_bottom')))+'\n'
 stop=104.8
 mapping=dict(grid_size=h,grid_size_y=h,step_size=h,boundary_min=-x,boundary_max=x,boundary_min_y=-y,boundary_max_y=y,
  domain_max=z,domain_min=-z,fdtd_pml_width_x=p,fdtd_pml_width_y=p,fdtd_pml_width_z=p,fdtd_stop_time=stop)
 for k,v in mapping.items():
  common,n=re.subn('(?m)^'+k+r' = [^\n]+$',f'{k} = {v}',common);assert n==1
 common=common.replace('begin.z = -6.12\n',f'begin.z = -{out}\n').replace('begin.z = 6.12\n',f'begin.z = {out}\n')
 assert 'launch_mode = 0' in common and common.count('launch_position_z = -10')==2
 assert abs((out-1.8)/h-round((out-1.8)/h))<1.e-10
 phys=f'fdtd_float = {fp}\n'+common
 design=f'fdtd_gpu = {int(lane=="gpu")}\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\n'+phys
 f=d/'design.ind'
 if not f.exists():f.write_text(design,encoding='ascii')
 assert f.read_text()==design
 cells=math.prod(1+round((t+p)*2/h) for t in (x,y,z))
 m=load(P/'case.json');m.update(grid=h,half=False,stop=stop,plane_z=[-out,1.8,out],cohort=prefix,src=P.name,threads=threads,wave=width,prec=fp,lane=lane,
   physics_digest=hashlib.sha256(phys.encode()).hexdigest(),geometry_digest=hashlib.sha256(common.encode()).hexdigest(),aligned=True,
   full_size=level,estimated_cells=cells,x=x,y=y,z=z,pml=p)
 save(d/'case.json',m)
 ram=175+round((1 if fp else 1.82)*cells*(68 if lane=='gpu' else 81)/2**20)
 vram=270+round((1 if fp else 1.87)*cells*85/2**20) if lane=='gpu' else 0
 assert vram*width<7200 and ram*width<5300
 return dict(id=key,lane=lane,cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0',f'num_threads={threads}'],cwd=d.relative_to(R).as_posix(),
   expects=['out.tmn','log.txt','out.txt']+[f'out_m{f}_f1_{c}.dat'for f in [11,12,13]for c in ('ex','ey','ez','hx','hy','hz')],
   priority=priority+.0001*ix,threads=threads,ram=ram,vram=vram,timeout=33000,deps=[],profile='home',cohort=prefix,cohort_width=width,
   precision_requested='single' if fp else 'double',group=lane+'_speed',limit=width,gpu_limit=width,perf_size=level)
def build():
 q=[]
 for i,sz in enumerate(('M','L')):
  for j,(t,w,fp) in enumerate([(4,1,1),(1,1,1),(1,2,1),(2,1,0)]):
   q.extend(job(sz,'cpu',fp,t,w,1,l,1.478+j*.031+i*.015)for l in range(w))
  for rep in [1,2]:
   for j,w in enumerate([1,2] if rep==1 else [2,1]):
    p=(10.506 if sz=='M' else 10.615)+.009*j+.78*(rep-1)
    q.extend(job(sz,'gpu',1,1,w,rep,l,p)for l in range(w))
  for w in ([1,2] if sz=='M' else [1]):
   q.extend(job(sz,'gpu',0,1,w,1,l,15.85+i*.22+w*.017)for l in range(w))
 atomic(D/'extended.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n'for j in q)))
 print(len(q),max(j['vram']*j['cohort_width']for j in q),max(j['ram']*j['cohort_width']for j in q))
if __name__=='__main__':build()
