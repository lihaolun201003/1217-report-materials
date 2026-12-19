"""Aligned straight-guide cohort. Unlike the legacy control, integer-cell spacing for every h.
Only change backend, number of FullWAVE processes and requested threads. Retain prior controls."""
from speed import *
def aligned(g,lane,n,w,r,i,pos):
 src=R/'02_POWER_NORMALIZATION/pn_120_1_1'
 h=g/100
 cohort=f'{lane}_aligned_g{g:03d}_f1_t{n}_w{w}_r{r}'
 key='speed_'+cohort+'_'+str(i);d=D/'waves'/key;d.mkdir(parents=True,exist_ok=True)
 common='\n'.join(x for x in (src/'design.ind').read_text().splitlines() if not x.startswith(('fdtd_gpu','fdtd_float','fdtd_mpi_enable')))+'\n'
 common='launch_type = LAUNCH_WGMODE\nlaunch_pathway = 1\nlaunch_position_z = -10\nlaunch_mode = 0\n'+common
 common=common.replace(' = 0.12\n',f' = {h}\n').replace('begin.z = -6\n','begin.z = -6.12\n').replace('begin.z = 6\n','begin.z = 6.12\n').replace('begin.z = 2\n','begin.z = 1.8\n')
 assert common.count(f' = {h}\n')>=3
 phys='fdtd_float = 1\n'+common
 design=f'fdtd_gpu = {int(lane=="gpu")}\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\n'+phys
 f=d/'design.ind'
 if not f.exists():f.write_text(design,encoding='ascii')
 assert f.read_text()==design
 j=load(src/'meta.json')
 j.update(grid=h,plane_z=[-6.12,1.8,6.12],cohort=cohort,src=src.name,threads=n,wave=w,prec=1,lane=lane,physics_digest=hashlib.sha256(phys.encode()).hexdigest(),geometry_digest=hashlib.sha256(common.encode()).hexdigest(),aligned=True)
 save(d/'case.json',j)
 mem={24:200,18:275,12:480}[g]
 return dict(id=key,lane=lane,cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0',f'num_threads={n}'],cwd=d.relative_to(R).as_posix(),expects=['out.tmn','log.txt','out.txt','out_m*_f1_ey.dat'],priority=(1.35 if lane=='cpu' else 2.15)+.002*pos+.0001*i,threads=n,ram=mem,vram=mem+325,timeout=14400,deps=[],profile='home',cohort=cohort,cohort_width=w,precision_requested='single',group=lane+'_speed',limit=w,gpu_limit=w)
def build():
 q=[]
 for g in (12,18,24):
  q.append(aligned(g,'cpu',4,1,1,0,len(q)))
  for r,ws in enumerate([(1,2,4),(4,2,1)],1):
   for w in ws:
    pos=len(q);q.extend(aligned(g,'gpu',1,w,r,i,pos) for i in range(w))
 for w in (1,2):
  q.extend(new('cpu',24,1,1,w,2,i,len(q))for i in range(w))
 atomic(D/'aligned.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n' for j in q)))
 print(len(q))
if __name__=='__main__':build()
