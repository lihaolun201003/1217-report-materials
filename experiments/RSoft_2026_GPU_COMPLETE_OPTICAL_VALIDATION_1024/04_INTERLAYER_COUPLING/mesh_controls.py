"""Full-vector Manifold controls with single-mode geometric calibration and distant pairs."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
from fem import fullvector,attrs,HQ
def write():
 jobs=[]
 def add(label,dx,dy,h,pad,order=1,w=7,prec=0,priority=15,group='fem04',offset=0):
  n=12 if dx or dy else 6
  d=HQ/'fem'/label;d.mkdir(exist_ok=True,parents=True)
  a=fullvector(dx,dy,h,pad,2 if n==12 else 1).decode().replace('fem_nev = 8',f'fem_nev = {n}').replace('fem_nev_output = 8',f'fem_nev_output = {n}').replace('width = 7',f'width = {w}').replace('height = 7',f'height = {w}')
  p=dict(fem_float=prec,neff_tol=1e-11)
  if order!=1:p['fem_order']=order
  z=attrs(p)+'\n'+a
  if offset:
   for b in ('boundary_min_y','boundary_max_y','begin.y','end.y'):
    z=re.sub(r'(\b'+re.escape(b)+r' = )([-+0-9.eE]+)',lambda x:x[1]+str(float(x[2])+offset),z)
  text=z.encode()
  if (d/'design.ind').exists():assert (d/'design.ind').read_bytes()==text
  (d/'design.ind').write_bytes(text)
  save(d/'meta.json',dict(dx=dx,dy=dy,h=h,pad=pad,order=order,method='FemSIM',precision=('single' if prec else 'double')+' requested',n=n,width=w,offset=offset))
  mem=math.ceil(125+(2*pad+abs(dx))*(2*pad+abs(dy))/(h*h)*.0165*(5 if order==2 else 1))
  jobs.append(dict(id='fem_'+label,lane='cpu',cmd=['femsim.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],cwd=d.relative_to(R).as_posix(),expects=['out.nef']+[f'out_{c}.m{i:02d}'for c in ('ex','ey','hx','hy','sz')for i in range(n)],priority=priority+len(jobs)*.0005,ram=mem,threads=1,timeout=5500,deps=[],profile='home',group=group,limit=1,precision_requested='single' if prec else 'double'))
 add('p27_home',0,27,.35,21,priority=2.9,group='fem_short')
 assert (HQ/'fem/p27_home/design.ind').read_bytes()==(HQ/'fem/pair27/design.ind').read_bytes()
 for i,(h,p) in enumerate([(.35,21),(.25,24),(.25,32),(.20,24)]):add('single4_'+str(i),0,0,h,p,w=4,priority=4.2,group='fem_short')
 for d in (10,20,22,24,25,30,35,40,45,55,60,65,70,75,80,90,100,125,150,200):
  add('ax%d'%d,0,d,.35,21,priority=11.5 if d<81 else 22.)
 for d in (15,20,27,35,40,45,55,60,75,80):
  add('ax%dM'%d,0,d,.25,24,priority=13 if d<46 else 16)
 for d in (15,27,50):
  for t,h,p in [('ord2',.5,21),('fine',.20,24),('ord2M',.4,21)]:
   add(f'a{d}_{t}',0,d,h,p,2 if t.startswith('ord') else 1,priority=10 if t=='ord2' else 19)
  add(f'a{d}_float',0,d,.35,21,prec=1,priority=14)
  add(f'a{d}_x',d,0,.35,21,priority=14)
  add(f'a{d}_rot',d*math.sqrt(.5),d*math.sqrt(.5),.35,21,priority=18)
 add('p50_origin',0,50,.35,21,offset=.0875,priority=16)
 add('ref_7m',0,0,.25,24,priority=8)
 add('ref_7w',0,0,.25,32,priority=13)
 atomic(HQ/'mesh.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n' for j in jobs)))
 print(len(jobs),max(j['ram'] for j in jobs))
if __name__=='__main__':write()

