"""Independent power budget along long reference paths. Same launch, PML, domain and grid as smooth unless stated."""
from controls import *
from timefront import W
import re
def budget(a,h,y,prio):
 name=f'longflux_{a}_{round(h*1000)}_y{round(y*100)}'
 ref=D/'jobs'/f'smooth_{a}_{round(h*1000)}_P1_off';m=load(ref/'meta.json')
 assert m['h']==h
 k=W/name;k.mkdir(exist_ok=True)
 for f in ref.glob('lin_*.m01'):
  if not (k/f.name).exists():os.link(f,k/f.name)
  assert sha(f)==sha(k/f.name)
 txt=(ref/'design.ind').read_text()
 if y!=m['y']:txt=txt.replace('boundary_max_y = '+str(m['y']),'boundary_max_y = '+str(y))
 assert txt.count('boundary_max_y = '+str(y)+'\n')==1
 arr=[];start=m['rear_id']+1;ap=m['aperture']
 zi,zc,zo=m['plane_radius']
 # No overlap with launch sheet or PML. Every flux normal is explicitly +z.
 planes=sorted(set([-zo,-zc,-zi,zi,zc,zo]+[nice(h*round(z*zi/(6*h)))for z in range(-5,6)]))
 for u,v,label in [(8,8,'port'),(10.08,10.08,'open10'),(m['x']-h,8,'wide'),(m['x']-h,y-h,'physical')]:
  for z in planes:
   i=start+len(arr)
   txt+=monitor(i,(0,0,z),nice(2*u),nice(2*v),0,0)
   arr.append(dict(net=i,z=z,apx=u,apy=v,span=label))
 p=k/'design.ind'
 if not p.exists():p.write_text(txt,encoding='ascii')
 assert p.read_text()==txt
 q=dict(m,id=name,ref='port_'+ref.name,actual_y=y,fluxes=arr,sig=sha(p),ref_sha=sha(ref/'design.ind'),added_normal='+z',scope='variable aperture. Monitor 128 signed squared net flux only. Interior reaches one cell before the PML; bottom y=0 symmetry.')
 if not (k/'task.json').exists():save(k/'meta.json',q)
 n=m['estimated_cells']*(y+m['pml']+h)/(m['y']+m['pml']+h)
 return dict(id=name,lane='gpu',cwd=k.relative_to(R).as_posix(),cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0'],priority=prio,ram=round(180+72*n/2**20),vram=round(300+85*n/2**20),
  threads=1,deps=[],timeout=8000,expects=['out.tmn','out.txt','log.txt']+[f"out_m{p['field']}_f1_{c}.dat"for p in m['probes']for c in COMPONENTS],precision_requested='single',gpu_limit=2)
if __name__=='__main__':
 jobs0=[budget(5,.24,10.56,11.083),budget(5,.24,14.40,11.697),budget(10,.20,10.6,11.962)]
 commit('longflux',jobs0)
