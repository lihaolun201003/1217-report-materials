"""Larger tangential clearance and delayed readout, without moving physical distances between fine-grid pairs.
The extension keeps the launch centered at x=0 and uses Ey. The short group isolates timing alone.
"""
from controls import *
from timefront import ng
import re
def run():
 allj=[];plan=[]
 def add(tag,a,h,priority,ct,**kw):
  t0,m0=make(a,h,**kw)
  assert m0['ct']<=ct
  for j in build(tag,a,h,'P1',priority,extra_ct=ct-m0['ct'],**kw):
   relabel(j,'new')
   d=R/j['cwd'];m=load(d/'meta.json');path=d/'design.ind'
   dt={.12:.0655,.15:.081875,.18:.081875,.2:.109167,.24:.109167}[h]
   from_source=m['source_radius']+m['plane_radius'][-1]
   pre=from_source*ng(h,dt)
   assert ct-pre>=147.
   if tag=='front':
    f0=D/'jobs'/d.name.replace('front_','lin_',1)/'design.ind'
    def phys(f):return re.sub(r'(?m)^fdtd_stop_time = .*$', '',f.read_text())
    assert phys(path)==phys(f0)
   assert j['ram']<5680 and j['vram']<6800
   plan.append(dict(id=j['id'],angle=a,h=h,ct=ct,series=tag,estimated_group_arrival=pre,excess_ct=ct-pre,
     near_clearance=m['probes'][0]['clearance_um'],est_ram=j['ram'],est_vram=j['vram'],ind=sha(path),fixed=m['plane_radius'],source=m['source_radius'],design_change='time only' if tag=='front'else 'late + radial + source clearance'))
   allj.append(j)
 add('front',40,.18,11.0225,316)
 for i,a in enumerate([40,45]):
  # Match the 40/45 protocols even where the historical aperture overlapped a guide.
  for j,h in enumerate([.18,.15,.12]):
   k=dict(fixed=[32.4,34.2,36.,41.4],box_size=(37.8,10.8,45.),pml=2.4)
   add('outerLate',a,h,11.208+1.12*j+i*.044,345,**k)
 for i,a in enumerate([20,30,15,10]):
  r={10:[94.5,96.3,98.1,106.2],15:[66.6,68.4,70.2,77.4],20:[52.2,54.,55.8,63.],30:[36.0,37.8,39.6,46.8]}[a]
  # Inclined faces remain outside the other core and at identical distances for each h.
  for j,h in enumerate([.18,.15]):
   x={10:30.6,15:32.4,20:32.4,30:34.2}[a];z=r[3]+3.6
   k=dict(fixed=r,box_size=(x,10.8,z),pml=2.4)
   t=math.ceil(2*(r[2]+r[3])+200)
   trial,meta=make(a,h,**k)
   if meta['estimated_cells']>73e6:continue
   add('shallow',a,h,12.76+.61*i+2.51*j,t,**k)
 table(D/'transient'/'shallow_designs.csv',plan);commit('shallow',allj)
if __name__=='__main__':run()
