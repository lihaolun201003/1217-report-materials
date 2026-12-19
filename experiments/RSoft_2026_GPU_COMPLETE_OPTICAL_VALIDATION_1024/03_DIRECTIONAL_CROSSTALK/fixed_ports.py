"""Co-locate physical planes, move them away from the crossing and test tilted launch dispersion.
Numerical-index compensation only compensates the grid phase front, never alters the material index.
"""
from controls import *
from scipy.optimize import brentq
def launch_index(h,angle,dt):
 p=math.radians(angle);n=1.503744386
 target=n*h/dt*math.sin(math.pi*dt/1.31)
 q=brentq(lambda x:math.sin(x*math.sin(p)/2)**2+math.sin(x*math.cos(p)/2)**2-target**2,0,math.pi)
 return round(q*1.31/(2*math.pi*h),11)
def plan():
 q=[];obs=[]
 def add(tag,a,h,src,priority,**kw):
  j=build(tag,a,h,src,priority,**kw)
  for w in j:
   relabel(w,'new')
   d=R/w['cwd'];m=load(d/'meta.json')
   assert w['ram']<5700 and w['vram']<7150,(w['id'],w['vram'],w['ram'])
   obs.append(dict(id=w['id'],series=tag,angle=a,h=h,src=src,planes_um=m['plane_radius'],s_um=m['source_radius'],
    x_um=m['x'],y_um=m['y'],z_um=m['z'],rot=m['rot'],neff_launch=m['launch'].get('launch_neff'),align=m['launch'].get('launch_align_file'),
    ct=m['ct'],pml=m['pml'],rss_mib=w['ram'],vram_mib=w['vram'],pitch_um=h,sha=sha(d/'design.ind')))
   q.append(w)
 # Same radii and primary origin, same material, matched source and detector apertures for every h.
 ref=dict(fixed=[21.6,23.4,25.2,30.6],box_size=(34.2,10.8,34.2),pml=2.4)
 for i,a in enumerate([45,90,75,60]):
  for h,p in [(.18,7.26),(.15,12.98),(.12,14.31),(.10,18.52)]:
   add('far',a,h,'P1',p+.017*i,**ref)
 # Diagnostic arms: wider guard vs launch phase, then axis-balanced placement for a 45-degree device.
 pilot=dict(fixed=[19.8,21.6,23.4,34.2],box_size=(37.8,10.8,37.8),pml=2.4)
 for i,(name,beta,align) in enumerate([('guard',False,False),('guardAlign',False,True),('guardBeta',True,False),('guardAB',True,True)]):
  add(name,45,.18,'P3',7.40+.01*i,neff_launch=launch_index(.18,45,.081875) if beta else None,file_align=align,**pilot)
 for i,src in enumerate(['P1','P3']):
  add('bisect',45,.18,src,7.48+.01*i,rot=22.5,neff_launch=launch_index(.18,22.5,.081875),**ref)
 for i,src in enumerate(['P2','P3','P4']):
  add('far',90,.18,src,11.50+.01*i,**ref)
 for i,a in enumerate([45,75,90,60]):
  for name,mods in [('farTime',dict(extra_ct=105)),('farPML',dict(pml=3.6)),('farShift',dict(shift=.25)),('far64',dict(prec=0)),('farFull',dict(half=False))]:
   add(name,a,.18,'P1',15.56+.033*i+.0001*len(q),**dict(ref,**mods))
 table(D/'fixed_designs.csv',obs);commit('fixed',q)
if __name__=='__main__':plan()
