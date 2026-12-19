"""Alternative XZ representations of exact 3-conductor annuli.
No optical job is released unless the central material proof passes at its own grid.
"""
from triangle import *
import re
from shapely.geometry import Polygon,Point
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
sys.path.insert(0,str(R/'09_MULTIPLE_CROSSINGS'))
from p8_circle import polyarc
def outline(a,pitch):
 coords=[];lo=-208.;hi=a['distance']+208.
 u=np.linspace(lo,hi,math.ceil((hi-lo)/pitch)+1)
 for r in [RAD+3.5,RAD-3.5]:
  for z in (u if r>RAD else u[::-1]):
   angle=a['theta']+z/RAD
   coords.append((a['xc']-r*math.cos(angle),a['zc']+r*math.sin(angle)))
 poly=Polygon(coords)
 assert poly.is_valid and abs(poly.area-7*(hi-lo))<.01
 return orient(poly)
def piece(pid,coords):
 coords=list(coords)
 assert coords[0]==coords[-1]
 return f'\npolygon {pid}\n\tcount = {len(coords)}\n\tpoints =\n'+''.join(f'\t\t{x:.10f} {z:.10f}\n' for x,z in coords)+'\tend points\n\txscale = 1\n\tzscale = 1\n\tangle = 0\n\tbegin.x = 0\n\tbegin.z = 0\n\tbegin.y = 0\n\tbegin.height = 7\nend polygon\n\n'
def path(p):
 v=list(p.exterior.coords)
 if len(p.interiors)==0:return v
 assert len(p.interiors)==1
 # A zero-width doubled slit connects the inner contour, with opposite winding.
 # Do not assume RSoft accepts this. Test the raster, including the slit and hole.
 inside=list(p.interiors[0].coords)[:-1]
 pts=np.asarray(v[:-1]);sg=np.asarray(inside)
 i,j=np.unravel_index(np.argmin(((pts[:,None,:]-sg[None,:,:])**2).sum(-1)),(len(pts),len(sg)))
 x=inside[j:]+inside[:j+1]
 return v[:i+1]+x+v[i:]
def alter(txt,m):
 tag=m['series'];src=m['route'];order=m['ports'];ge=m['coordinates']
 track=line(1,ge[src]).replace('end segment','\tprofile_type = PROF_INACTIVE\nend segment')
 notes=[];blocks=[];pid=1
 if tag.startswith('poly')or tag.startswith('merged'):
  pitch=1.0 if 'fine'in tag else 3.0
  u=[outline(ge[t],pitch)for t in order]
  if tag.startswith('merged'):u=[orient(unary_union(u))]
  if tag=='polyside':
   blocks.append(line(1,ge[src]));u=u[1:]
  else:blocks.append(track)
  pid=2
  for obj in u:
   coords=path(obj)
   blocks.append(piece(pid,coords));pid+=1
   notes.append(dict(shape_points=len(coords),pitch=pitch,max_sag_um=pitch**2/(8*(RAD-4)),holes=len(obj.interiors)))
 else:
  assert tag in ['chord','chord2']
  for r in order:
   a=ge[r];lo,hi=[point(a,v)[1]for v in (-165,a['distance']+165)]
   if abs(a['theta'])<math.radians(75) or math.cos(a['theta'])<0:
    blocks.append(line(pid,a));pid+=1;continue
   # Crop the inner & outer slopes only beyond the physical rectangle plus PML margin.
   lows=[]
   for edge in [m['domain'][0]-m['pml']-12,m['maximum'][0]+m['pml']+12]:
    for r0 in [RAD-3.5,RAD+3.5]:
     lows.append(a['zc']-math.copysign(math.sqrt(r0*r0-(edge-a['xc'])**2),a['zc']))
   lo=min(lows)-.35;hi=max(lows)+.35
   block,pid,info=polyarc(pid,a['xc'],a['zc'],lo,hi,tol_um=.012 if tag=='chord' else .003)
   notes.append(info);blocks.append('\n'+block+'\n')
 count=pid-1;offset=count-len(order)
 head=txt[:txt.index('\nsegment 1\n')];tail=txt[txt.index('\npathway 1\n'):]
 tail=re.sub(r'(?m)^time_monitor (\d+)',lambda x:f'time_monitor {int(x[1])+offset}',tail)
 for q in m['probes']:
  q['net']+=offset;q['field']+=offset
 m['rear_id']+=offset
 if m['scene']:m['scene']+=offset
 m['representation']=notes;m['n_components']=count
 return head+''.join(blocks)+tail,m
def ready(src,others,h,version,index=True,prio=1.007):
 return write(src,others,h,index,prio,rewrite=alter,tag=version,scene=len(others)==2)
if __name__=='__main__':
 q=[]
 for i,tag in enumerate(['merged','polyside','chord','poly']):
  q.append(ready('559',['744','980'],.24,tag,True,1.007+.0005*i))
 commit('shapes',q)
