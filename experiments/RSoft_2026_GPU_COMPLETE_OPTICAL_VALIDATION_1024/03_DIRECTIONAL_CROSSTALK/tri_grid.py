"""Choose grid translations from corner positions alone before computing the optical response.
RSoft central XZ averages independently compared with the same analytic annuli on each grid.
"""
from tri_shape import *
from itertools import combinations
def crossings(a,b):
 x,z=a['xc'],a['zc'];dx,dz=b['xc']-x,b['zc']-z
 L=math.hypot(dx,dz)
 for r in [RAD-3.5,RAD+3.5]:
  for t in [RAD-3.5,RAD+3.5]:
   q=(r*r-t*t+L*L)/(2*L)
   h=math.sqrt(r*r-q*q)
   pairs=[(x+q*dx/L-sign*h*dz/L,z+q*dz/L+sign*h*dx/L)for sign in [-1,1]]
   u,v=min(pairs,key=lambda v:math.hypot(*v));assert math.hypot(u,v)<124
   yield u,v
def offset(s,h,yaw=0):
 p=np.array([v for a,b in combinations(frame(s,yaw)[0].values(),2)for v in crossings(a,b)])
 assert len(p)==12
 q=np.arange(-30,31)/64.
 mesh=np.stack(np.meshgrid(q,q),axis=-1).reshape(-1,2)
 # Shortest distance to a face. In a cell crossed by a corner, the uncut subtriangle scales as distance².
 dist=.5-abs((p[None,:,:]/h-mesh[:,None,:]+.5)%1-.5)
 def norm(v):return np.sum(v**5,axis=1)**.2
 scores=[norm(dist.min(axis=2)),norm(np.sqrt(dist.prod(axis=2))),norm(dist[:,:,1]),norm(dist[:,:,0])]
 out=[]
 for score in scores:
  for k in score.argsort():
   u,v=mesh[k]
   if max(abs(u),abs(v))<.08:continue
   if out and min(max(abs((a-u+.5)%1-.5),abs((b-v+.5)%1-.5))for a,b in out)<.12:continue
   out.append((float(u),float(v)));break
 return out
def change(txt,m):
 txt,m=alter(txt,m)
 opt=m['series']
 sx,sz=[0.,0.] if 'G' not in opt else offset(m['route'],m['h'],m['yaw'])[int(opt.rsplit('G',1)[1])]
 m['grid_fraction']=[sx,sz]
 if sx or sz:
  for key,ix,axis in [('boundary_min',0,'domain'),('domain_min',1,'domain'),('boundary_max',0,'maximum'),('domain_max',1,'maximum')]:
   val=round(m[axis][ix]+m['h']*[sx,sz][ix],10);m[axis][ix]=val
   txt,n=re.subn('(?m)^'+key+' = .*$',f'{key} = {val}',txt)
   assert n==1
 if m['ct']>530:
  txt='fdtd_ramp_time = 104.8\n'+txt;m['rise_ct']=104.8
 return txt,m
def job(src,h,i,others,prio,index=True,yaw=0):
 tag='merged'+('G'+str(i) if i>=0 else '')
 tplus=0 if index else (560 if h==.24 else 335)
 return write(src,others,h,index,prio,rewrite=change,tag=tag,scene=len(others)==2,yaw=yaw,tplus=tplus)
def trial():
 order=[]
 for s in ['559','744','980']:
  for q in sets(s)[:-1]:
   order.append(job(s,.24,-1,q,1.0002+len(order)*.0001))
 for i in range(2):
  for s,h in [('559',.18),('980',.24),('744',.24),('744',.18),('980',.18)]:
   order.append(job(s,h,i,sets(s)[-1],1.0012+len(order)*.00008))
 commit('translated',order)
if __name__=='__main__':trial()
