"""Material-only design search. No simulated power enters the objective.
Origin translation and source-frame yaw selected using all 12 corners of the same annular union.
"""
from tri_grid import *
G=W/'origin'
def optimize(s,h):
 a,b={'559':(4.75,18.),'744':(-8.,8.),'980':(-18.,-4.75)}[s]
 pts=lambda y:np.array([v for u,t in combinations(frame(s,y)[0].values(),2)for v in crossings(u,t)])
 p=pts(0)
 angles=np.arange(a,b+.01,.0625)
 yy=np.radians(angles)
 rotated=p+[0,LEAD]
 c=np.cos(yy);z=np.sin(yy)
 M=np.stack([np.stack([c,z],axis=1),np.stack([-z,c],axis=1)],axis=1)
 coords=rotated@M.transpose(0,2,1)-[0,LEAD]
 for i in [0,7,len(angles)-1]:assert np.max(abs(pts(angles[i])-coords[i]))<1.e-6
 shifts=np.arange(-16,16)/32.
 mesh=np.stack(np.meshgrid(shifts,shifts),axis=-1).reshape(-1,2)
 opts=[]
 for y,xyz in zip(angles,coords):
  delta=.5-np.abs((xyz[None,:,:]/h-mesh[:,None,:]+.5)%1-.5)
  # A grid face almost through the vertex is preferred. The product term also favors
  # proximity to a cell corner. Each objective is evaluated before any FDTD scan.
  val=delta.min(2)+.4*np.sqrt(delta.prod(2))
  for kind,score in enumerate([val,np.sqrt(delta.prod(2)),delta[:,:,1]+.05*delta[:,:,0]]):
   v=np.max(score,axis=1)+.4*np.mean(score,axis=1)+.0015*abs(y)
   i=int(np.argmin(v));u,w=mesh[i]
   opts.append(dict(source=s,h=h,criterion=kind,yaw=float(y),sx=float(u),sz=float(w),max_score=float(score[i].max()),objective=float(v[i])))
 sel=[]
 for k in [0,1,2]:
  cand=sorted([q for q in opts if q['criterion']==k],key=lambda x:x['objective'])
  sel.append(next(q for q in cand if not sel or min(abs(q['yaw']-v['yaw']) for v in sel)>.625))
 return sel,opts
def spec(s,h,k,others,priority,index=True):
 lock=load(G/'lock.json');assert sha(G/'origins.csv')==lock['digest']
 tag=f'mergedV{k}'
 rule=next(x for x in read(G/'origins.csv') if x['source']==s and float(x['h'])==h and int(x['criterion'])==k)
 def shift(txt,m):
  txt,m=alter(txt,m);sx,sz=float(rule['sx']),float(rule['sz'])
  m['grid_fraction']=[sx,sz];m['selection']=rule
  for key,ix,axis in [('boundary_min',0,'domain'),('domain_min',1,'domain'),('boundary_max',0,'maximum'),('domain_max',1,'maximum')]:
   val=round(m[axis][ix]+h*[sx,sz][ix],10);m[axis][ix]=val
   txt,n=re.subn('(?m)^'+key+' = .*$',f'{key} = {val}',txt);assert n==1
  m['rise_ct']=104.8
  return 'fdtd_ramp_time = 104.8\n'+txt,m
 return write(s,others,h,index,priority,rewrite=shift,tag=tag,scene=len(others)==2,yaw=float(rule['yaw']),tplus=560 if h==.24 else 335)
def initial():
 obs=[];picks=[]
 if not (G/'lock.json').is_file():
  for h in [.24,.18]:
   for s in lines:
    a,b=optimize(s,h)
    picks+=a;obs+=b
  table(G/'origins.csv',picks);table(G/'candidates.csv',obs)
  save(G/'lock.json',dict(created=time.time(),digest=sha(G/'origins.csv'),source_sha=sha(Path(__file__)),scope='all 12 analytical annular vertices. Run all four members after XZ single-cluster test, release optical contrast only if every axis and all-domain material checks pass independently. Preserve unmatched grids. No field strength used.'))
 order=[]
 for k in [0,1]:
  for h in [.24,.18]:
   for s in lines:order.append(spec(s,h,k,sets(s)[-1],.980+len(order)*.00017))
 commit('origin',order);print(len(order))
if __name__=='__main__':initial()
