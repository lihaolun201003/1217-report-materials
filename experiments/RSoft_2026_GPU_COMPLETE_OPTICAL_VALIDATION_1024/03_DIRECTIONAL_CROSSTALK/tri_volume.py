"""Alternate 3-D user profile. RSoft CAD 6.A and B.A 3-D file syntax.
Write actual union area per XZ cell, extruded across a 7 um channel. This raster is
compared to the local tangent/curvature reference via an independent RSoft export.
The material file has no feedback from an optical solve.
"""
from tri_shape import *
from itertools import combinations
def raster(ge,x,z,h,n=112,dz=None):
 x=np.asarray(x)[:,None];z=np.asarray(z)[None,:]
 r=np.array([np.abs(np.hypot(x-v['xc'],z-v['zc'])-RAD)for v in ge])
 raw=(r.min(0)<=3.5).astype(float)
 ix,iz=np.where(np.abs(r.min(0)-3.5)<.708*h)
 dz=h if dz is None else dz
 def quadrature(a,b,u,w):
  xm=x[a,0,None];zm=z[0,b,None]+u
  strips=[]
  for v in ge:
   # The exact intersection of a horizontal chord with the physical annulus is
   # two intervals, possibly empty, root-clamped at its two horizontal tangencies.
   inner=np.sqrt(np.maximum(0.,(RAD-3.5)**2-(zm-v['zc'])**2))
   outer=np.sqrt(np.maximum(0.,(RAD+3.5)**2-(zm-v['zc'])**2))
   low=np.maximum(np.minimum(v['xc']-outer-xm,-.0+h/2),-h/2)
   high=np.minimum(np.maximum(v['xc']-inner-xm,-h/2),h/2)
   alow=np.maximum(np.minimum(v['xc']+inner-xm,h/2),-h/2)
   ahigh=np.minimum(np.maximum(v['xc']+outer-xm,-h/2),h/2)
   strips.extend([(low,high),(alow,ahigh)])
  # Horizontal union length by sorted endpoints, with left/right independent.
  left=np.stack([q[0]for q in strips]);right=np.stack([q[1]for q in strips])
  si=np.argsort(left,axis=0)
  A=np.take_along_axis(left,si,axis=0);B=np.take_along_axis(right,si,axis=0)
  A[1:]=np.maximum(A[1:],np.maximum.accumulate(B[:-1],axis=0))
  return (np.maximum(0.,B-A).sum(axis=0)@w)/h
 nodes,weights=np.polynomial.legendre.leggauss(n)
 for i in range(0,len(ix),420):
  a=ix[i:i+420];b=iz[i:i+420]
  raw[a,b]=quadrature(a,b,(dz/2)*nodes,weights/2)
 assert raw.min()>=-2e-9 and raw.max()<=1+2e-9
 return raw.clip(0.,1.)
def chords(ge,x,z,h):
 # Exact horizontal chord integral at z. Do not pre-average the longitudinal coordinate.
 y=x[None,:];out=np.zeros((len(z),len(x)))
 for i,t in enumerate(z):
  strip=[]
  for a in ge:
   q=t-a['zc']
   if abs(q)>=RAD+3.5:continue
   b=math.sqrt(max(0.,(RAD-3.5)**2-q*q));c=math.sqrt((RAD+3.5)**2-q*q)
   for l,r in [(-c,-b),(b,c)]:
    u,v=l+a['xc'],r+a['xc']
    if u<x[-1]+h and v>x[0]-h:strip.append((u,v))
  edge=-1.e100
  for a,b in sorted(strip):
   a=max(edge,a)
   if b>a:
    out[i]+=np.maximum(0.,np.minimum(x+.5*h,b)-np.maximum(x-.5*h,a))/h
    edge=b
 assert out.min()>=-1.e-9 and out.max()<1+1.e-9
 return out.T.clip(0.,1.)
def publish(s,h,others,tag='volume',priority=.89,index=True,gain=1):
 def form(txt,m):
  # XZ data border beyond air / PML. Channel height is fixed by the native CAD.
  start=np.array(m['domain'])-round((m['pml']+3)/h)*h
  stop=np.array(m['maximum'])+round((m['pml']+3)/h)*h
  if tag.startswith('center'):
   start[1]+=h/(2*gain);stop[1]+=h/(2*gain)
  cx=(start[0]+stop[0])/2;wid=stop[0]-start[0]
  track=line(1,m['coordinates'][s]).replace('end segment','\tprofile_type = PROF_INACTIVE\nend segment')
  par=dict(profile_type='PROF_USER_1',**{'begin.x':cx,'begin.y':0,'begin.z':start[1],'begin.width':wid,'begin.height':7,'end.x':cx,'end.y':0,'end.z':stop[1],'end.width':wid,'end.height':7})
  v='user_profile 1\n\ttype = UF_DATAFILE\n\tfilename = union.cpf\nend user_profile\n\n'+track+'\nsegment 2\n'+''.join(f'\t{k} = {u}\n' for k,u in par.items())+'end segment\n\n'
  head=txt[:txt.index('\nsegment 1\n')];tail=txt[txt.index('\npathway 1\n'):]
  shift=2-len(m['ports'])
  tail=re.sub(r'(?m)^time_monitor (\d+)',lambda x:f'time_monitor {int(x[1])+shift}',tail)
  for q in m['probes']:q['net']+=shift;q['field']+=shift
  m['rear_id']+=shift
  if m['scene']:m['scene']+=shift
  m.update(profile_start=start,profile_stop=stop,n_components=2,rise_ct=104.8,representation='XZ circular strip intersection integral per square. Imported 3D profile, unverified until independently exported by FullWAVE.')
  return 'fdtd_ramp_time = 104.8\n'+head+v+tail,m
 j,b=write(s,others,h,index,priority,rewrite=form,tag=tag,scene=len(others)==2,tplus=560 if h==.24 else 335)
 d=R/j['cwd'];m=load(d/'meta.json');file=d/'union.cpf'
 if index:
  if not file.exists():
   x,z=[np.linspace(a,b,round((b-a)/h)+1)for a,b in zip(m['profile_start'],m['profile_stop'])]
   if gain>1:z=np.linspace(z[0],z[-1],gain*(len(z)-1)+1)
   fn=chords if gain>1 else raster
   geom=[m['coordinates'][u]for u in m['ports']]
   fill=fn(geom,x,z,h) if not tag.startswith('center') else raster(geom,x,z,h,64,h/gain)
   factor=(np.sqrt(2.25+fill*(1.5065**2-2.25))-1.5)/.0065
   n=3
   def save_data(tmp):
    with tmp.open('w',encoding='ascii')as f:
     f.write(f'/rn,a,b/nx0\n/r,qa,qb\n/r\n{len(x)} -1 1 Z_DEPENDENT OUTPUT_REAL_3D\n{n} -1 1\n{len(z)} 0 1\n')
     for row in factor.T:
      f.write(''.join(('0 'if a<1e-10 else '1 'if a>1-1e-10 else f'{a:.9g} ')*n+'\n'for a in row))
   atomic(file,save_data)
   save(d/'meta.json',dict(m,profile_sha=sha(file),profile_size=[len(x),n,len(z)],quadrature=64 if tag.startswith('center') else 112 if gain==1 else 0,dz=h/gain,profile_description='area on z subcells (independent circular chord integral)' if tag.startswith('center') else 'z-resolved X chord of analytic circular strips'if gain>1 else 'independent XZ cell area'))
  j['ram']+=105+45*(gain-1)
 else:
  source=W/j['id'].replace('trwave_','trmat_')
  if not file.exists():os.link(source/'union.cpf',file)
  assert sha(file)==load(source/'meta.json')['profile_sha']
  save(d/'meta.json',load(source/'meta.json'))
  j['ram']+=130
 return j,b
if __name__=='__main__':
 gain=int(sys.argv[1]) if len(sys.argv)>1 else 1
 tag=sys.argv[2] if len(sys.argv)>2 else 'volume' if gain==1 else 'chords'+str(gain)
 commit(tag+'_xz',[publish('559',.24,sets('559')[-1],tag,.88,True,gain)])
