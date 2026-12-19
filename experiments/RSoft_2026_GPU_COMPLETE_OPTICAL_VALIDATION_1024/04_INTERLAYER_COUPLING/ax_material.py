"""Compare the simulated XY central profile with both true swept parallelograms and submitted rectangles."""
from actual3d import *
from shapely.geometry import Polygon,box
def profile(pid,d,j):
 m=load(d/'meta.json');file=d/'out.ipf'
 assert m['design_sha']==sha(d/'design.ind') and sha(file)==j['outputs']['out.ipf']
 with file.open()as f:
  f.readline();f.readline()
  def ax():
   a=f.readline().strip().split();return np.linspace(float(a[1]),float(a[2]),int(a[0])),a
  x,hx=ax();y,hy=ax();v=np.loadtxt(f)
 assert v.shape==(len(x),len(y))
 txt=(d/'log.txt').read_text(errors='replace')
 bp='SimTool: BeamPROP'in txt
 q=re.search(r'NX=(\d+) NY=(\d+) NZ=(\d+)',txt) 
 if bp:
  q=re.search(r'NZ=(\d+), NX=(\d+), NY=(\d+)',txt);assert q
  nz,nx,ny=map(int,q.groups());assert nz==1
  v=v**2
 else:
  assert q
  nx,ny,nz=map(int,q.groups())
 dims=[label for label,dim in [('XY',(nx,ny)),('XZ',(nx,nz)),('YZ',(ny,nz)),('ZY',(nz,ny))]if v.shape==dim]
 assert len(dims)==1,(dims,v.shape)
 raw=(v-1.5**2)/(1.5065**2-1.5**2)
 assert math.isfinite(float(raw.max())) and max(raw.max(),1-raw.min())<1.015,(v.max(),v.min())
 diagnostic=dict(instrument=m.get('instrument','default'),id=pid,layout=m['layout_link'],h=m['h'],cut=m.get('cut','default'),plane=dims[0],nx=nx,ny=ny,nz=nz,rows=len(x),cols=len(y),max_fill=raw.max(),min_fill=raw.min(),fill_sum_um2=raw.sum()*m['h']**2,design_sha=m['design_sha'],evidence_sha=sha(file))
 if dims[0]!='XY':
  if dims[0]=='XZ':
   useful=abs(y)<m['maximum'][1]-.6
   col=raw[:,useful]
   width=col.sum(0)*m['h']
   diagnostic.update(y_requested=m.get('height_probe'),width_low=float(width.min()),width_high=float(width.max()),width_mean=float(width.mean()),plane_note='longitudinal, constant y. No XY acceptance from this plane.')
  return [],diagnostic
 assert abs(x[1]-x[0]-m['h'])<2.e-6 and abs(y[1]-y[0]-m['h'])<2.e-6,(hx,hy)
 assert 'OUTPUT_REAL_3D' in hx
 assert abs(float(hx[3])-m['slice_z'])<1.e-5,hx
 h=m['h'];raw=(v-1.5**2)/(1.5065**2-1.5**2)
 assert max(raw.max(),1-raw.min())<1.01,(v.max(),v.min())
 arr=[];data=dict(x=x,y=y,n2=v)
 for role in ['source','receiver']:
  pos=sample(m['layout_link'])(m['slice_z'],'S'if role=='source'else 'R')
  hit=np.where(abs(x-pos['x'])<7)[0];u=np.where(abs(y-pos['y'])<7)[0];N=raw[np.ix_(hit,u)]
  xx=x[hit];yy=y[u]
  for mode in ['model','exact']:
   poly=Polygon(pos[mode]);lo,base,hi,top=poly.bounds
   model=np.zeros_like(N)
   corners=np.array(pos[mode])
   ax=np.c_[corners,np.roll(corners,-1,axis=0)]
   X,Y=np.meshgrid(xx,yy,indexing='ij')
   ok=[]
   for a,b,c,e in ax:
    s=(X-a)*(e-b)-(Y-b)*(c-a);q=.5*h*(abs(e-b)+abs(c-a))
    ok.append(np.where(s>=q,1,np.where(s<-q,-1,0)))
   state=np.min(np.stack(ok),axis=0);model[state>0]=1
   for a,b in zip(*np.where(state==0)):
    model[a,b]=poly.intersection(box(xx[a]-.5*h,yy[b]-.5*h,xx[a]+.5*h,yy[b]+.5*h)).area/h**2
   assert abs(model.sum()*h**2-poly.area)<1.e-6
   dx=(xx[:,None]*N).sum()/N.sum()-pos['x'];dy=(yy[None,:]*N).sum()/N.sum()-pos['y']
   defect=N-model;peak=np.max(abs(defect));err=abs(defect).sum()*h*h
   width=7*err/poly.area
   passed=peak<.1 and width<.005 and np.hypot(dx,dy)<.005
   arr.append(dict(id=pid,instrument=m.get('instrument','default'),layout=m['layout_link'],role=role,h=h,slice=m['slice_z'],mode=mode,area_real=poly.area,area_native=N.sum()*h*h,area_L1=err,equivalent_abs_width=width,
    peak=peak,n_over_01=int(np.sum(abs(defect)>.1)),cxerr=dx,cyerr=dy,shape_shear=pos['max_corner_defect_um'],max_segment_sag=m['max_sag'],gate=bool(passed),design_sha=m['design_sha'],evidence_sha=sha(file),
    scope='XY center plane only, model vs submitted rect or physical oblique cut. FullWAVE time-marched fields not implied.'))
   data[role+'_'+mode]=model
  data[role+'_native']=N;data[role+'_x']=xx;data[role+'_y']=yy
 np.savez_compressed(d/'independent_check.npz',**data)
 return arr,diagnostic
def run():
 rows=[];sci=[];bad=[];cuts=[]
 for k,d,j in jobs('axmat_%'):
  if not k.startswith('axmat_'):continue
  try:
   out,cut=profile(k,d,j);rows+=out;cuts.append(cut)
   if not out:
    sci.append(dict(id=k,status='UNRESOLVED',evidence='04_INTERLAYER_COUPLING/local3d/plane_identity.csv',reason='实导出 '+cut['plane']+'，不以该截面判断 XY 芯区。三轴按原生 NX NY NZ 区分。'))
    continue
   sci.append(dict(id=k,status='PARTIALLY_VALIDATED' if all(x['gate']for x in out) else 'UNCONVERGED',evidence='04_INTERLAYER_COUPLING/local3d/index_screen.csv',reason='局部截面四角、面积、坐标和填充率对照，截断结构和真实几何分列。'))
  except Exception as err:
   import traceback;traceback.print_exc()
   bad.append([k,repr(err)])
 table(W/'plane_identity.csv',cuts);table(W/'index_screen.csv',rows);table(D/'axmat.science.csv',sci)
 save(W/'screens.json',dict(measured=len(rows),errors=bad));print(len(rows),bad);assert not bad
if __name__=='__main__':run()
