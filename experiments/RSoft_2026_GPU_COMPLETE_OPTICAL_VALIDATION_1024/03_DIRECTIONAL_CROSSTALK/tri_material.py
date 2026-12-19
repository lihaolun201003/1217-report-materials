"""RSoft XZ permittivity vs exact union of circular strips. No PML extrapolation.
Interior cells use line clipping with a curvature bound and a separate 20x20 raster diagnostic.
"""
from triangle import *
from tri_contours import exact,max_fill
def area(a,x,z):return np.abs(dist(a,x,z))<=3.5
def cell(geom,x,z,h,n):
 val=np.zeros(len(x))
 u=h*((np.arange(n)+.5)/n-.5)
 for j in range(0,len(x),192):
  X=x[j:j+192,None,None]+u[None,:,None];Z=z[j:j+192,None,None]+u[None,None,:]
  hot=area(geom[0],X,Z)
  for a in geom[1:]:hot|=area(a,X,Z)
  val[j:j+192]=np.mean(hot,(1,2))
 return val
def profile(k,d,j):
 m=load(d/'meta.json');h=m['h'];file=d/'out.ipf'
 cfile=W/'material_tangent'/(k+'.json')
 if cfile.exists() and cfile.stat().st_mtime_ns>Path(__file__).stat().st_mtime_ns:return load(cfile)
 assert sha(file)==j['outputs']['out.ipf'] and m['design_sha']==sha(d/'design.ind')
 with file.open() as f:
  f.readline();f.readline()
  def axis():
   n,start,end=f.readline().split()[:3];x=np.linspace(float(start),float(end),int(n))
   assert abs(x[1]-x[0]-h)<1.e-6
   return x
  x=axis();z=axis();raw=np.loadtxt(f)
 assert raw.shape==(len(x),len(z)) and np.all(np.isfinite(raw))
 X=x[:,None];Z=z[None,:];bounds=m['domain'];upper=m['maximum'];scale=1.5065**2-2.25
 inside=(X>=bounds[0]+.51*h)&(X<=upper[0]-.51*h)&(Z>=bounds[1]+.51*h)&(Z<=upper[1]-.51*h)
 profile=(raw-2.25)/scale
 geom=[m['coordinates'][t]for t in m['ports']]
 distances=np.array([np.abs(dist(a,X,Z))for a in geom])
 ideal=(np.min(distances,0)<=3.5).astype(float)
 edge=(np.min(abs(distances-3.5),0)<=.72*h)&inside
 ix,iz=np.where(edge)
 trial=cell(geom,x[ix],z[iz],h,20);meas=exact(geom,x[ix],z[iz],h)
 assert min(meas)>-1.e-9 and max(meas)<1+1.e-9
 ideal[ix,iz]=meas;err=profile-ideal
 compare=meas-trial
 info=[];test=inside
 for r in ['all']+m['ports']:
  mask=inside.copy()
  if r!='all':
   for g,t in zip(distances,m['ports']):mask&=(g<5.0 if r==t else g>5.8)
  assert np.any(mask)
  delta=err[mask];den=ideal[mask].sum();amount=abs(delta).sum()
  ids=np.where(mask & (abs(err)==abs(delta).max()))
  info.append(dict(id=k,variant=m['series'],source=m['route'],members='|'.join(m['ports']),h=h,axis=r,area_native_um2=profile[mask].sum()*h*h,area_nominal_um2=den*h*h,
     area_change_um2=delta.sum()*h*h,abs_area_defect_um2=amount*h*h,implied_avg_width_shift_um=7*delta.sum()/den,implied_avg_width_abs_um=7*amount/den,interior_peak=float(abs(delta).max()),
     within_um=.005,peak_X=x[ids[0][0]],peak_Z=z[ids[1][0]],grid_count=int(len(delta)),raw_range=[profile.min(),profile.max()],n_beyond_01=int((abs(delta)>.1).sum()),
     cell_reference="local annular half-plane intersection with remainder",fill_bound=max_fill(geom,h),check_area_L1=abs(compare).sum()*h*h,check_area_average_width=7*abs(compare).sum()/ideal[inside].sum(),raw_sha=sha(file),ind_sha=sha(d/'design.ind'),
     scope='XZ central export at y=0. Excludes PML boundary. Integrated shape screen, no inference of exact Yee tensor.',status='PARTIALLY_VALIDATED' if 7*amount/den<.005 and abs(delta).max()<.1 else 'UNCONVERGED'))
 save(cfile,info)
 np.savez_compressed(cfile.with_suffix('.npz'),x=x,z=z,n2=raw,mask=inside,center=ideal,delta=err)
 return info
def run():
 results=[];sci=[];bad=[]
 for k,d,j in jobs('trmat%'):
  try:q=profile(k,d,j)
  except Exception as e:
   import traceback
   traceback.print_exc()
   bad.append(dict(id=k,error=repr(e)));continue
  results+=q
  ok=all(a['status']=='PARTIALLY_VALIDATED' for a in q)
  sci.append(dict(id=k,status='PARTIALLY_VALIDATED' if ok else 'UNCONVERGED',reason='XZ 材料截面与真实等厚环带比较。独立几何筛查，非串扰。',evidence='03_DIRECTIONAL_CROSSTALK/triangle/material_checks.csv'))
 table(W/'material_checks.csv',results);table(D/'trmat.science.csv',sci)
 save(W/'material_log.json',dict(cases=len(sci),errors=bad))
 print(len(sci),len(results),bad)
 assert not bad
if __name__=='__main__':run()
