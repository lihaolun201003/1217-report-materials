"""Crossing material check. Integrate the intended union via independent half-plane clipping.
Data file contains dielectric constant rounded to 5 decimal places. Coordinates are cell centers.
This diagnostic is not a measurement of the component-specific material update at every Yee site.
"""
from pathlib import Path
import sys,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
D=Path(__file__).resolve().parent
def clip(poly,n,b):
 out=[]
 if not poly:return out
 x0,y0=poly[-1];prev=x0*n[0]+y0*n[1]-b
 for x,y in poly:
  val=x*n[0]+y*n[1]-b
  if (val>0)!=(prev>0):
   u=prev/(prev-val)
   out.append((x0+u*(x-x0),y0+u*(y-y0)))
  if val<=0:out.append((x,y))
  prev=val;x0=x;y0=y
 return out
def strip(poly,n):
 return clip(clip(poly,n,3.5),(-n[0],-n[1]),3.5)
def area(poly):
 return .5*abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(poly,poly[1:]+poly[:1])))
def exact(x,z,dx,dz,n):
 poly=[(x-dx/2,z-dz/2),(x+dx/2,z-dz/2),(x+dx/2,z+dz/2),(x-dx/2,z+dz/2)]
 core=strip(poly,(1.,0.))
 if n is None:return area(core)
 return area(core)+area(strip(poly,n))-area(strip(core,n))
def single(k,d,j,cache):
 p=d/'out.ipf';m=load(d/'meta.json')
 ns=[]
 with p.open() as f:
  f.readline();f.readline()
  for _ in range(2):
   v=f.readline().split()
   ns.append(np.linspace(float(v[1]),float(v[2]),int(v[0])))
  val=np.loadtxt(f)
 x,z=ns;dx=float(x[1]-x[0]);dz=float(z[1]-z[0])
 assert val.shape==(len(x),len(z)) and np.isfinite(val).all()
 assert max(abs(dx-float(m['dx_um'])),abs(dz-float(m['dz_um'])))<1e-6
 delta=1.5065**2-1.5**2
 raw=(val-1.5**2)/delta
 assert np.max(raw)<1.001 and np.min(raw)>-.001
 # Edge and domain checks. No normalization or clipping is applied to these native values.
 X=x[:,None];Z=z[None,:]
 angle=math.radians(float(m['angle_deg']))
 n=(math.cos(angle),-math.sin(angle)) if m['role']=='pair' else None
 half=(dx+dz)/2
 edge=((abs(abs(X)-3.5)<=half)+np.zeros_like(raw))>0
 center=(abs(X)<3.5)+np.zeros_like(raw)
 if n:
  side=abs(n[0]*X+n[1]*Z)
  edge|=abs(side-3.5)<half
  center=np.maximum(center,(side<3.5).astype(float))
 ideal=center.copy()
 for ix,iz in zip(*np.nonzero(edge)):
  ideal[ix,iz]=exact(x[ix],z[iz],dx,dz,n)/(dx*dz)
 total=exact(.5*(x[0]+x[-1]),.5*(z[0]+z[-1]),dx*len(x),dz*len(z),n)
 assert abs(ideal.sum()*dx*dz-total)<1e-6
 # Correct the known 5-decimal core rounding only in a separately reported diagnostic.
 roundtol=.5e-5/delta
 err=raw-ideal; measured=float(raw.sum()*dx*dz)
 scaled=(val-2.25)/(round(1.5065**2,5)-2.25)
 err2=abs(scaled-ideal)
 areaabs=float(np.sum(abs(err))*dx*dz)
 errmask=abs(err)>roundtol+1e-6
 rr=dict(id=k,control=m['registered_request'],role=m['role'],angle_deg=float(m['angle_deg']),step=dx,
  nx=len(x),nz=len(z),x0=x[0],x1=x[-1],z0=z[0],z1=z[-1],nlo=math.sqrt(np.min(val)),nhi=math.sqrt(np.max(val)),
  raw_integrated_area_um2=measured,exact_area_um2=total,defect_um2=measured-total,abs_cell_area_error_um2=areaabs,
  center_only_area_um2=float(center.sum()*dx*dz),center_mask_err_um2=float(abs(center-ideal).sum()*dx*dz),
  rel_area_error=float((measured-total)/total),edge_cell_count=int(edge.sum()),peak_fill_error=float(abs(err).max()),
  peak_rescaled_error=float(err2.max()),rounding_uncertainty=roundtol,beyond_rounding_count=int(errmask.sum()),unique_index_values=int(len(np.unique(val))),
  ipf_sha=sha(p),source_sha=sha(d/'design.ind'),output_key='native_index_export_only',claim_Yee=False)
 np.savez_compressed(cache/(k+'.npz'),x=x,z=z,n2=val,area_fraction=ideal)
 return rr
def extend(row,k,d,cache):
 vals={a:float(b) for a,b in re.findall(r'(?m)^((?:boundary|domain)_(?:min|max))\s*=\s*([0-9.\-]+)',(d/'design.ind').read_text())}
 with np.load(cache/(k+'.npz')) as data:
  x=data['x'][:,None];z=data['z'][None,:]
  actual=(data['n2']-1.5**2)/(1.5065**2-1.5**2)
  ideal=data['area_fraction']
 h=row['step'];inside=(x>=vals['boundary_min']+h/2)&(x<=vals['boundary_max']-h/2)&(z>=vals['domain_min']+h/2)&(z<=vals['domain_max']-h/2)
 ang=math.radians(row['angle_deg'])
 corner=(abs(abs(x)-3.5)<h)&(abs(abs(x*math.cos(ang)-z*math.sin(ang))-3.5)<2*h)
 delta=actual-ideal
 for key,mask in [('interior',inside),('interior_except_corners',inside&~corner),('corners',corner&inside),('pml_or_edge',~inside)]:
  if not mask.any():continue
  error=abs(delta[mask])
  row[key+'_exact_um2']=float(ideal[mask].sum()*h*h)
  row[key+'_area_bias_um2']=float(delta[mask].sum()*h*h)
  row[key+'_abs_error_um2']=float(error.sum()*h*h)
  row[key+'_peak_fill_error']=float(error.max())
  row[key+'_cells_above_1pct']=int((error>.01).sum())
 peak=np.unravel_index(np.argmax(abs(delta)*inside),delta.shape)
 row.update(interior_peak_x=float(x[peak[0],0]),interior_peak_z=float(z[0,peak[1]]),
            center_width_um=float(ideal[:,len(z[0])//2].sum()*h),native_width_um=float(actual[:,len(z[0])//2].sum()*h))
def main():
 cache=D/'index_fields';cache.mkdir(exist_ok=True)
 observations=[];status=[]
 for k,d,j in jobs('idx7_%'):
  q=cache/(k+'.json')
  if not q.exists():save(q,single(k,d,j,cache))
  row=load(q)
  assert row['ipf_sha']==j['outputs']['out.ipf']
  extend(row,k,d,cache)
  observations.append(row)
  status.append(dict(id=k,status='PARTIALLY_VALIDATED',evidence=D.name+'/index_actual.csv',reason='原生 XZ 介电常数、网格边界与解析多边形面积逐格对比。不能外推到全部交错分量。'))
 table(D/'index_actual.csv',observations);table(D/'index.science.csv',status)
 print(len(observations),[(r['id'],round(r['defect_um2'],6),round(r['peak_fill_error'],7)) for r in observations])
if __name__=='__main__':main()
