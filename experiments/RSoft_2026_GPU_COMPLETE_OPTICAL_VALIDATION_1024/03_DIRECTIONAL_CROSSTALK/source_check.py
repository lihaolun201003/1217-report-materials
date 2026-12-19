from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import *
def run():
 rows=[];modes=[]
 for kind,folder,prefix in [('prior',g.q.MODES,'out'),('orthogonal',R/'08_CROSSING_ANGLE_RESEARCH/mode','mode'),('new',R/'04_INTERLAYER_COUPLING/fem/ref_7m','out')]:
  for i in range(6):
   q=[g.field(folder/f"{prefix}_{k}.m{i:02d}")for k in ('ex','ey','hx','hy')]
   x,y=q[0][:2];v=np.stack([u[2] for u in q])
   s=g.flux(v);p=g.integrate(s,x,y);assert p>0
   a,b=map(norm,v[:2]);u,t=map(norm,v[2:])
   modes.append(dict(basis=kind,i=i,ex=a,ey=b,hx=u,hy=t,power=p,fraction_y=b*b/(a*a+b*b),peak_abs_E=np.max(abs(v[:2])),origin_x=g.integrate(s*x,x,y)/p,origin_y=g.integrate(s*y[:,None],x,y)/p,azimuth_odd_x=norm(v[1]+v[1,:,::-1])/max(b,1e-18),azimuth_odd_y=norm(v[1]+v[1,::-1,:])/max(b,1e-18)))
 for k,d,j in jobs('port_%'):
  m=load(d/'meta.json')
  if m['active']:continue
  p=next(r for r in m['probes'] if r['port']==m['src'] and r['ordinal']==1)
  x,y,v,typ=tangent(d,p['field'],p['phi'],m['half'],m['pol'])
  f=g.flux(v);n=g.integrate(f,x,y)
  a,b=map(norm,v[:2])
  s=abs(v[1]);ii,ij=np.unravel_index(np.argmax(s),s.shape)
  rows.append(dict(id=k,flux=n,centroid_x=g.integrate(x*f,x,y)/n,centroid_y=g.integrate(y[:,None]*f,x,y)/n,max_x=x[ij],max_y=y[ii],symmetry_x=norm(v[1]-v[1,:,::-1])/max(b,1e-18),fraction_y=b*b/(a*a+b*b)))
 table(D/'source_mode_inventory.csv',modes);table(D/'observed_incident.csv',rows)
if __name__=='__main__':run()

