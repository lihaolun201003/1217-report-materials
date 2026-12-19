"""Reference aperture transport accounting for nonorthogonal Gram.
Model estimates on 48x48 um are reported separately from the measured finite-grid power."""
from yee import *
from launch_sheet import source
def qpow(A,x):return float(np.real(x.conj()@A@x))
@lru_cache(maxsize=6)
def full(kind):
 f,_=ref(7,kind);y,x=f[0].grid
 w,G,e,u,b=g.tapered_basis(f,x,y)
 return G,x,y
@lru_cache(maxsize=18)
def crop(width,h,kind):
 f,_=ref(7,kind);y,x=f[0].grid
 if abs(width)>x[-1]+1e-9 or abs(width)>y[-1]+1e-9:return None
 m=int(round(width/h));a=np.linspace(-width,width,2*m+1)
 _,G,ev,_,_=g.tapered_basis(f,a,a)
 return G
def review(k,d,j,extra=False):
 key=P/'yee_fits'/(k+'.json')
 if not key.exists():return []
 m=load(d/'meta.json')
 if m.get('p0_idx')!=0 or m['width']!=7 or m['ported']!='FILE' or m['normalization_scheme']!=2 or m['half']:return []
 s,b=load(key);dt=b[0]['dt'];ne=neffs(7)
 nominal=m['power']/2;h=m['h'];support=m['extent']
 if 'mix_power'in m:w=np.array(m['mix_power'],float)
 else:w=np.eye(6)[m['mode']]
 p0=sum(w[i]*source(h,dt,float(n))['actuator_power']for i,n in enumerate(ne))
 results=[]
 for kind in (['reference','independent'] if extra else ['reference']):
  gram,X,Y=full(kind)
  for r in sorted(b,key=lambda y:y['z']):
   label=r['plane']
   if kind=='reference':
    c=unpack(r['coeff'])[:6];measured=r['fwd']
    residual=r['weighted_residual']
   else:
    x,y,V,tag=tangent(d,m['monitors'][label+'_dft'],0,False,m['pol'])
    T=cached(tuple(x),tuple(y),m['width'],kind)
    res,*_=axial(T,V,h,dt,(r['z']-m['domain_z'][0])/h,m['dir'])
    c=unpack(res['coeff'])[:6];measured=res['fwd'];residual=res['weighted_residual']
   q=qpow(gram,c)
   GD=crop(support,h,kind)
   var=qpow(GD,c) if GD is not None else None
   inside=crop(m['aperture'],h,kind)
   # Clipping of a spatially normalized file, integration on a different sampling lattice, FDTD source factors and actual propagation change are distinct.
   fun=qpow(gram[:2,:2],c[:2])
   req=m.get('target_mean',nominal)
   results.append(dict(id=k,aperture=m['aperture'],support=support,kind=kind,h=h,dt=dt,plane=label,z=r['z'],weight_odd=sum(w[2:]),mode=m['mode'],nominal=nominal,target=req,
     measured=measured,assigned_field_scale=math.sqrt(nominal),sensor_db=db(measured/nominal),source_db=db(p0),sensor_minus_sheet_db=db(measured/(nominal*p0)),
     support_reconstructed=var,reference_reconstructed=q,ref_extent=X[-1],reference_truncation_db=db(measured/q),
     delivered_ref_db=db(q/req),delivered_support_db=db(var/req) if var else None,
     reconstructed_reference_minus_sheet_db=db(q/(nominal*p0)),support_minus_sheet_db=db(var/(nominal*p0)) if var else None,
     sensor_to_simulation_crop_db=db(measured/var) if var else None,interpolated_to_sensor_db=db(qpow(inside,c)/measured),relative_field_residual=residual,
     fund_subspace_db=db(fun/q) if fun>1.e-14 else None,abs_verified=False,
     note='measured = positive guided flux on finite window. Projection onto basis outside scan is model-dependent. No aperture correction in absolute database.',
     original_output=j['outputs']['out.tmn'],projected_input=sha(key)))
 return results
def run():
 rows=[];compare=[]
 for k,d,t in jobs('pnx_raw_%'):
  rows.extend(review(k,d,t,True))
 for a in rows:
  if a['kind']!='reference':continue
  b=next(q for q in rows if q['id']==a['id'] and q['plane']==a['plane'] and q['kind']=='independent')
  compare.append(dict(id=a['id'],mode=a['mode'],plane=a['plane'],h=a['h'],support=a['support'],aperture=a['aperture'],nominal=a['nominal'],
   sensor_db=a['sensor_db'],sheet_db=a['source_db'],finite_minus_ref=a['reference_truncation_db'],finite_minus_sheet=a['sensor_minus_sheet_db'],
   support_minus_sheet=a['support_minus_sheet_db'],ref_minus_sheet=a['reconstructed_reference_minus_sheet_db'],delivery_ref_db=a['delivered_ref_db'],
   delivery_ref_2_db=b['delivered_ref_db'],ref_method_delta=b['delivered_ref_db']-a['delivered_ref_db'],finite_method_delta=b['sensor_db']-a['sensor_db'],
   residual=a['relative_field_residual'],abs_verified=False))
 table(P/'absolute_port_components.csv',rows);table(P/'absolute_port_delta.csv',compare)
 print(len(rows),len(compare))
if __name__=='__main__':run()
