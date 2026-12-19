"""Diagnostic net flux vs modal transport without propagating to a receiver."""
from read_front import *
from collections import defaultdict
def run():
 rows=[];curves=[];science=[];control=[];domains=[]
 for k,d,j in jobs('longflux_%'):
  if not k.startswith('longflux_'):continue
  m=load(d/'meta.json');a=m['angle'];h=m['h'];sig=sha(d/'design.ind')
  assert sig==m['sig']==j['inputs']['design.ind']
  assert sha(D/'jobs'/m['ref'][5:]/'design.ind')==m['ref_sha']
  t,y,flags=g.scalar_series(d)
  profiles=defaultdict(dict)
  for v in m['fluxes']:
   z=float(v['z']);col=v['net'];assert flags[col]==128
   w=trace(t,y[col]);p=float(w[-1])
   tail=w[t>=t[-1]-96*1.31]
   assert p>0
   profiles[v['span']][z]=dict(id=k,angle=a,h=h,y_top=m['actual_y'],narrow=m['actual_y']==m['y'],**v,tail8=p,tail96_span_db=db(max(tail)/min(tail))if min(tail)>0 else None)
  zc=m['plane_radius'][1];entry=-zc;end=zc
  for label,records in profiles.items():
   fit=[]
   for z,b in sorted(records.items()):
    b.update(relative_entry_db=db(b['tail8']/records[entry]['tail8']),same_z_fraction_physical=b['tail8']/profiles['physical'][z]['tail8'],phase='entry'if z==entry else 'exit'if z==end else 'interior')
    if abs(z)<.9*zc:fit.append([z,b['relative_entry_db']])
    curves.append(b)
   x,v0=np.array(fit).T;beta,alpha=np.polyfit(x,v0,1)
   resid=v0-beta*x-alpha
   rows.append(dict(id=k,angle=a,h=h,y_top=m['actual_y'],window=label,apx=b['apx'],apy=b['apy'],transfer_db=records[end]['relative_entry_db'],entrance=records[entry]['tail8'],
     terminal=records[end]['tail8'],span_along_db=np.ptp([t0['relative_entry_db']for t0 in records.values()]),interior_db_per_mm=1000*beta,max_interior_fit_residual_db=max(abs(resid)),rms_interior_fit_residual_db=float(np.sqrt(np.mean(resid**2))),
     interior_z_min=min(x),interior_z_max=max(x),sha=sig,scope='local axial slope fits show oscillations and drift, not an inferred real material attenuation'))
  out=one(k,d,j)
  ports={(p['ordinal'],p['port']):p for p in out['ports']}
  ref=load(D/'derived'/(m['ref']+'.json'))
  ref_ports={(p['ordinal'],p['port']):p for p in ref['ports']}
  for ix,z in enumerate(m['plane_radius']):
   p=ports[ix,'P2'];r=ref_ports[ix,'P2'];original=ports[ix,'P1'];t0=profiles['port']
   fg=db(t0[z]['tail8']/t0[-z]['tail8'])
   full=db(profiles['physical'][z]['tail8']/profiles['physical'][-z]['tail8'])
   control.append(dict(id=k,h=h,angle=a,y_top=m['actual_y'],same_domain=m['actual_y']==m['y'],ref=m['ref'],ordinal=ix,incident=original['pin_guided'],input_fund_fraction=p['input_fund_frac'],guided_db=p['guided_db'],fund_db=p['fund_db'],fit_db=p['LS_db'],net_db=fg,wide_db=full,
     native_8_db=db(p['flux']/p['pin_flux']),narrow_minus_wide=fg-full,wide_minus_modal=full-p['guided_db'],guide_minus_original=p['guided_db']-r['guided_db'],blank_terminal_minus_input_db=db(p['flux']/p['pin_flux']),
     net96=t0[z]['tail96_span_db'],launch=p['launch_verified'],absolute=False))
  delta=[z for z in control if z['id']==k]
  valid=all(z['launch'] and max(abs(z[q])for q in ['wide_db','guided_db','fund_db','fit_db','net96'])<.005 for z in delta if z['net96']is not None)and all(z['net96']is not None for z in delta)
  science.append(dict(id=k,status='PARTIALLY_VALIDATED'if valid else 'UNCONVERGED',evidence='03_DIRECTIONAL_CROSSTALK/transient/transport_checks.csv',reason='仅长距无损直导，导模和近全窗有符号通量分别核查，保留窄孔读数和重复性。'))
 table(W/'transport_slices.csv',curves);table(W/'transport_envelopes.csv',rows);table(W/'transport_checks.csv',control)
 table(D/'longflux.science.csv',science);print(len(rows),len(control))
if __name__=='__main__':run()
