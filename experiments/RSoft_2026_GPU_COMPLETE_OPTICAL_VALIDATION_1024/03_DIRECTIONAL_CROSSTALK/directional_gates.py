"""No imputation. Assess each measured port, direction and subspace separately.
Use fixed outward normals. A cross-port power numerator is the receiver projection,
and never a deficit of input minus through. Absolute variables are deliberately nullable.
"""
from pathlib import Path
import sys,collections
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import *
groups=collections.defaultdict
def number(x):return None if x is None or x=='' else float(x)
def maximum(x):
 v=list(x)
 return max(v) if v and all(z is not None and math.isfinite(z)for z in v) else None
def minimum(x):
 v=list(x)
 return min(v) if v and all(z is not None and math.isfinite(z)for z in v) else None
def extent(x):
 v=list(x)
 return max(v)-min(v) if len(v)>1 and None not in v else None
def paired_delta(a,b):
 return maximum(abs(x-y) if x is not None and y is not None else None for x,y in zip(a,b))
def ok(x,lim):return x is not None and abs(x)<=lim
def vec(x):return unpack(json.loads(x))
def charge(index):
 # A local receiver may see a coherent contaminant near the blank floor. The triangle
 # interval is a sensitivity scenario ONLY. The blank is not a bound on total error.
 details=[];meshes=[];sv=[];conds=[]
 for dom,file in [('half_or_full','paired_planes.csv'),('quarter','quarter_planes.csv')]:
  if not (D/file).exists():continue
  raw=read(D/file)
  for a in raw:
   for mode in ['all','fund']:
    through=a['role']=='through';tag='guided' if mode=='all' else 'fund'
    obs=number(a['IL_'+mode] if through else a['raw_'+tag+'_db']);blank=number(a['blank_'+tag+'_db'])
    rawdB=number(a['raw_'+tag+'_db'])
    if obs is None:continue
    gap=number(a['margin_db' if mode=='all' else 'blank_margin_fund'])
    alt=number(a['independent_metric_delta_db']) if mode=='all' else None
    b0=index.get((a['active_id'],a['ordinal'],a['port']))
    if b0 and through and mode=='all':
     b1=index.get((a['blank_id'],a['ordinal'],a['port']))
     if b1 and b1['LS_db']:alt=-(number(b0['LS_db'])-number(b1['LS_db']))-obs
    if b0 and mode=='fund' and b0.get('LS_fund_db'):
     b1=index.get((a['blank_id'],a['ordinal'],a['port']))
     if not through:alt=number(b0['LS_fund_db'])-obs
     elif b1 and b1.get('LS_fund_db'):alt=-(number(b0['LS_fund_db'])-number(b1['LS_fund_db']))-obs
    e=10**(-gap/20) if gap is not None and gap>-600 else None
    low=obs+20*math.log10(1-e) if not through and e is not None and e<1 else None
    high=obs+20*math.log10(1+e) if not through and e is not None else None
    details.append(dict(domain=dom,series=a['series'],key=a['key'],source=a['source'],angle=number(a['angle']),h=number(a['grid']),port=a['port'],mode=mode,role=a['role'],ordinal=int(a['ordinal']),x=number(a['distance']),raw=obs,
      active=a['active_id'],blank=a['blank_id'],launch=a['launch_pass']=='True',delivery=a.get('reference_delivery_pass')=='True',gap=None if through else gap,
      floor=number(a['floor_db']) if mode=='all' else blank,method_delta=alt,readout='relative IL' if through else '10log(P_modal/Pin_guided)',scenario_low=low,scenario_high=high))
  # Coherent blank sensitivity has no interpretation for a through reference.
 by=groups(list)
 for v in details:by[v['domain'],v['series'],v['source'],v['angle'],v['port'],v['mode'],v['h']].append(v)
 summary={}
 for k,data in sorted(by.items(),key=lambda r:-r[0][-1]):
  a=sorted(data,key=lambda x:x['ordinal'])
  if len(a)!=3:continue
  c=a[1];role=c['role'];through=role=='through';lim=.005 if through else 1.
  pos=[q['x'] for q in a];values=[q['raw']for q in a]
  gap=minimum(t['gap']for t in a)
  signal=through or (gap is not None and gap>=10)
  method=maximum(abs(t['method_delta'])if t['method_delta'] is not None else None for t in a)
  stable=extent(values);launch=all(t['launch'] for t in a)
  prior=[v for u,v in summary.items() if u[:-1]==k[:-1] and v['radii']==pos]
  prev=prior[-1]if prior else None
  delta=paired_delta(values,prev['readings']) if prev else None
  delivery=all(t["delivery"] for t in a)
  geo=launch and delivery and signal and ok(stable,lim)
  met=ok(method,lim)
  reason=[]
  if not launch:reason.append('input')
  if not delivery:reason.append('matched straight transport')
  if not signal:reason.append('floor')
  if not ok(stable,lim):reason.append('planes')
  if method is None:reason.append('independent fit not available per subspace')
  elif not met:reason.append('projection')
  if not prev:reason.append('mesh control pending')
  elif not ok(delta,lim):reason.append('mesh')
  elif not prev['plane_screen']:reason.append('other grid fails plane or floor')
  test=bool(geo and met and ok(delta,lim) and prev and prev['plane_screen'] and prev['projection_screen'])
  status='UNRESOLVED' if not signal else 'UNCONVERGED' if not geo or delta is not None and not ok(delta,lim) or method is not None and not met else 'PARTIALLY_VALIDATED'
  r={t:c[t] for t in ['domain','series','key','source','port','mode','role','angle','h','active','blank','readout']}
  r.update(radii=pos,readings=values,center_db=c['raw'],plane_span_db=stable,launch_pass=launch,reference_delivery_pass=delivery,margin_min_db=gap,limit_db=lim,projection_max_delta_db=method,projection_screen=met,
   blank_scenario_low=c['scenario_low'],blank_scenario_high=c['scenario_high'],plane_screen=geo,coarser_h=prev['h']if prev else None,coarser_center_delta_db=abs(c['raw']-prev['center_db'])if prev else None,
   coarser_delta_max_db=delta,adjacent_screen=test,status=status,checks='|'.join(reason)or'needs independent time, PML, incident, reciprocity and absolute power evidence',absolute_XT_db=None)
  summary[k]=r;meshes.append(r)
 # Compare fixed coordinates, unchanged input geometry. One controlled change per comparison.
 for k,r in summary.items():
  if r['series']=='far':
   for variant,why in [('farTime','stop time'),('farPML','PML'),('farShift','coordinate phase'),('far64','requested precision'),('farFull','symmetry'),('axswap','rotated reciprocal input')]:
    t=summary.get((k[0],variant,*k[2:]))
    if variant=='axswap':continue
    delta=paired_delta(t['readings'],r['readings']) if t and t['radii']==r['radii'] else None
    conds.append(dict(reference=r['key'],variant=variant,control=why,angle=r['angle'],port=r['port'],mode=r['mode'],h=r['h'],comparison=t['key']if t else None,delta_max_db=delta,lim=r['limit_db'],
     test_status='NOT_STARTED' if not t else ('UNRESOLVED' if not t['plane_screen'] or not r['plane_screen'] else 'PARTIALLY_VALIDATED' if ok(delta,r['limit_db']) else 'UNCONVERGED'),absolute=False))
 table(D/'directional_gates.csv',meshes);table(D/'directional_controls.csv',conds)
 table(D/'directional_floors.csv',details)
 return summary
def matrix(index,screen):
 # For each physical port choose the incoming *measured* fundamental vector, phase
 # gauge fixed by its largest component. It is paired with its complex conjugate
 # as the outgoing vector in the reciprocal orthonormal frame. Columns require a true solve.
 # The six-mode return, conversion and radiation are not recovered from this block.
 by=groups(dict);columns=[];checks=[];blocks=[]
 for a in index.values():
  if a['active']!='True' or a['id'].startswith('quad_') or not a['fundamental']:continue
  k=(a['series'],float(a['angle']),float(a['grid']),int(a['ordinal']))
  by[k][a['source'],a['port']]=a
 for k,q in sorted(by.items()):
  ports=['P1','P2','P3','P4'];z=list(v for v in ports if (v,v)in q)
  if len(z)<2:continue
  u={};amp={}
  for name in z:
   v=vec(q[name,name]['bfundamental']);dominant=v[np.argmax(abs(v))]
   if abs(dominant)<1.e-18:break
   amp[name]=norm(v)*dominant/abs(dominant);u[name]=v/amp[name]
  if len(u)!=len(z):continue
  M=np.zeros((len(z),len(z)),complex);okall=all(q[p,p]['launch_verified']=='True'for p in z)
  s,a,h,n=k
  base=dict(series=s,angle=a,grid=h,ordinal=n,n_sources=len(z),ports='|'.join(z),launch_all=okall,dimension_complete=len(z)==4)
  hits=[]
  for i,src in enumerate(z):
   for j,dst in enumerate(z):
    raw=q[src,dst]
    assert float(raw['distance_um'])==float(q[dst,dst]['distance_um'])
    M[j,i]=u[dst].T@vec(raw['fundamental'])/amp[src]
    r=screen.get(('half_or_full',s,src,a,dst,'fund',h),{})
    columns.append(dict(**base,source=src,receive=dst,raw_id=raw['id'],distance=raw['distance_um'],S_re=M[j,i].real,S_im=M[j,i].imag,
      S_power_db=db(abs(M[j,i])**2),phase_deg=np.angle(M[j,i],deg=True),incident_fraction=number(q[src,src]['input_fund_frac']),src_basis=ri(u[src]),dst_basis=ri(u[dst]),
      modal_gate=r.get('status'),absolute_S=False))
    if i<j:hits.append((i,j))
  for i,j in hits:
   x,y=M[j,i],M[i,j]
   checks.append(dict(**base,i=z[i],j=z[j],s_ji_re=x.real,s_ji_im=x.imag,s_ij_re=y.real,s_ij_im=y.imag,absolute_amplitude_defect=abs(x-y),symmetric_relative_defect=2*abs(x-y)/(abs(x)+abs(y))if abs(x)+abs(y)>0 else None,
    phase_delta_deg=float(np.angle(x*y.conjugate(),deg=True)),power_delta_db=db(abs(x/y)**2)if abs(y)>0 else None,absolute_S=False))
  H=np.eye(len(z))-M.conj().T@M
  blocks.append(dict(**base,reciprocity_norm=norm(M-M.T)/max(norm(M),1e-28),singular_max=np.linalg.svd(M,compute_uv=False)[0],min_eig_I_minus_SHS=np.linalg.eigvalsh(H).min(),
   unmeasured_channels='higher order, orthogonal fundamental polarization, unguided modes and any missing port. Not radiation.',absolute_S=False))
 table(D/'S_fundamental_complex.csv',columns);table(D/'S_reciprocity.csv',checks);table(D/'S_blocks.csv',blocks)
 return len(columns),len(blocks)
def run():
 idx={}
 for file in ['observations.csv','quarter_observations.csv']:
  if not (D/file).exists():continue
  for t in read(D/file):idx[t['id'],t['ordinal'],t['port']]=t
 s=charge(idx);n,m=matrix(idx,s)
 print('measurands',len(s),'S matrix elements',n,'blocks',m,'adjacent passes',sum(t['adjacent_screen'] for t in s.values()))
if __name__=='__main__':run()

