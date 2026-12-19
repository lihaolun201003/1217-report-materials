"""Three arcs, 18 physical planes per run, compare 4 matched runs in the same run frame.
Never promote a relative reading to absolute XT, or the loss deficit to received power.
"""
from projection import *
from triangle import sets,W
import collections
def sub(a,b):
 if a is None or b is None:return None
 return a-b
def normref(r,src,band):
 denom=unpack(src['bfundamental']);u=denom[np.argmax(abs(denom))]
 if abs(u)<1e-12:return None
 return unpack(r['fundamental' if band=='fund'else 'forward'])/np.sqrt(r['pin_guided'])*(u.conj()/abs(u))
def run():
 checks=read(W/'material_checks.csv');sci=[];records=[];fields={};by=collections.defaultdict(dict);raw=[]
 for k,d,j in jobs('trwave_%'):
  index=k.replace('trwave_','trmat_')
  assert sha(d/'design.ind')==sha(W/index/'design.ind')
  chk=[r for r in checks if r['id']==index]
  assert chk and all(u['status']=='PARTIALLY_VALIDATED'and u['ind_sha']==sha(d/'design.ind') for u in chk)
  log=(d/'log.txt').read_text(errors='replace')
  assert 'Using GPU Enabled Code'in log and 'GPU Device=0' in log
  f=W/'measure'/(k+'.json')
  if f.exists() and f.stat().st_mtime_ns>max([Path(__file__).with_name(x).stat().st_mtime_ns for x in ['tri_read.py','projection.py']]+[(R/'02_POWER_NORMALIZATION'/'yee.py').stat().st_mtime_ns]):
   r=load(f)
  else:
   r=one(k,d,j);save(f,r)
  assert r['design_sha']==sha(d/'design.ind')and r['digest']==sha(d/'out.tmn')
  m=r['meta'];s=m['route'];h=m['h'];case=(s,h,m['series'])
  ports={(p['port'],p['ordinal']):p for p in r['ports']};assert len(ports)==18
  ref=set(m['ports']);assert not ref-set(m['coordinates'])
  by[case][tuple(m['ports'][1:])]=k
  ok=all(p['launch_verified'] for p in ports.values())
  for p in ports.values():
   name=p['route']
   ptype=('input' if p['end']=='in' else 'through')if name==s else ('receiver' if name in ref else 'blank_probe')
   raw.append(dict(kind=ptype,members='|'.join(m['ports']),yaw=m['yaw'],domain=m['domain'],input_sha=r['design_sha'],tmn_sha=r['digest'],**p))
  fields[k]=ports
  sci.append(dict(id=k,status='PARTIALLY_VALIDATED'if ok else 'UNCONVERGED',evidence='03_DIRECTIONAL_CROSSTALK/triangle/wave_ports.csv',reason='材料截面合格，连续曲线局部端面六模投影。入射初筛'+('通过' if ok else '未通过')+'，不构成绝对标定。'))
 table(W/'wave_ports.csv',raw);table(D/'trwave.science.csv',sci)
 contrasts=[];receive=[];summary=[]
 for (s,h,series),members in by.items():
  cases=sets(s)
  if not all(tuple(q)in members for q in cases):continue
  ids=[members[tuple(q)]for q in cases];z=[fields[j]for j in ids]
  active=ids[-1]
  for ix in range(3):
   inc=[v[s+'_in',ix]for v in z];out=[v[s+'_out',ix]for v in z]
   assert all((r['xyz'],r['phi'])==(out[0]['xyz'],out[0]['phi']) for r in out)
   gate=all(r['launch_verified']for r in inc)
   for mode,f,g in [('fund','fund_db','LS_fund_db'),('all','guided_db','LS_db')]:
    for name,field in [('poynting',f),('weighted_fit',g)]:
     p=[r[field]for r in out]
     if None in p:continue
     loss0=-p[0];a,b,joint=[p[0]-u for u in p[1:]]
     vectors=[normref(r,l,mode)for r,l in zip(out,inc)] if field==f else []
     corr=None;corrdb=None
     if vectors and all(v is not None for v in vectors):
      q=vectors[-1]-vectors[1]-vectors[2]+vectors[0]
      corr=ri(q);corrdb=db(norm(q)**2)
     contrasts.append(dict(source=s,active=active,grid=h,series=series,ordinal=ix,band=mode,method=name,launch_pass=gate,receiver1=cases[1][0],receiver2=cases[2][0],
      alone_loss_db=loss0,IL_first=a,IL_second=b,IL_sum=a+b,IL_joint=joint,nonadditive_db=joint-a-b,additivity_screen=bool(abs(joint-a-b)<=.005 and gate),
      complex_inclusion_exclusion=corr,field_interaction_power_db=corrdb,run_order=ids,scope='relative to same isolated circular arc. Field gauges anchored to measured input. Local CW comparison only.'))
    for other,aux in enumerate(cases[1:3],1):
     target=aux[0]
     for end in ['in','out']:
      port=target+'_'+end
      t=[v[port,ix]for v in z];values=[r[f]for r in t]
      base=values[0];via=values[other];ghost=values[3-other];joint=values[3]
      floor=max(base,ghost) if None not in (base,ghost) else None
      margin=sub(joint,floor);proj=sub(joint,t[3][g]);status='UNRESOLVED' if margin is None or margin<10 else ('UNCONVERGED' if not gate or proj is None or abs(proj)>1 else 'PARTIALLY_VALIDATED')
      receive.append(dict(source=s,series=series,h=h,active=active,port=port,ordinal=ix,mode=mode,launch_pass=gate,readout=joint,reference_single=via,blank_no_arm=base,blank_without_receiver=ghost,margin=margin,
       joint_minus_single_db=sub(joint,via),poynting_minus_fit=proj,classification=status,absolute_xt_db=None,scope='matched receiver present in joint and isolated pair. No-arm blanks retain their measured power.'))
 table(W/'contrast.csv',contrasts);table(W/'receiver.csv',receive)
 for a in [x for x in contrasts if x['ordinal']==1 and x['method']=='poynting']:
  v=[x for x in contrasts if x['active']==a['active']and x['band']==a['band']]
  primary=[x for x in v if x['method']=='poynting'];alt=[x for x in v if x['method']=='weighted_fit']
  if len(primary)!=len(alt) or len(primary)!=3:continue
  method=max(abs(x['nonadditive_db']-y['nonadditive_db'])for x,y in zip(primary,alt))
  summary.append(dict(source=a['source'],active=a['active'],h=a['grid'],mode=a['band'],joint_db=a['IL_joint'],paired_sum_db=a['IL_sum'],error_db=a['nonadditive_db'],sign_stable=all(x['nonadditive_db']*a['nonadditive_db']>0 for x in v),
    max_projection_delta_db=method,nonadditivity_span_db=np.ptp([x['nonadditive_db']for x in primary]),stable_launch=all(x['launch_pass']for x in v),absolute=False))
 table(W/'sum_checks.csv',summary)
 print('ports',len(raw),'contrasts',len(contrasts),'receivers',len(receive))
if __name__=='__main__':run()
