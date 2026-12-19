"""Blind axial alignment and power checks. A power identity within a fitted subspace is not an absolute calibration."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from poynting import *
import traceback
C=P/'control_fields';C.mkdir(exist_ok=True)
def process(k,d,j):
 m=load(d/'meta.json');mon=m['monitors']
 t,q=twindows(d,m['stop'],m['periods'])
 z,u,a=[{name:w[i] for name,i in mon.items() if not name.endswith('_dft')} for w in q]
 grid=m['grid']
 pol=m['pol']
 direction='positive' if z['in']>0 and z['out']>0 else 'reversed' if z['in']<0 and z['out']<0 else 'unverified'
 az=0 if m['dir']>0 else 180
 sign=1 if z['in']>0 else -1
 r={};fields=[]
 for name,i in mon.items():
  if not name.endswith('_dft'):continue
  v=field(d,i,az,m['half'],pol,m['width'])
  key=name[:-4];r[key]=v
  fields.append(dict(id=k,label=key,phi=az,raw_flux=z[key],native_to_dft=z[key]/v['net'] if v['net'] else None,**v))
 P1=r['in'];P2=r['out']
 w=['in','m4','c0','p4','out']
 il0=il(z['out']*sign,z['in']*sign)
 ttl=il(u['out']*sign,u['in']*sign)
 span=np.ptp(10*np.log10(abs(np.asarray([z[px] for px in w]))))
 temporal=max(abs(10*math.log10(abs(z[px]/v[px]))) for px in w for v in (u,a))
 il_dft=il(sign*P2['net'],sign*P1['net']);il_modal=il(P2['positive'],P1['positive']);il_fund=il(P2['positive_fund'],P1['positive_fund'])
 inport=P1['positive'];exitport=P2['positive']
 shape=float(P1['positive_fund']/inport) if inport>1e-20 else None
 odd=(m['ported']=='FILE' and m['mode']>=2) or m.get('lp_control',False)
 excited_ok=(shape is not None and (shape<.02 if odd else shape>.98))
 if 'mix_fraction' in m:
  # Held-out superpositions test a prescribed family fraction. Do not include them as pure-mode tests.
  excited_ok=(shape is not None and abs(1-shape-m['mix_fraction'])<.02)
 # Inspection of source placement uses both independent signs and a measurement on the exterior of the launch.
 position_ok=bool(direction=='positive' and abs(z['back_of_source'])<.1*abs(z['in']))
 # The inherited y+ face points toward -Y, y- toward +Y. Project each normal onto the outward direction.
 six=old=None;ff={}
 if not m['half']:
  src=(d/'design.ind').read_text()
  monitors={int(i):dict(re.findall(r'([\w.]+)\s*=\s*(.*)',term)) for i,term in re.findall(r'(?m)^time_monitor (\d+)([\s\S]*?)end time_monitor',src)}
  for label in ('xp','xm','yp','ym','out','reverse_in'):
   term=monitors[mon[label]]
   phi=math.radians(float(term.get('phi',0)));theta=math.radians(float(term.get('theta',0)))
   unit=np.array([math.sin(phi)*math.cos(theta),math.sin(theta),math.cos(phi)*math.cos(theta)])
   pos=np.array([float(term.get('begin.'+key,0)) for key in 'xyz'])
   dot=float(unit@pos/np.linalg.norm(pos));assert abs(abs(dot)-1)<1.e-10
   ff[label]=int(round(dot))
  assert [ff[l] for l in ('xp','xm','out','reverse_in')]==[1,1,1,1]
  old=sum(z[x] for x in ff)/abs(z['in'])
  six=sum(z[x]*ff[x]for x in ff)/abs(z['in'])
 nativebox=z['closed']/abs(z['in']) if not m['half'] else None
 reverse=max(abs(z['reverse_in']+z['in']),abs(z['reverse_out']+z['out']))/abs(z['in'])
 app=[]
 for x in ['7.0','8.0','10.5']:
  if 'in'+x in z:app.append(il(sign*z['out'+x],sign*z['in'+x]))
 apertures=max(abs(aa-il0)for aa in app if aa is not None) if app else None
 alt=[]
 for end in ('in','out'):
  v=field(d,mon[end+'_dft'],az,m['half'],pol,m['width'],'2026')
  alt.append(v)
 alt_IL=il(alt[1]['positive'],alt[0]['positive'])
 record=dict(id=k,grid=grid,pol=pol,width=m['width'],half=m['half'],requested_dir=m['dir'],explicit=m.get('global_explicit',False),mode=m['mode'],launch=m['ported'],requested_power=m['power'],target_odd_fraction=m.get('mix_fraction',1 if odd else 0),held_out='mix_fraction' in m,phase=m['phase'],fp=m['precision'],extent=m['extent'],pml=m['pml'],ct=m['stop'],ct_actual=t[-1],shift=m['shift'],direction=direction,position_pass=position_ok,excitation_family_pass=excited_ok,field_input_fund_fraction=shape,native_flux_IL=il0,plane_span=span,time_IL_change=abs(il0-ttl) if il0 is not None and ttl is not None else None,temporal_dB=temporal,six_relative=six,pre_orientation_sum=old,normal_signs=json.dumps(ff),box_relative=nativebox,box_minus_six=(nativebox-six) if six is not None else None,sign_error=reverse,native_aperture_change=apertures,net_input=z['in'],net_output=z['out'],behind_source=z['back_of_source'],raw_behind_db=db(abs(z['back_of_source']/z['in'])),dft_IL=il_dft,modal_IL=il_modal,fund_IL=il_fund,alt_basis_IL=alt_IL,basis_IL_delta=abs(alt_IL-il_modal) if alt_IL is not None and il_modal is not None else None,net_in_dft=P1['net'],net_out_dft=P2['net'],forward_in_fit=inport,forward_out_fit=exitport,backward_in_fit=P1['negative'],fit_reflection_db=db(ratio(P1['negative'],inport)),fit_reverse_out_db=db(ratio(P2['negative'],inport)),net_modal_residual_fraction=ratio(P1['residual_flux'],abs(P1['net'])),absolute_net_scale=ratio(z['in'],P1['net']),dft_end_scale=ratio(z['out'],P2['net']),quad_IL=il(sign*P2['simpson'],sign*P1['simpson']),DFT_sha=sha(d/f"out_m{mon['in_dft']}_f1_ey.dat"),tmn_sha=sha(d/'out.tmn'))
 checks=[]
 for test,val,lim in [('position',0 if position_ok else 1,0),('mode_family',0 if excited_ok else 1,0),('IL_flux',il0,.005),('multi_plane',span,.005),('tail',temporal,.005),('box',nativebox,.001),('six',six,.001),('aperture',apertures,.005),('DFT',il_dft,.005),('modal',il_modal,.005),('alt_mode_basis',record['basis_IL_delta'],.005)]:
  if val is not None and abs(val)>lim:checks.append(test)
 record.update(failed='|'.join(checks),screen_pass=bool(not checks and position_ok and excited_ok and il_modal is not None),absolute_accepted=False)
 return dict(summary=record,fields=fields,windows=[z,u,a])
def run():
 ok=[];rows=[];fields=[];bad=[]
 for k,d,j in jobs('pnx_%'):
  try:
   p=C/(k+'.json')
   if not p.is_file() or p.stat().st_mtime_ns<max(Path(__file__).stat().st_mtime_ns,(P/'poynting.py').stat().st_mtime_ns):save(p,process(k,d,j))
   a=load(p);v=a['summary']
   assert v['tmn_sha']==j['outputs']['out.tmn']
   rows.append(v);fields.extend(a['fields'])
   ok.append(dict(id=k,status='PARTIALLY_VALIDATED' if v['screen_pass'] else 'UNCONVERGED',evidence='02_POWER_NORMALIZATION/standards_results.csv',reason=v['failed'] or '直波导本试件自洽。需跨网格、双向、模组和外部校准。'))
  except Exception as ex:
   bad.append([k,repr(ex)]);traceback.print_exc()
 closure=[]
 for row in rows:
  if row['half']:continue
  raw=load(C/(row['id']+'.json'))['windows'][0];normal=json.loads(row['normal_signs'])
  closure.append(dict(id=row['id'],h=row['grid'],launch=row['launch'],mode=row['mode'],pol=row['pol'],dir=row['requested_dir'],position=row['position_pass'],input=raw['in'],
   **{side+'_outward':raw[side]*sp for side,sp in normal.items()},signs=row['normal_signs'],pre_orientation=row['pre_orientation_sum'],outward_net=row['six_relative'],box=row['box_relative'],
   before_delta=row['pre_orientation_sum']-row['box_relative'],after_delta=row['six_relative']-row['box_relative'],sha=row['tmn_sha']))
 table(P/'six_face_closure.csv',closure)
 table(P/'standards_results.csv',rows);table(P/'standards_ports.csv',fields);table(P/'standards.science.csv',ok)
 save(P/'standards_audit.json',dict(processed=len(rows),failures=bad))
 print(len(rows),bad)
 assert not bad
 import yee
 yee.run()
 import calibration
 calibration.run()
if __name__=='__main__':run()



