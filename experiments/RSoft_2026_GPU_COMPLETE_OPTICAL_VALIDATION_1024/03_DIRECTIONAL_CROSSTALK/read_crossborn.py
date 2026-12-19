"""Locked vs subsequent RSoft observations. Never infer a second beam from symmetry as data."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent;W=D/'crossborn'
def run():
 lock=load(W/'forecast_lock.json')
 assert lock['hash_forecast']==sha(W/'forecast.csv')
 assert sha(D/'cross_kernel.py')==lock['script']
 forecast=read(W/'forecast.csv')
 ready=all((W/'survey'/q).is_file() for q in ('summary.json','sensitivity.csv'))
 base=read(W/('survey/sensitivity.csv' if ready else 'pilot/dispersion.csv'))
 mesh={(float(r['angle']),r['receive'],float(r['h'])):r for r in base}
 rows=[];out=[];lookup={}
 with sqlite3.connect(A/'jobs.sqlite',timeout=25)as c:
  states={k:(status,start,R/json.loads(m)['cwd'])for k,status,m,start in c.execute("select id,state,spec,start from jobs where id glob 'port_*' or id glob 'quad_*'")}
 for a in read(D/'directional_gates.csv'):
  ab=a['port'];k=a['active'];kind=a['mode'];setname=a['series']
  if kind not in ('all','fund') or ab not in ('P3','P4') or a['source']!='P1':continue
  angle=float(a['angle']);h=float(a['h']);slot=(angle,ab,h)
  if slot not in mesh or not a['center_db']:continue
  t0=states[k][1];d=states[k][2];log=(d/'log.txt').read_text(errors='replace')
  dt=re.search(r'FDTD Auto Time Step = ([\d.eE+-]+)',log)
  if dt is None or abs(float(dt[1])-float(mesh[slot]['dt']))>1e-7:continue
  m=mesh[slot];col=f'branch_{kind}_db'
  registered=next((x for x in forecast if k in x['registered_for'].split('|')and ab==x['receive']),None)
  if registered:
   assert registered['receive']==ab and float(registered['angle'])==angle and abs(float(registered['h'])-h)<1e-10
   assert abs(float(m[col])-float(registered[col]))<1e-5
   assert t0>lock['epoch'];predict=float(registered[col])
  elif m[col]:predict=float(m[col])
  else:continue
  c0=mesh.get((angle,ab,0.),{}).get(col)
  a0=float(a['center_db']);ds=a0-predict
  ok_read=all(a[j]=='True'for j in ('launch_pass','projection_screen','plane_screen'))and a['margin_min_db'] and float(a['margin_min_db'])>=10
  test=bool(registered) and ok_read
  row=dict(active=k,blank=a['blank'],series=setname,port=ab,angle=angle,h=h,dt=float(dt[1]),mode=kind,scope='scalar phase response vs six-vector or two-vector measurement, no scale fit',preregistered=bool(registered),age_since_lock_s=round(t0-lock['epoch'],2),launch_ok=a['launch_pass'],measured_status=a['status'],physical_measurement=False,center_native_db=a0,phase_prediction_db=predict,zero_mesh_prediction_db=c0,native_minus_phase_db=ds,center_error_below_one=abs(ds)<=1.,noise_margin_min=a['margin_min_db'],plane_span=a['plane_span_db'],compared_after_readout_checks=bool(ok_read),blind_test_pass=abs(ds)<=1 if test else None,
   input_sha=sha(d/'design.ind'),forecast_sha=lock['hash_forecast'] if registered else None,
   coarser='',predicted_step_db=None,observed_step_db=None,step_error_db=None,step_error_pass=None,absolute_xt_db=None)
  rows.append(row)
  lookup[setname,angle,ab,h,kind]=row
 for r in rows:
  sibs=[q for q in rows if q['series']==r['series'] and q['angle']==r['angle'] and q['port']==r['port'] and q['mode']==r['mode']and q['h']>r['h']]
  if not sibs:continue
  b=min(sibs,key=lambda x:x['h'])
  readout=r['compared_after_readout_checks'] and b['compared_after_readout_checks']
  observed=r['center_native_db']-b['center_native_db'];pred=r['phase_prediction_db']-b['phase_prediction_db']
  r.update(coarser=b['active'],predicted_step_db=pred,observed_step_db=observed,step_error_db=observed-pred,step_error_pass=abs(observed-pred)<=1 if readout else None)
 for f in forecast:
  for k in f['registered_for'].split('|'):
   for kind in ['all','fund']:
    r=next((b for b in rows if b['active']==k and b['port']==f['receive']and b['mode']==kind),None)
    state=states.get(k,['UNREGISTERED'])[0]
    if k.startswith('quad_') and f['receive']=='P4':
     assert r is None
     state='EXCLUDED_BY_SYMMETRY'
    elif r:state='FAIL' if r['blind_test_pass']==False else 'PASS' if r['blind_test_pass']==True else 'READOUT_NOT_ACCEPTED'
    elif state=='COMPLETED':state='PENDING_PAIRED_READOUT'
    out.append(dict(active=k,mode=kind,port=f['receive'],angle=f['angle'],h=f['h'],prediction_db=f[f'branch_{kind}_db'],state=state,
      center_db=r['center_native_db']if r else None,error_db=r['native_minus_phase_db']if r else None,step_error_db=r['step_error_db']if r else None,
      forecast=lock['hash_forecast'],forecast_local=lock['local'],absolute_xt_db=None))
 table(W/'phase_check.csv',rows);table(W/'forecast_test.csv',out)
 print('fit-free comparisons',len(rows),'blind center',sum(r['state']=='PASS' for r in out),'fails',sum(r['state']=='FAIL' for r in out))
if __name__=='__main__':run()
