"""Transient proof for shallow crossing measurements.
Continuous independent comparison from monitor 128 using signed flux pre-saturation.
Do not grant time convergence for a settled through signal at a weak reflected port.
"""
from projection import *
from timefront import ng,W
from scipy.integrate import cumulative_trapezoid
def trace(t,s):
 # Rolling eight true periods with piecewise-linear end correction.
 width=8*1.31;C=cumulative_trapezoid(s,t,initial=0)
 x=t-width;k=np.searchsorted(t,x,side='right')-1;k=np.maximum(k,0)
 left=C[k]+.5*(x-t[k])*(s[k]+np.interp(x,t,s))
 return np.where(x>=t[0],(C-left)/width,np.nan)
def arrival(t,u,fraction):
 k=np.flatnonzero((u>=fraction)&np.isfinite(u))
 return t[k[0]] if k.size else None
def case(jid,d,j,b):
 m=load(d/'meta.json');dt=timestep(d)
 assert abs(dt-float(b['dt']))<1.e-7
 alpha=ng(m['h'],dt)
 t,y,flags=g.scalar_series(d)
 outputs=[]
 compact=dict(t=t)
 for i in range(3):
  pair={a['port']:a for a in m['probes']if a['ordinal']==i}
  u=pair['P1'];v=pair['P2']
  assert flags[u['net']]==flags[v['net']]==128
  a,b0=-trace(t,y[u['net']]),trace(t,y[v['net']])
  tail=t>t[-1]-8*1.31
  p=np.nanmedian(a[tail]);assert p>0
  tin=arrival(t,a/p,.5);tout=arrival(t,b0/p,.5)
  tis=arrival(t,a/p,.9);tos=arrival(t,b0/p,.9)
  dist=2*u['distance_um'];delay=dist*alpha
  dt50=tout-tin if tout is not None and tin is not None else None
  lim=t[-1]-tin-delay if tin is not None else None
  last=t>=t[-1]-32*1.31
  taildb=10*np.log10(b0[last]/a[last]) if np.min(b0[last])>0 and np.min(a[last])>0 else None
  def longspan(N):
   take=t>=t[-1]-N*1.31
   if np.min(a[take])<=0 or np.min(b0[take])<=0 or not np.all(np.isfinite(a[take]+b0[take])):return None
   return float(np.ptp(10*np.log10(b0[take]/a[take])))
  span96=longspan(96)
  q=compact; q['Pin_'+str(i)]=a/p;q['Pthrough_'+str(i)]=b0/p
  for port in ['P3','P4']:q[port+'_'+str(i)]=trace(t,y[pair[port]['net']])/p
  power=float(b0[-1]/a[-1])
  outputs.append(dict(id=jid,angle=m['angle'],h=m['h'],dt=dt,ct=m['ct'],ordinal=i,on=m['active'],time=m['series'],interplane_distance=dist,ng=alpha,expected_delay=delay,
    t50_input=tin,t50_output=tout,t90_input=tis,t90_output=tos,delay=dt50,observed_ng=dt50/dist if dt50 is not None else None,
    delay_residual_ct=dt50-delay if dt50 is not None else None,margin_to_nominal_after_input=lim,arrival_check=bool(dt50 is not None and abs(dt50/delay-1)<.05) if not m['active']else None,
    insufficient_time=bool(tout is None or lim is None or lim<0),tail_signed=power,tail_net_db=db(power),tail_32period_db_span=float(np.ptp(taildb)) if taildb is not None else None,
    tail_96period_db_span=span96,ramp_ct=b.get("ramp_ct",1.31),
    long_pass=bool(db(power) is not None and abs(db(power))<=.005 and span96 is not None and span96<=.005)if not m['active']else None,
    net_lossless_pass=bool(db(power) is not None and abs(db(power))<=.005 and taildb is not None and np.ptp(taildb)<=.005)if not m['active']else None,
    native_sha=sha(d/'out.tmn'),domain='net flux delay at through monitor only. No branch power criterion from this monitor.'))
 f=W/'timelines';f.mkdir(exist_ok=True)
 np.savez_compressed(f/(jid+'.npz'),**compact)
 return outputs
def run():
 plan=read(W/'timing_lock.csv');lock=load(W/'timing_lock.json');assert lock['plan_sha']==sha(W/'timing_lock.csv')
 obs={};rows=[];panels=[]
 for j,d,r in jobs('port_%'):
  q=next((x for x in plan if j in (x['id'],x['ref'])),None)
  if not q:continue
  assert sha(d/'design.ind')==q['new_sha' if q['id']==j else 'old_sha']
  if j==q['id']:assert lock['created']<r['start']
  z=case(j,d,r,q);rows+=z;obs[j]=z
 ramp=read(W/'ramp_lock.csv');lk=load(W/'ramp_lock.json');assert sha(W/'ramp_lock.csv')==lk['sha']
 for tag in ['steady','smooth']:
  for j,d,r in jobs('port_'+tag+'%'):
   q=next((x for x in ramp if j==x['id']),None)
   if q is None:continue
   assert sha(d/'design.ind')==q['sha'] and lk['created']<r['start']
   z=case(j,d,r,q);rows+=z;obs[j]=z
 trials=[]
 for q in ramp:
  z=obs.get(q['id'])
  for u in z or []:
   i=u['ordinal'];peer=obs.get(q['ref'],[{}]*3)[i]
   y=obs.get(q['id'].replace('smooth_','steady_'),[{}]*3)[i] if q['time_tag']=='smooth' else {}
   trials.append(dict(active=u['on'],case=q['id'],h=q['h'],angle=q['angle'],ordinal=i,tag=q['time_tag'],ct=q['new_ct'],ramp_ct=q['ramp_ct'],
     old_input=peer.get('t50_input'),arrival=u['t50_output'],input=u['t50_input'],delay=u['delay'],ng=u['observed_ng'],net_db=u['tail_net_db'],old_net=peer.get('tail_net_db'),
     span32=u['tail_32period_db_span'],span96=u['tail_96period_db_span'],old_span32=peer.get('tail_32period_db_span'),old_span96=peer.get('tail_96period_db_span'),pass96=u['long_pass'],
     default_net=y.get('tail_net_db'),default_span32=y.get('tail_32period_db_span'),default_span96=y.get('tail_96period_db_span'),
     span_ratio=u['tail_96period_db_span']/y['tail_96period_db_span']if y.get('tail_96period_db_span') and u['tail_96period_db_span'] is not None else None,
     scope='through signed flux versus incident. No modal or XT gate.'))
 table(W/'ramp_response.csv',trials)
 newer=read(W/'finish_lock.csv');ctl=load(W/'finish_lock.json');assert sha(W/'finish_lock.csv')==ctl['sha']
 qualified=[]
 for tag in ['finish','siteCW']:
  for j,d,r in jobs('port_'+tag+'%'):
   q=next((x for x in newer if j==x['id']),None)
   if q is None:continue
   assert sha(d/'design.ind')==q['new_sha']and ctl['created']<r['start']
   z=case(j,d,r,q);rows+=z;obs[j]=z
   for u in z:
    prior=obs.get(q['ref'],[{}]*3)[u['ordinal']]
    qualified.append(dict(id=j,angle=u['angle'],h=u['h'],active=u['on'],ordinal=u['ordinal'],old=q['ref'],old_ct=q['old_ct'],new_ct=q['new_ct'],budget_after96=q['new_final96_clearance'],n_group_prediction=u['ng'],n_group_measured=u['observed_ng'],
     old_tail=prior.get('tail_net_db'),new_tail=u['tail_net_db'],old_span96=prior.get('tail_96period_db_span'),new_span96=u['tail_96period_db_span'],screen96=u['long_pass'],t50=u['t50_output'],t90=u['t90_output'],replaced=q['replaced']))
 table(W/'finish_checks.csv',qualified)
 meshes=read(W/'mesh_lock.csv');ctrl=load(W/'mesh_lock.json');assert ctrl['sha']==sha(W/'mesh_lock.csv')
 mm={q['id']:q for q in meshes};geometry=[]
 for j,d,r in jobs('port_%'):
  if j not in mm:continue
  q=mm[j];assert ctrl['created']<r['start'] and sha(d/'design.ind')==q['sha']
  z=case(j,d,r,q);rows+=z;obs[j]=z
  for u in z:
   b=obs.get(q['ref'],[{}]*3)[u['ordinal']]
   geometry.append(dict(id=j,ref=q['ref'],h=u['h'],h0=q['old_h'],ordinal=u['ordinal'],angle=u['angle'],active=u['on'],ct=u['ct'],delay=u['delay'],expected=u['expected_delay'],net_db=u['tail_net_db'],ref_net_db=b.get('tail_net_db'),span96=u['tail_96period_db_span'],ref_span96=b.get('tail_96period_db_span'),arrival=u['arrival_check'],net_pass=u['long_pass']))
 table(W/'mesh_timing.csv',geometry)
 for q in plan:
  short=obs.get(q['ref']);long=obs.get(q['id'])
  if not short:continue
  for i,s in enumerate(short):
   t=long[i] if long else {}
   panels.append(dict(original=q['ref'],extension=q['id'],angle=q['angle'],h=q['h'],ordinal=i,active=s['on'],short_ct=q['old_ct'],late_ct=q['new_ct'],
      ng_est=s['ng'],ng_measured=t.get('observed_ng'),arrival_confirmed=t.get('arrival_check'),predicted_delay=s['expected_delay'],observed_ct_delay=t.get('delay'),short_after_prediction=s['margin_to_nominal_after_input'],
      first_shortfall=s['insufficient_time'],short_net_db=s['tail_net_db'],late_net_db=t.get('tail_net_db'),late_pass=t.get('net_lossless_pass'),late_span=t.get('tail_32period_db_span'),
      scope='matched source and grid, only stop time changes, live/blank separate'))
 table(W/'arrival.csv',rows);table(W/'time_contrast.csv',panels)
 print(len(rows),len(panels))
if __name__=='__main__':run()
