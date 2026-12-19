"""Long path timing experiment at unchanged material. Lock timing before reading waveforms."""
from controls import *
import re
W=D/'transient'
def ng(h,dt,n=1.503744386):
 t=math.pi*dt/1.31
 return n*math.cos(t)/math.sqrt(1-(n*h/dt*math.sin(t))**2)
def run():
 rows=[];plan=[]
 for i,(a,h,dt,extra,prio)in enumerate([(5,.24,.109167,308,10.745),(10,.2,.109167,225,10.746),(15,.18,.081875,170,11.019),(20,.18,.081875,165,11.021),(30,.18,.081875,150,11.023)]):
  v=ng(h,dt);old=D/'jobs'/f'lin_{a}_{round(1000*h)}_P1_off'
  meta=load(old/'meta.json')
  if (old/'log.txt').exists():
   dt=float(re.search('Auto Time Step = ([0-9.]+)',(old/'log.txt').read_text(errors='ignore'))[1]);v=ng(h,dt)
  dist=meta['source_radius']+meta['plane_radius'][-1];tau=dist*v;target=math.ceil(tau+extra)
  for j in build('front',a,h,'P1',prio,extra_ct=max(0,target-meta['ct'])):
   relabel(j,'new')
   d=R/j['cwd'];m=load(d/'meta.json')
   f0=D/'jobs'/d.name.replace('front_','lin_',1)/'design.ind'
   def phys(p):return re.sub(r'(?m)^fdtd_stop_time = .*$', '',p.read_text())
   assert phys(d/'design.ind')==phys(f0)
   plan.append(dict(id=j['id'],ref='port_'+f0.parent.name,angle=a,h=h,dt=dt,n_eff=1.503744386,n_group_yee=v,
      input_z=m['launch']['launch_position_z'],receiver_z=m['plane_radius'][-1],earliest=m['source_radius']+m['plane_radius'][0],distance=dist,expected_ct=tau,
      old_ct=meta['ct'],new_ct=m['ct'],extra_margin=extra,old_sha=sha(f0),new_sha=sha(d/'design.ind'),
      match_except_time=True,scope='central guided frequency packet delay on homogeneous axial Yee lattice; amplitude, arrival bandwidth and exact material filling not predicted'))
   rows.append(j)
 table(W/'timing_lock.csv',plan);save(W/'timing_lock.json',dict(created=time.time(),plan_sha=sha(W/'timing_lock.csv'),gate='First 50% axial averaging of normalized response within 5% of central group delay; net and guided loss at each section screened separately.'))
 commit('front',rows)
 print([(a['angle'],round(a['n_group_yee'],3),round(a['expected_ct']),a['old_ct'],a['new_ct'])for a in plan[::2]])
if __name__=='__main__':run()
