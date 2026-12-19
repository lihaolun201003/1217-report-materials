"""CW source turn-on. Manual p.46 and fdtd_ramp_time. All else fixed."""
from timefront import *
def aligned(p):
 return re.sub(r'(?m)^fdtd_(?:stop|ramp)_time = .*\n','',p.read_text())
def run():
 assert not (W/'ramp_lock.json').exists()
 base=read(W/'timing_lock.csv')
 rows=[];plan=[]
 for a,h,target,prio,alt in [(5,.24,1750,10.955,11.58),(10,.20,820,10.957,11.287),(15,.18,560,11.048,11.383),(20,.18,515,11.402,11.665),(30,.18,465,11.405,11.677)]:
  for tag,ramp,priority in [('smooth',157.2,prio),('steady',1.31,alt)]:
   old=make(a,h)[1]
   for j in build(tag,a,h,'P1',priority,extra_ct=target-old['ct'],extra=f'fdtd_ramp_time = {ramp}\n' if tag=='smooth' else ''):
    relabel(j,'new')
    d=R/j['cwd']; m=load(d/'meta.json')
    ref=j['id'].replace(tag+'_','front_',1)
    b=next(x for x in base if x['id']==ref)
    f0=D/'jobs'/ref[5:]/'design.ind'
    assert aligned(d/'design.ind')==aligned(f0)
    assert sha(f0)==b['new_sha']
    assert m['ct']==target
    q=dict(id=j['id'],ref=ref,angle=a,h=h,dt=b['dt'],active=m['active'],ramp_ct=ramp,time_tag=tag,old_ct=b['new_ct'],new_ct=target,
      predicted_t50=float(b['expected_ct'])+.5*ramp+4*1.31,sha=sha(d/'design.ind'),ref_sha=sha(f0),locked_geometry=True)
    plan.append(q);rows.append(j)
 table(W/'ramp_lock.csv',plan);save(W/'ramp_lock.json',dict(created=time.time(),sha=sha(W/'ramp_lock.csv'),hypothesis='CW rise 120 periods vs default one reduces broadband tails. Measure last 32-cycle span and 96-cycle span from rolling 8-period flux. Require every blank through plane within 0.005 dB of lossless, both spans <=0.005 and independent modal checks retained. No claim of convergence from blank alone.'))
 commit('ramp',rows)
if __name__=='__main__':run()
