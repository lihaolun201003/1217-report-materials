"""Check timing from measured net flux, not a default-envelope assumption.
Fixed hypotheses measured at real P1 probes. P2 measurements are an out-of-plane test.
"""
from timefront import *
import numpy as np
def check():
 table0=[];curve=[];stats=[]
 for k in sorted((W/'timelines').glob('port_smooth*.npz'))+sorted((W/'timelines').glob('port_finish*.npz')):
  if not k.stem.endswith('_off'):continue
  y=np.load(k);t=y['t'];d=D/'jobs'/k.stem[5:];m=load(d/'meta.json')
  ramp=float(re.search(r'(?m)^fdtd_ramp_time = ([0-9.]+)',(d/'design.ind').read_text())[1])
  dt=float(re.search(r'Auto Time Step = ([0-9.]+)',(d/'log.txt').read_text())[1])
  index=ng(m['h'],dt)
  for i,r in enumerate(m['plane_radius']):
   for port,p,a in [('P1','Pin_',m['source_radius']-r),('P2','Pthrough_',m['source_radius']+r)]:
    x=y[p+str(i)];x=x/np.median(x[t>t[-1]-10.48])
    fractions=np.array([.01,.05,.1,.25,.5,.75,.90,.95,.99])
    if not np.all(np.array([np.any(x>=u)for u in fractions])):continue
    u=[np.flatnonzero(x>=q)[0] for q in fractions]
    hits=np.array([np.interp(q,x[v-1:v+1],t[v-1:v+1]) for q,v in zip(fractions,u)])
    for model,power,factor in [('A',2,1.),('B',4,2.),('C',4,1.),('D',2,2.)]:
     rise=factor*ramp*2*np.arcsin(fractions**(1./power))/math.pi
     expected=a*index+4*1.31+rise
     lag=hits-expected
     align=np.median(lag);shape=np.max(abs(lag-align))
     stats.append(dict(id=k.stem,angle=m['angle'],h=m['h'],ramp_ct=ramp,ordinal=i,port=port,model=model,exponent=power,multiplier=factor,measured10_90_ct=hits[6]-hits[2],predicted10_90_ct=rise[6]-rise[2],rms_error_ct=np.sqrt(np.mean(lag**2)),median_delay_offset_ct=align,max_shape_error_ct=shape,
      admission='post-hoc timing candidate, pulse definition not inferred from file syntax'))
     for q,v,b,e in zip(fractions,hits,expected,lag):table0.append(dict(id=k.stem,angle=m['angle'],h=m['h'],ordinal=i,port=port,ramp=ramp,model=model,level=q,hit=v,expected=b,error=e))
    timing=dict(id=k.stem,angle=m['angle'],h=m['h'],ordinal=i,port=port,ramp_ct=ramp,ng=index,length=a,stop=m['ct'],observed99=hits[-1])
    for m0 in [8,32,96]:
     b=a*index+2*ramp+(4+m0)*1.31
     timing['target_'+str(m0)]=b;timing['margin_'+str(m0)]=m['ct']-b
    curve.append(timing)
 table(W/'rise_probe.csv',table0);table(W/'rise_summary.csv',stats);table(W/'rise_policy.csv',curve);print(len(curve))
if __name__=='__main__':check()
