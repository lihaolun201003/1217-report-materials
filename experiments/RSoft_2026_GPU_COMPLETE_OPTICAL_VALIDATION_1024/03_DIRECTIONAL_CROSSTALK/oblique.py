"""Diagnose four-port incident purity independently of the scatterer.
RSoft uses a global-axis source plane. Sensors must clear the whole inclined aperture.
Launch-index tests use only the numerical dispersion relation, no downstream fits.
"""
from fixed_ports import *
def front(h,deg,dt):
 t=math.radians(deg);neff=1.503744386
 tang=math.tan(t);k=neff*h/dt*math.sin(math.pi*dt/1.31)
 def trans(z):return math.asin(min(1.,tang*math.sin(z)))
 def rule(z):return math.sin(z/2)**2+math.sin(trans(z)/2)**2-k*k
 z=brentq(rule,0.,math.pi/2)
 x=trans(z)
 nphase=math.hypot(x,z)*1.31/(2*math.pi*h);nt=x/math.sin(t)*1.31/(2*math.pi*h)
 return dict(x_phase=x,z_phase=z,energy_deg=math.degrees(math.atan2(math.sin(x),math.sin(z))),phase_deg=math.degrees(math.atan2(x,z)),numerical_phase_index=nphase,tangential_launch_neff=round(nt,11),wavevector_index=launch_index(h,deg,dt))
def program():
 q=[];defs=[]
 def add(tag,a,h,src,prio,rad,box,method,rot=0):
  phi=a+rot if src in ['P3','P4'] else rot
  local=abs((phi+45)%90-45);dt=.081875 if h in (.18,.15) else .0655 if h==.12 else 1.31/24
  model=front(h,local,dt)if local>1.e-7 else {}
  value=model.get('tangential_launch_neff' if method=='group' else 'wavevector_index') if method!='default' else None
  rear=round(math.ceil((8.*math.tan(math.radians(local))+2.4)/h-1e-8)*h,9)if local>1.e-7 else 1.5
  batch=build(tag,a,h,src,prio,rot=rot,neff_launch=value,fixed=rad,box_size=box,pml=2.4,rear_dist=rear)
  for j in batch:
   relabel(j,'new')
   d=R/j['cwd'];m=load(d/'meta.json');ang=math.radians(m['ports'][src])
   tx=abs(m['rear_xyz'][0])+abs(math.cos(ang))*m['aperture'];tz=abs(m['rear_xyz'][2])+abs(math.sin(ang))*m['aperture']
   assert tx<=box[0]-.8 and tz<=box[2]-.8,(tx,tz,box)
   gap=rear*math.cos(math.radians(local))-m['aperture']*math.sin(math.radians(local))
   assert gap>=1.49 and j['ram']<5700 and j['vram']<7110
   defs.append(dict(id=j['id'],launch_rule=method,theta=a,src=src,rot=rot,grid=h,tilt_rel_to_axis=local,dt_assumed=dt,neff=value,rear_um=rear,rear_min_gap=gap,
      aperture_clearance=min(t['clearance_um'] for t in m['probes']),rad=rad,box=box,**model,design_sha=sha(d/'design.ind')))
   q.append(j)
 small=[19.8,21.6,23.4,34.2];b1=(41.4,10.8,41.4)
 add('rear',45,.18,'P3',8.36,small,b1,'phase')
 add('rear',45,.15,'P3',13.61,small,b1,'phase')
 for i,src in enumerate(['P1','P2','P4']):add('rear',45,.18,src,14.16+i*.01,small,b1,'phase')
 # The two arms see the same absolute tilt relative to their own principal coordinate axes.
 mid=[21.6,23.4,25.2,32.4];b2=(40.5,10.8,40.5)
 for i,src in enumerate(['P1','P3']):
  add('grp',45,.18,src,9.56+.01*i,mid,b2,'group',22.5)
  add('phase',45,.18,src,14.61+.01*i,mid,b2,'phase',22.5)
 # Physical ±45 degrees in the same box, 3 test planes with 15 um separation from the crossing arm.
 long=[32.4,34.2,36.,48.6];b3=(52.2,10.8,52.2)
 for i,src in enumerate(['P1','P3','P2','P4']):add('long',45,.18,src,15.31+i*.01,long,b3,'phase')
 for a in [60,75]:
  for src in ['P1','P2','P3','P4']:
   add('grp',a,.18,src,15.93+.001*len(q),mid,(41.4,10.8,41.4),'group')
 # Independent rotation control with the other arm axis-aligned. Not used as a fixed-grid S transpose check.
 for a in [45,60,75]:
  add('axswap',a,.18,'P3',13.5+.001*len(q),[21.6,23.4,25.2,30.6],(34.2,10.8,34.2),'default',180-a)
 table(D/'tilted_controls.csv',defs);commit('rear',q)
if __name__=='__main__':program()

