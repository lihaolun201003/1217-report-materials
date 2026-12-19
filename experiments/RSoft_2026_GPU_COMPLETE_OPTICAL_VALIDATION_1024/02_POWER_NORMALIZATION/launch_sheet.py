"""New normal-incidence Huygens sheet controls. Formula derived before release of reserved tests.
The unknown internal code is not assumed to be exposed. Test two independent relative-admittance conventions.
"""
from fresnel import *
import math, cmath
def source(h,dt,n,ne=None,eta=1.):
 ns=n if ne is None else ne
 a=math.asin(n*h/dt*math.sin(math.pi*dt/1.31));b=math.pi*ns*h/1.31
 f=(1+eta*cmath.exp(1j*(a+b)))/(2*math.cos(a))
 v=(1-eta*cmath.exp(1j*(a-b)))/(2*math.cos(a))
 return dict(half_grid_rad=a,analytic_step_rad=b,phase_error_rad=a-b,y_ratio=eta,
  actuator_power=abs(f)**2,actuator_amplitude=abs(f),bias_db=db(abs(f)**2),
  back_power=abs(v)**2,back_to_front_db=db(abs(v/f)**2) if abs(v/f)>1e-14 else None)
def set_job(idx,tag,h,n,nsteps,pol=1,neff=None,fp=1):
 dt=1.31/nsteps;key='inject'+str(idx)+'_'+tag
 if neff=='grid':neff=source(h,dt,n)['half_grid_rad']*1.31/(math.pi*h)
 job0=job(h,0.,10.565+.00022*idx,pol,fp,ct=209.6,pml=3.6,backend='gpu',tag=key,window=12)
 d=R/job0['cwd'];m=load(d/'meta.json');p=d/'design.ind';assert not(d/'task.json').exists()
 s=p.read_text(encoding='ascii').replace('background_index = 1.5',f'background_index = {n:.14g}').replace('fdtd_time_step_auto = 1',f'fdtd_time_step_auto = 0\nfdtd_time_step = {dt:.15g}')
 if neff is not None:
  assert s.count('launch_normalization = 1')==2
  s=s.replace('launch_normalization = 1','launch_normalization = 1\nlaunch_neff = '+format(neff,'.14g'))
 # Match grid phases of first power plane and backward monitor by design.
 zrear=normal(m['probes'][0]['z']-round(4.68/h)*h)
 tail=s[s.rindex('monitor '+str(m['rear'])+'\n'):]
 assert '-10.8' in tail and -m['zmin']+zrear>1.
 s=s[:-len(tail)]+tail.replace('-10.8',str(zrear))
 p.write_text(s,encoding='ascii')
 m.update(test_family=tag,n1=n,n2=n,predicted_dt=dt,neff=neff,nsteps=nsteps,design_sha=sha(p),rear_z=zrear)
 save(d/'meta.json',m)
 params=dict(id=job0['id'],h=h,n=n,tag=tag,pol=pol,fp=fp,dt=dt,neff=neff,ind=m['design_sha'])
 primary=source(h,dt,n,neff)
 other=source(h,dt,n,neff,1. if neff is None else neff/n)
 return job0,dict(**params,**primary,admittance_alt_bias_db=other['bias_db'],admittance_alt_back_db=other['back_to_front_db'])
def schedule():
 args=[('nominal',.15,1.5,20),('nominal',.135,1.5,20),('nominal',.09,1.5,30),
   ('lowindex',.12,1.25,24),('highindex',.12,1.78,24),('largedt',.12,1.5,18),('smalldt',.12,1.5,40),
   ('orthogonal',.12,1.5,24,0),('requested64',.12,1.5,24,1,None,0),
   ('gridphase',.12,1.5,24,1,'grid'),('gridphase',.15,1.5,20,0,'grid'),
   ('gridphase',.18,1.5,16,1,'grid'),('gridphase64',.12,1.5,24,1,'grid',0),
   ('offset',.12,1.5,24,1,1.45),('offset',.12,1.5,24,1,1.62)]
 spec=[];data=[]
 for i,t in enumerate(args):
  j,v=set_job(i,*t);spec.append(j);data.append(v)
 table(D/'sheet_preregistered.csv',data)
 save(D/'sheet_hypothesis.json',dict(created=time.time(),geometry='normal TE or TM transverse periodic no interface, 3D',
   fit_parameters=0,forward_limit_db=.005,back_limit_db=1.,null='exact cancellation does not predict a finite floor',registered_before_execution=sha(D/'sheet_preregistered.csv'),
   script=sha(Path(__file__)),training_controls='6 original no-interface h values, n=1.5 automatic time step. Distinct controls are held out.'))
 atomic(D/'sheet.queue.jsonl',lambda p:p.write_text(''.join(json.dumps(j)+'\n' for j in spec)))
 print(len(spec))
if __name__=='__main__':schedule()
