"""Blind launch-power precompensation, fixed before any extended-aperture port observations.
Verify plane flux independently in raw units for the physical, non-PML support, in addition
to the original 18x18 um window. This never scales the observed field or any outputs.
"""
from remove_normalization import *
from launch_sheet import source
from yee import neffs,np
import re
def make_job(label,idx,h,extent,prio,adjust=True,ct=190,pml=2,sgn=1,fp=1):
 dt={.10:.0545833,.12:.0655,.15:.081875,.08:.0409375}[h]
 n=float(neffs(7)[idx]);u=source(h,dt,n)
 raw=2/u['actuator_power'] if adjust else 2.
 L=[np.linalg.norm(np.loadtxt(MODES/f'out_{n0}.m{idx:02d}',skiprows=4))for n0 in ('ex','ey')]
 job=make(label,raw,2,0,h=h,ported='FILE',mode=idx,pol=int(L[1]>=L[0]),ct=ct,prio=prio,extent=extent,pml=pml,sgn=sgn,fp=fp)
 d=R/job['cwd'];f=d/'design.ind';text=f.read_text(encoding='ascii');m=load(d/'meta.json')
 mm={};span=2*m['extent'];a=max(m['monitors'].values())+1
 assert text.count('launch_power = ')==2
 for key,z in zip(['in','c0','out'],[m['main'][0],0,m['main'][1]]):
  for field in [False,True]:
   i=a+len(mm);mm[key+('_dft'if field else '')]=i
   text+=monitor(i,(0,0,z),span,span,0 if sgn>0 else 180,0,0 if field else 128,field)
   if field:job['expects']+=[f'out_m{i}_f1_{c}.dat'for c in COMPONENTS]
 f.write_text(text,encoding='ascii')
 m.update(support_monitors=mm,source_compensation=adjust,source_factor=u['actuator_power'],target_mean=1.,predicted_dt=dt,predicted_support=raw*u['actuator_power']/2)
 save(d/'meta.json',m)
 if fp==0:
  job['ram']*=2;job['vram']*=2;job['gpu_limit']=1;job['precision_requested']='double'
 return job,dict(id=job['id'],mode=idx,dir=sgn,h=h,extent=m['extent'],pml=pml,ct=ct,dt=dt,n=n,fp=fp,source_calculation='unsplit scalar homogeneous sheet with analytical guided index; no measured coefficients',
   adjust=adjust,unit='time-averaged V2',request=raw,target=1.,prediction=m['predicted_support'],ratio_db=u['bias_db'],ind_sha=sha(f),metadata_sha=sha(d/'meta.json'))
def prepare(tag):
 spec=[];modes=[]
 if tag=='pilot':
  for idx in [2,0,5]:
   modes.append((f'deliver12_{idx}',idx,.12,12,10.645+.0008*idx))
 elif tag=='file10':
  for idx in range(6):modes.append((f's2_mode{idx}_100',idx,.10,12,11.325+.0008*idx,False))
 elif tag=='support':
  for idx in [3,1,4]:modes.append((f'deliver12_{idx}',idx,.12,12,11.026+.00003*idx))
  for idx in [2,0,3,5]:
   modes.append((f'deliver15_{idx}',idx,.15,12,11.167+.0005*idx))
   modes.append((f'deliverW_{idx}',idx,.12,15.6,11.572+.0005*idx))
   modes.append((f'deliver10_{idx}',idx,.10,12,12.29+.0005*idx))
  for idx in [0,2]:
   modes.append((f'deliverP_{idx}',idx,.12,12,11.574+.0005*idx,True,190,3.6))
   modes.append((f'deliverT_{idx}',idx,.12,12,11.576+.0005*idx,True,264))
   modes.append((f'deliverR_{idx}',idx,.12,12,11.578+.0005*idx,True,190,2,-1))
   modes.append((f'deliverD_{idx}',idx,.12,12,13.306+.0005*idx,True,190,2,1,0))
 else:raise ValueError(tag)
 forecast=D/('delivery_'+tag+'.csv')
 assert not forecast.exists()
 cases=[]
 for args in modes:
  j,m=make_job(*args);spec.append(j);cases.append(m)
 table(forecast,cases)
 save(D/('delivery_'+tag+'.json'),dict(epoch=time.time(),n=len(spec),plan_sha=sha(forecast),script_sha=sha(Path(__file__)),formula_sha=sha(D/'launch_sheet.py'),
    settings='frozen after original narrow receiver diagnostic, before any new simulation in this series; measured raw units, no learned output gain',
    gates='matched 3-plane physical support, measured input against predeclared prediction and separate delivered unity target, 0.005 dB. Also check sign, timing, positive forward guide, absolute E/H, net scalar and raw time/Dft, six faces, PML, aperture and mesh.'))
 atomic(D/('delivery_'+tag+'.queue.jsonl'),lambda p:p.write_text(''.join(json.dumps(j)+'\n'for j in spec)))
 print(tag,len(spec))
if __name__=='__main__':prepare(sys.argv[1])
