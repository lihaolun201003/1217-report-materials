"""Explicit S0=1 controls for field reconstruction (FullWAVE manual 5.B, App. D).
Test each declared launch convention empirically. No assumption of unit power on the monitor.
"""
from standards import *
def make(tag,pwr=1,scheme=None,unit=0,p0=0,h=.12,half=False,prio=8.75,**kw):
 key='raw_'+tag
 d=D/'standards'/key
 if (d/'task.json').exists():raise RuntimeError('job already issued')
 args=dict(h=h,pwr=pwr,half=half,extra='fdtd_p0_index = '+str(p0)+'\n'+'launch_power_unit = '+str(unit)+'\n',**kw)
 original,m=generate(**args)
 if scheme is not None:
  original=original.replace('launch_field 1\n','launch_field 1\n\tlaunch_normalization = '+str(scheme)+'\n')
 launch=re.findall(r'(?m)^\t(launch_\w+ = .+)$',original)
 deck='\n'.join(launch)+'\n'+original
 d.mkdir(exist_ok=True,parents=True);f=d/'design.ind'
 if not f.exists():f.write_text(deck,encoding='ascii')
 assert f.read_text()==deck
 save(d/'meta.json',dict(m,global_explicit=True,normalization_scheme=scheme,p0_idx=p0,power_unit=unit))
 if m['ported']=='FILE':
  for c in COMPONENTS:
   src=MODES/f"out_{c}.m{m['mode']:02d}";dst=d/f"mode_{c}.m{m['mode']:02d}"
   if not dst.exists():shutil.copyfile(src,dst)
   assert sha(src)==sha(dst)
 n=(2*(m['extent']+m['pml'])/h+1)**2*(1+(m['domain_z'][1]-m['domain_z'][0]+2*m['pml'])/h)*(.5 if half else 1.)
 cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
 return dict(id='pnx_'+key,lane='gpu',cmd=cmd,cwd=d.relative_to(R).as_posix(),expects=['out.tmn','log.txt','out.txt']+[f'out_m{i}_f1_{c}.dat'for name,i in m['monitors'].items()if name.endswith('_dft') for c in COMPONENTS],priority=prio,threads=1,ram=round(145+n*70/2**20),vram=round(250+n*80/2**20),gpu_limit=1 if n>=20e6 else (2 if n>9e6 else 4),timeout=10000,precision_requested='single')
if __name__=='__main__':
 jobs0=[make('nom1',prio=7.77),make('nom4',4,prio=7.78)]
 for i,(scheme,unit,power) in enumerate([(2,0,2),(2,1,2),(1,0,2),(2,0,.5),(2,1,.5)]):
  jobs0.append(make(f's{scheme}_u{unit}_p{power:g}',power,scheme,unit,prio=8.51+.012*i))
 jobs0+=[make('s2_norm',2,2,1,1,prio=8.59),make('s2_half',2,2,0,half=True,prio=8.61),make('s2_shift',2,2,0,shift=.25,prio=8.65),
         make('s2_single',2,2,0,width=4,prio=9.61),make('s2_reverse',2,2,0,sgn=-1,prio=9.62),make('s2_TE',2,2,0,pol=0,prio=9.64)]
 for h in [.15,.1,.08]:
  jobs0.append(make('s2_h%d'%round(1000*h),2,2,0,h=h,prio=(10.22 if h>.09 else 19.46)))
 for i in range(6):
  import numpy as np
  p=[np.linalg.norm(np.loadtxt(MODES/f'out_{n}.m{i:02d}',skiprows=4)) for n in ('ex','ey')]
  jobs0.append(make('s2_mode'+str(i),2,2,0,ported='FILE',mode=i,pol=int(p[1]>=p[0]),ct=190,prio=16.02+i*.018))
 atomic(D/'s0.queue.jsonl',lambda x:x.write_text(''.join(json.dumps(j)+'\n' for j in jobs0)))
 print('scheduled',len(jobs0))
