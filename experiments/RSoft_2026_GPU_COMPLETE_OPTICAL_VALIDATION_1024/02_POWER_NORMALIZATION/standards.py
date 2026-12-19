"""Alignment without empirical calibration. Coordinates are specified in um.
The measured stock deck is retained; all new physical inputs have separate IDs."""
import sys,os,json,hashlib,math,shutil
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent
G=H/'RSoft_OPTICAL_VALIDATION_PHASE5/G_fullwave_power_normalization'
sys.path.insert(0,str(G))
from queue_g import monitor,straight,MODES,COMPONENTS
def normal(x):return int(x) if abs(x-round(x))<1e-10 else round(x,10)
def generate(h=.12,pol=1,width=7,sgn=1,mode=0,half=False,extent=12,pml=2,ct=165,pwr=1,phase=0,fp=1,shift=0.,a=9,ported='WGMODE',extra='',ratio=1.,ns=8):
 # z=-6,0,+6 and side faces. All axial flux positions share a normalized grid phase.
 snap=lambda z:normal(round(z/h)*h)
 z=snap(13.8);s=snap(10.2);inner=snap(6);core=[-inner,inner]
 extent=snap(extent)
 ph=0 if sgn>0 else 180.
 m=dict(h=h,grid=h,pol=pol,width=width,dir=sgn,mode=mode,half=half,extent=extent,pml=pml,stop=ct,power=pwr,phase=phase,precision=fp,shift=shift,aperture=a,ported=ported,source_z=-s*sgn,domain_z=[-z+shift*h,z+shift*h],main=[-sgn*inner,sgn*inner],periods=ns)
 header=dict(fdtd_gpu=1,fdtd_gpu_device=0,fdtd_mpi_enable=0,fdtd_float=fp,sim_tool='ST_FULLWAVE',dimension=3,eim=0,structure='STRUCT_CHANNEL',profile_type='PROF_STEPINDEX',free_space_wavelength=1.31,background_index=1.5,delta=.0065,width=width,height=width,grid_size=h,grid_size_y=h,step_size=h,boundary_min=-extent,boundary_max=extent,boundary_min_y=0 if half else -extent,boundary_max_y=extent,domain_min=m['domain_z'][0],domain_max=m['domain_z'][1],alpha=0,background_alpha=0,polarization=pol,fdtd_stop_time_auto=0,fdtd_stop_auto=0,fdtd_stop_time=ct,fdtd_time_step_auto=1,fdtd_monitor_time_auto=0,fdtd_monitor_time=.131,fdtd_optimize_warned=1,fdtd_pml_width_x=pml,fdtd_pml_width_y=pml,fdtd_pml_width_z=pml,fdtd_dft_cw_timewindow=f'{ns}*free_space_wavelength')
 if half:header.update(fdtd_bc_bottom='FDTD_BC_SYMMETRIC')
 if ratio!=1:header.update(fdtd_time_step_auto=0,fdtd_time_step=h/math.sqrt(3)*ratio)
 t=extra+''.join(f'{u} = {w}\n' for u,w in header.items())
 t+="\nsegment 1\n\tbegin.z = -24\n\tend.z = 24\n\textended = 1\nend segment\n\npathway 1\n\t1\nend pathway\n\n"
 launch=dict(launch_pathway=1,launch_type='LAUNCH_'+ported,launch_position_z=-s*sgn,launch_angle=ph,launch_tilt=0,launch_power=pwr,launch_phase=phase)
 if ported=='FILE':
  launch.update(launch_file=f'mode_{"ey" if pol else "ex"}.m{mode:02d}',launch_align_file=0)
 else:launch.update(launch_mode=mode)
 t+='launch_field 1\n'+''.join(f'\t{u} = {w}\n' for u,w in launch.items())+'end launch_field\n\n'
 ids={}
 def add(label,x=0,y=0,z=0,w=2*a,l=2*a,p=ph,theta=0,field=False,vol=False):
  nonlocal t
  i=2+len(ids);ids[label]=i
  b=monitor(i,(normal(x),normal(y),normal(z)),normal(w),normal(l),p,theta,0 if field else 128,field)
  if vol:b=b.replace('\tbegin.x',f'\tlength = {2*inner}\n\tbegin.x')
  t+=b
 for u,t0 in [('in',-inner),('m4',-snap(3.6)),('c0',0.),('p4',snap(3.6)),('out',inner)]:
  add(u,z=t0*sgn)
  if u in ['in','c0','out']:add(u+'_dft',z=t0*sgn,field=True)
  if u in ('in','out'):
   for size in [7.,8.,min(10.5,extent-1.)]:add(u+str(size),z=t0*sgn,w=size*2,l=size*2)
 add('reverse_in',z=-inner*sgn,p=180-ph)
 add('reverse_out',z=inner*sgn,p=180-ph)
 add('back_of_source',z=-sgn*snap(12),p=180-ph)
 if not half:
  add('xp',x=a,w=2*inner,p=90);add('xm',x=-a,w=2*inner,p=-90)
  add('yp',y=a,l=2*inner,p=0,theta=-90);add('ym',y=-a,l=2*inner,p=0,theta=90)
  add('closed',p=0,vol=True)
 # In one stationary field, sample relative offsets of the same port for the staggering diagnostic.
 if shift==0 and h==.12 and width==7 and sgn==1 and not half and ct==165 and extent==12 and pwr==1 and ported=='WGMODE' and mode==0:
  for i in [1,2,3,4]:
   pos=inner+i*h/8
   add(f'd{i}',z=pos);add(f'd{i}_dft',z=pos,field=True)
 m['monitors']=ids
 return t,m
def case(key,prio,**args):
 j='pnx_'+key;d=D/'standards'/key;d.mkdir(exist_ok=True,parents=True)
 t,m=generate(**args)
 ind=d/'design.ind'
 if not ind.exists():ind.write_text(t,encoding='ascii')
 assert ind.read_text()==t
 if m['ported']=='FILE':
  for c in COMPONENTS:
   src=MODES/f"out_{c}.m{m['mode']:02d}";dst=d/f"mode_{c}.m{m['mode']:02d}"
   if not dst.is_file():shutil.copyfile(src,dst)
   assert sha(src)==sha(dst)
 save(d/'meta.json',m)
 h=m['h'];w=m['extent'];p=m['pml'];nz=1+(m['domain_z'][1]-m['domain_z'][0]+2*p)/h
 n=(2*(w+p)/h+1)**2*nz*(.5 if m['half'] else 1.)*(1.81 if m['precision']==0 else 1.)
 return dict(id=j,lane='gpu',cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0'],cwd=d.relative_to(R).as_posix(),expects=['out.tmn','log.txt','out.txt']+[f'out_m{i}_f1_{c}.dat'for name,i in m['monitors'].items()if name.endswith('_dft') for c in COMPONENTS],priority=prio,threads=1,ram=round(145+n*70/2**20),vram=round(250+n*80/2**20),gpu_limit=1 if n>=20e6 else (2 if n>9e6 else 4),timeout=9000,precision_requested='single' if m['precision'] else 'double')
def build():
 rows=[]
 for g in [.12,.10,.08,.15]:
  for width in [7,4]:
   for sign in [1,-1]:
    key=f'w{width}_g{round(g*1000):03d}_s{sign}'
    pr=(4.1 if g==.12 else 7.5 if g==.10 else 22 if g==.08 else 11)+len(rows)*.01
    rows.append(case(key,pr,h=g,width=width,sgn=sign))
 for key,kw,pr in [('TE',dict(pol=0),5),('TEneg',dict(sgn=-1,pol=0),5),('half',dict(half=True),5),('halfTE',dict(pol=0,half=True),5),('pml',dict(pml=3),6),('late',dict(ct=225),6),('wide',dict(extent=16),7),('fp64',dict(fp=0),5),('shift',dict(shift=.25),6),('phase',dict(phase=90),6),('power4',dict(pwr=4),6),('dt',dict(ratio=.72),6),('sixteen',dict(ct=200,ns=16),9),('pml4',dict(pml=4),11),('wide4',dict(width=4,extent=16),11),('odd',dict(mode=1),10)]:
  rows.append(case(key,pr+len(rows)*.001,**kw))
 for i in range(6):
  # All six components provided. Polarization code tracks dominant transverse E from the vector fields in the input file.
  import numpy as np
  power=[np.linalg.norm(np.loadtxt(MODES/f'out_{c}.m{i:02d}',skiprows=4)) for c in ['ex','ey']]
  pol=int(power[1]>=power[0])
  for h in [.12,.10]:
   rows.append(case('vector%d_g%d'%(i,round(h*1000)),10+i*.07 if h==.12 else 18+i*.07,h=h,ported='FILE',pol=pol,mode=i,ct=190))
 atomic(D/'standards.queue.jsonl',lambda f:f.write_text(''.join(json.dumps(j)+'\n' for j in rows)))
 print(len(rows),max(j['ram']for j in rows))
if __name__=='__main__':build()

