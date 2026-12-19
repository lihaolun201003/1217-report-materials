"""Transversely periodic 3D plane-wave method check for signed E/H de-embedding.
Keysight FullWAVE 2026 manual §§4.H,6.C; tutorial/tut11/calcite.ind.
This is an analytic instrument check. It is not a waveguide reference or a device solution.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from standards import *
F=D/'fresnel'
def job(h,delta,priority,pol=1,fp=1,ct=175,pml=3.6,backend='gpu',face=0.,window=8,tag='normal'):
 code=f'pw_v2_{tag}_{round(h*1000)}_n{round(delta*1e7)}_p{pol}_{backend}_f{fp}'
 u=F/code;u.mkdir(exist_ok=True,parents=True)
 zz=normal(round(12.6/h)*h);src=normal(-round(9./h)*h);r=normal(8*h);a=normal(5*h)
 cfg=dict(sim_tool='ST_FULLWAVE',structure='STRUCT_CHANNEL',profile_type='PROF_STEPINDEX',dimension=3,eim=0,
  background_index=1.5,delta=delta,free_space_wavelength=1.31,width=20,height=20,
  grid_size=h,grid_size_y=h,step_size=h,boundary_min=-r,boundary_max=r,boundary_min_y=-r,boundary_max_y=r,domain_min=-zz,domain_max=zz,
  fdtd_bc_x='FDTD_BC_PERIODIC',fdtd_bc_y='FDTD_BC_PERIODIC',fdtd_pml_width_z=pml,polarization=pol,
  fdtd_gpu=int(backend=='gpu'),fdtd_gpu_device=0,fdtd_mpi_enable=0,fdtd_float=fp,fdtd_time_step_auto=1,fdtd_stop_time_auto=0,fdtd_stop_auto=0,fdtd_stop_time=ct,
  fdtd_monitor_time_auto=0,fdtd_monitor_time=.131,fdtd_optimize_warned=1,fdtd_dft_cw_timewindow=f'{window}*free_space_wavelength',fdtd_p0_index=0,launch_power_unit=0)
 launch=dict(launch_type='LAUNCH_PLANEWAVE',launch_position=0,launch_position_y=0,launch_position_z=src,launch_tilt=0,launch_angle=0,launch_theta=0,launch_power=1,
  launch_normalization=1,launch_width='inf',launch_height='inf')
 cfg.update(launch)
 text=''.join(f'{k} = {v}\n'for k,v in cfg.items())
 text+=f'\nsegment 1\n\tbegin.x = 0\n\tbegin.z = {normal(face*h)}\n\tend.x = 0\n\tend.z = 26\nend segment\n'
 text+='\nlaunch_field 1\n'+''.join(f'\t{k} = {v}\n'for k,v in launch.items())+'end launch_field\n\n'
 i=2;pts=[];outs=['out.tmn','log.txt','out.txt']
 for z in [-6.12,-4.5,-3.1,-1.8,1.8,3.1,4.5,6.12]+[-5.4+j*h/4 for j in range(4)]:
  text+=monitor(i,(0,0,normal(z)),2*a,2*a,0,0)
  text+=monitor(i+1,(0,0,normal(z)),2*a,2*a,0,0,0,True)
  outs+=[f'out_m{i+1}_f1_{c}.dat'for c in COMPONENTS]
  pts.append(dict(z=normal(z),net=i,field=i+1));i+=2
 text+=monitor(i,(0,0,normal(-10.8)),2*a,2*a,180,0)
 p=u/'design.ind'
 if not p.is_file():p.write_text(text,encoding='ascii')
 assert p.read_text()==text
 meta=dict(id=code,h=h,pol=pol,fp=fp,tag=tag,backend=backend,delta=delta,n1=1.5,n2=1.5+delta,ct=ct,zmin=-zz,face=normal(face*h),pml=pml,source_z=src,aperture=2*a,window=window,probes=pts,rear=i,design_sha=sha(p))
 if (u/'meta.json').exists():assert load(u/'meta.json')==meta
 else:save(u/'meta.json',meta)
 return dict(id=code,lane=backend,cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],cwd=u.relative_to(R).as_posix(),
  expects=outs,priority=priority,ram=215,vram=372,gpu_limit=4,threads=1,deps=[],timeout=4200,precision_requested='single' if fp else 'double')
def main():
 pilot=[];reserve=[]
 for i,dn in enumerate([0.,.0065,.15]):pilot.append(job(.12,dn,8.1+.001*i))
 for h in [.18,.12,.1,.08,.06,.04]:
  for dn in [0.,.0065,.15,.0003,.00003]:
   if h==.12 and dn in (0.,.0065,.15):continue
   reserve.append(job(h,dn,10.12+.001*len(reserve)))
 for h in [.12,.06]:
  for dn in [0.,.0065,.0003]:
   for tag,kw in [('TE',dict(pol=0)),('double',dict(fp=0)),('cpu',dict(backend='cpu')),('cpu64',dict(backend='cpu',fp=0)),('late',dict(ct=360,window=16)),('PML',dict(pml=6)),('surface',dict(face=.5))]:
    reserve.append(job(h,dn,12.7+.001*len(reserve),tag=tag,**kw))
 for q,fn in [(pilot,'fresnel_v2.queue.jsonl'),(reserve,'fresnel_v2.reserve.jsonl')]:
  atomic(D/fn,lambda p:p.write_text(''.join(json.dumps(s)+'\n' for s in q)))
 print('pilot',len(pilot),'conditional',len(reserve))
if __name__=='__main__':main()

