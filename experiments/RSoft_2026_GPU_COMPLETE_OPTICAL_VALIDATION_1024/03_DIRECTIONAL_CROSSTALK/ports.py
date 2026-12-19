"""Fixed device coordinates. Each primary source is an actual lab-frame FullWAVE launch.
No geometric relabeling constitutes a reciprocity test. Every active run has a launch- and grid-matched blank."""
import sys,os,math,shutil
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
G=H/'RSoft_OPTICAL_VALIDATION_PHASE5/G_fullwave_power_normalization'
sys.path.insert(0,str(G));from queue_g import monitor,COMPONENTS
D=Path(__file__).resolve().parent;F=R/'08_CROSSING_ANGLE_RESEARCH/mode'
angles=[5,10,15,20,30,40,45,50,55,60,65,70,75,80,85,90]
THRU=dict(P1='P2',P2='P1',P3='P4',P4='P3')
def nice(v):return int(v) if abs(v-round(v))<1e-10 else round(v,10)
def coordinates(radius,phi):
 t=math.radians(phi)
 return nice(radius*math.sin(t)),0,nice(radius*math.cos(t))
def make(angle,h,src='P1',active=True,half=True,pol=1,prec=1,ap=8.,pml=2,extra_ct=0,shift=0.,stretch=0.,rot=0.,pad=0.,mode=None,method='file',extra='',minimal=False,gridtime=None,fixed=None,neff_launch=None,file_align=False,box_size=None,rear_dist=1.5,quadrant=False):
 # Clearance at the nearer edge of each transverse aperture, with respect to the other core.
 a=math.radians(angle);si=math.sin(a);co=abs(math.cos(a))
 roundu=lambda u:nice(h*math.ceil(u/h-1e-8))
 q=max(10.8,(ap*co+7.5)/si)
 r0=roundu(q+stretch)
 radii=[r0,nice(r0+roundu(1.2)),nice(r0+roundu(2.4))]
 if fixed:radii=list(fixed[:3]);r0=radii[0]
 aperture_clearance=r0*si-ap*co-3.5
 assert aperture_clearance>=3.999999
 s=nice(radii[-1]+roundu(4.2))
 if fixed:s=fixed[3]
 ports=dict(P1=180.+rot,P2=rot,P3=angle+rot,P4=angle-180.+rot)
 ph=ports[THRU[src]]
 # All four launch variants see the same device and axis-aligned box.
 tx=max(max(abs(coordinates(s,p)[0])+abs(math.cos(math.radians(p)))*ap for p in ports.values()),ap+1.)
 tz=max(max(abs(coordinates(s,p)[2])+abs(math.sin(math.radians(p)))*ap for p in ports.values()),ap+1.)
 x=roundu(tx+2.8+pad);z=roundu(tz+2.8+pad);y=roundu(max(ap+2.5,10.5)+pad)
 if quadrant:tx=max(ap,radii[-1]) # No X-directed source exists in the quarter domain.
 if box_size:
  x,y,z=box_size
  assert x>=tx+1.9 and z>=tz+1.9 and y>=ap+2,(x,y,z,tx,tz)
 # Keep the fundamental phase reference and a late observation interval independent of grid.
 ct=nice(math.ceil(3.2*s+115+extra_ct))
 x0=nice(-x+shift*h);z0=nice(-z+shift*h)
 header=dict(fdtd_gpu=1,fdtd_gpu_device=0,fdtd_mpi_enable=0,fdtd_float=prec,sim_tool='ST_FULLWAVE',dimension=3,eim=0,structure='STRUCT_CHANNEL',profile_type='PROF_STEPINDEX',free_space_wavelength=1.31,background_index=1.5,delta=.0065,width=7,height=7,grid_size=h,grid_size_y=h,step_size=h,boundary_min=x0,boundary_max=nice(x+shift*h),boundary_min_y=0 if half else -y,boundary_max_y=y,domain_min=z0,domain_max=nice(z+shift*h),alpha=0,background_alpha=0,polarization=pol,fdtd_stop_time_auto=0,fdtd_stop_auto=0,fdtd_stop_time=ct,fdtd_time_step_auto=1,fdtd_monitor_time_auto=0,fdtd_monitor_time=.131,fdtd_optimize_warned=1,fdtd_pml_width_x=pml,fdtd_pml_width_y=pml,fdtd_pml_width_z=pml,fdtd_dft_cw_timewindow='8*free_space_wavelength')
 if quadrant:
  assert angle==90 and src in ('P1','P2') and shift==0 and rot==0 and half and pol==1
  x0=0
  header.update(boundary_min=0,fdtd_bc_left='FDTD_BC_SYMMETRIC')
 if gridtime:header.update(fdtd_time_step_auto=0,fdtd_time_step=gridtime)
 if half:header['fdtd_bc_bottom']='FDTD_BC_SYMMETRIC'
 origin=coordinates(s,ports[src])
 direction=coordinates(1,ph);iaxis=0 if abs(direction[0])>abs(direction[2])+1.e-8 else 2
 primary=(iaxis+1)*(1 if direction[iaxis]>=0 else -1)
 header.update(fdtd_launch_direction=primary)
 launch=dict(launch_pathway=1,launch_type='LAUNCH_FILE' if method=='file' else 'LAUNCH_WGMODE',launch_position=origin[0],launch_position_y=0,launch_position_z=origin[2],launch_angle=nice(ph),launch_theta=0,launch_tilt=int(abs(ph%90)>1e-7),launch_power=1)
 mode=pol if mode is None else mode
 if method=='file':launch.update(launch_file=f"mode_{'ey' if pol else 'ex'}.m{mode:02d}",launch_align_file=int(file_align))
 else:launch.update(launch_mode=mode)
 if neff_launch:launch.update(launch_neff=neff_launch)
 header.update(launch)
 txt=extra+''.join(f'{k} = {v}\n' for k,v in header.items())
 wide=math.hypot(x,z)+2*pml+6
 # Source waveguide first. The opposite arm geometry is invariant under reversed pathway ordering.
 start=ports[src];other=ports['P3'] if src in ('P1','P2') else ports['P2']
 for i,(v,w) in enumerate([(start,ph)]+([(other,other+180)] if active else []),1):
  l=coordinates(wide,v);r=coordinates(wide,w)
  txt+=f'\nsegment {i}\n\tbegin.x = {l[0]}\n\tbegin.z = {l[2]}\n\tend.x = {r[0]}\n\tend.z = {r[2]}\n\textended = 1\nend segment\n'
 txt+="\npathway 1\n\t1\nend pathway\n\nlaunch_field 1\n"+''.join(f'\t{k} = {v}\n' for k,v in launch.items())+'end launch_field\n\n'
 ids=[];startid=(3 if active else 2)
 for j,r in enumerate(radii):
  for port,p in ports.items():
   if quadrant and port=='P4':continue
   xyz=coordinates(r,p)
   fl=startid+sum(1+int(q['field'] is not None) for q in ids);fd=fl+1 if (not minimal or j==1) else None
   txt+=monitor(fl,xyz,2*ap,2*ap,nice(p),0)
   if fd:txt+=monitor(fd,xyz,2*ap,2*ap,nice(p),0,0,True)
   ids.append(dict(port=port,ordinal=j,distance_um=r,phi=nice(p),xyz=xyz,net=fl,field=fd,clearance_um=r*si-ap*co-3.5))
 seq=startid+sum(1+int(q['field'] is not None) for q in ids)
 rear=coordinates(s+rear_dist,ports[src])
 txt+=monitor(seq,rear,2*ap,2*ap,nice(ports[src]),0)
 # Additional closed surface wholly between launch and center. This is an independent net closure test.
 # It includes radiation as well as guided power. Never infer cross coupling from the deficit.
 box=roundu(s*max(abs(direction[0]),abs(direction[2]))-2.5)
 bx=min(x-1,box);bz=min(z-1,box)
 closed=seq+1 if not half else None
 if closed:
  txt+=monitor(closed,(0,0,0),nice(2*bx),2*ap).replace('\tbegin.x',f'\tlength = {nice(2*bz)}\n\tbegin.x')
 cells=math.ceil(((1 if quadrant else 2)*(x+pml)/h+1)*(2*(z+pml)/h+1)*((y+pml)/h+1)*(1 if half else 2))
 m=dict(quadrant=quadrant,angle=angle,h=h,src=src,thru=THRU[src],half=half,active=active,pol=pol,precision=prec,plane_radius=radii,aperture=ap,pml=pml,ct=ct,shift=shift,rot=rot,pad=pad,stretch=stretch,launch=launch,ports=ports,probes=ids,rear_id=seq,rear_dist=rear_dist,rear_xyz=rear,closed=closed,source_radius=s,x=x,y=y,z=z,domain=[x0,z0],mode=mode,method=method,primary=primary,estimated_cells=cells,field_count=sum(1 for z in ids if z['field']),gridtime=gridtime)
 return txt,m
def build(tag,ang,h,src='P1',prio=23,**kw):
 rows=[]
 for active in [False,True]:
  name=f'{tag}_{ang:g}_{int(round(h*1000))}_{src}_'+('on' if active else 'off')
  d=D/'jobs'/name;d.mkdir(exist_ok=True,parents=True)
  text,m=make(ang,h,src,active,**kw)
  if tag=='farFull':
   assert not m['half'] and m['closed'] and not m['rot'] and src=='P1'
   z=m['closed']+1
   text+=monitor(z,(0,0,0),54.,54.,0,90,0,True)
   m.update(scene=z,scene_axes="XZ",scene_um=[54.,54.])
  f=d/'design.ind' 
  if not f.is_file():f.write_text(text,encoding='ascii')
  assert f.read_text().replace('launch_file = lin_ey.m01','launch_file = mode_ey.m01')==text
  if m['method']=='file':
   for comp in COMPONENTS:
    srcfile=F/f"mode_{comp}.m{m['mode']:02d}";target=d/srcfile.name
    if not target.exists():os.link(srcfile,target)
    assert sha(srcfile)==sha(target)
  if not (d/'task.json').exists():save(d/'meta.json',dict(m,series=tag,key=name.rstrip('fn').rsplit('_',1)[0]))
  n=m['estimated_cells']*(1 if m['precision'] else 1.87)
  ram=round(170+n*70/2**20);vram=round(275+n*85/2**20)
  jobspec=dict(id='port_'+name,lane='gpu',cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0'],cwd=d.relative_to(R).as_posix(),expects=['out.tmn','out.txt','log.txt']+[f"out_m{z['field']}_f1_{c}.dat" for z in m['probes'] if z['field'] is not None for c in COMPONENTS],priority=prio+.0001*active,threads=1,ram=ram,vram=vram,timeout=26000,deps=[],gpu_limit=1 if n>17e6 else (2 if n>8e6 else 4),precision_requested='single' if m['precision'] else 'double')
  if m.get('scene'):
   jobspec['expects']+=[f"out_m{m['scene']}_f1_{c}.dat" for c in COMPONENTS]
   jobspec['ram']+=48;jobspec['vram']+=42
   jobspec['priority']={90:9.75,45:10.21}.get(ang,prio)+.0001*active
  rows.append(jobspec)
 return rows
def commit(name,rows):
 atomic(D/(name+'.queue.jsonl'),lambda p:p.write_text(''.join(json.dumps(j)+'\n' for j in rows)))
 print(name,len(rows),max(j['ram'] for j in rows),max(j['vram'] for j in rows))
def pilot():
 jobs=[]
 for a,pr in [(90,4.37),(45,4.42),(60,4.47),(75,4.50)]:
  jobs+=build('main',a,.18,prio=pr)
 for a in [90,45]:
  for v,p in enumerate(['P2','P3','P4']):jobs+=build('main',a,.18,p,prio=9.4+v*.02+(90-a)/1000)
 for a in [45,75,90,60]:
  for i,h in enumerate([.12,.10]):jobs+=build('main',a,h,prio=15.1+i*.6+(90-a)/200.)
 for i,ang in enumerate([40,30,20,15,10,5,50,55,65,70,80,85]):
  h=.18 if ang>=15 else (.20 if ang==10 else .24)
  jobs+=build('main',ang,h,prio=12.1+i*.06)
 commit('initial',jobs)
if __name__=='__main__':pilot()




