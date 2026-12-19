"""Local FullWAVE in the actual source frame. Explicit output-terminal labels.
Retain curvature, both offsets and local longitudinal headings. No claim of simulating
either prefix/suffix or the mm-length section. XY shear quantified before release.
"""
from pathlib import Path
import sys,os,re,math,json,collections
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'17_AUTOMATION'))
from record import *
sys.path.insert(0,str(H/'RSoft_OPTICAL_VALIDATION_PHASE5/G_fullwave_power_normalization'))
from queue_g import monitor,COMPONENTS
W=D/'local3d';W.mkdir(exist_ok=True)
B=R/'11_BOARD_EVALUATION/jobs/local_axes';axes=load(B/'cases.json')
X={r['key']:r for r in read(B/'axes.csv')}
def translation(key):
 q=axes[key]
 if (B/(key+'.csv')).exists():return 0.,None
 spans=[]
 for side,sign in [('source',1),('receiver',q['nominal_direction'])]:
  b=q[side+'_primitive'];s=q[side+'_s_um']
  spans.append(sorted([(b['s0_mm']*1000-s)*sign,(b['s1_mm']*1000-s)*sign]))
 a=max(u[0] for u in spans);v=min(u[1] for u in spans)
 assert v-a>100
 return (a+v)/2,v-a
def sample(key):
 q=axes[key];src=B/(key+'.csv')
 rec={}
 if src.exists():
  for row in read(src):
   if abs(float(row['z_um']))>47:continue
   rec[float(row['z_um'])]={k:float(v) for k,v in row.items()}
 else:
  row=X[key]
  assert row['source_primitive']=='line3' and row['receiver_primitive']=='line3'and abs(float(row['acute_deg']))<1.e-6
  for side in ['source','receiver']:
   b=q[side+'_primitive'];s=q[side+'_s_um']+translation(key)[0]*(1 if side=='source'else q['nominal_direction']);assert b['s0_mm']*1000+45<s<b['s1_mm']*1000-45
  for z in np.arange(-47,47.1,.5):
   v=dict(source_x_um=0.,source_y_um=0.,receiver_x_um=float(row['dx_um']),receiver_y_um=float(row['dy_um']))
   for side in ['S','Q']:
    for j,u in enumerate('XYT'):
     for i,w in enumerate('xyz'):v[f'{side}_{u}{w}']=float(i==j)
   rec[float(z)]=v
 zs=np.array(sorted(rec))
 assert np.max(np.diff(zs))<=.50001
 def at(z,role):
  assert zs.min()<=z<=zs.max()
  j=np.searchsorted(zs,z,side='right')
  if j==len(zs):j-=1
  t=(z-zs[j-1])/(zs[j]-zs[j-1])
  v={k:x+(rec[zs[j]][k]-x)*t for k,x in rec[zs[j-1]].items()}
  pref,tag=('source','S') if role=='S' else ('receiver','Q')
  x,y=[v[pref+'_'+a+'_um']for a in 'xy']
  U=np.array([[v[f'{tag}_{a}{b}']for a in 'XYT']for b in 'xyz'])
  assert np.linalg.norm(U@U.T-np.eye(3))<1.e-7 and U[2,2]>.68
  J=(U[:2,:2]-np.outer(U[:2,2],U[2,:2])/U[2,2])
  box=np.array([[-1,-1],[-1,1],[1,1],[1,-1]])*3.5
  exact=box@J.T+[x,y]
  if role=='R' and 'R_corner0_x_um'in v:
   saved=np.array([[v[f'R_corner{j}_{a}_um']for a in 'xy']for j in range(4)])
   assert np.max(np.linalg.norm(exact-saved,axis=1))<2.e-5
  approx=box@np.diag(np.diag(J))+[x,y]
  shape_error=np.linalg.norm(approx-exact,axis=1).max()
  return dict(x=float(x),y=float(y),z=float(z),phi=float(math.degrees(math.atan2(U[0,2],U[2,2]))),tilt_deg=float(math.degrees(math.asin(U[1,2]))),axes=U.tolist(),width=float(7*J[0,0]),height=float(7*J[1,1]),exact=exact.tolist(),model=approx.tolist(),max_corner_defect_um=float(shape_error))
 return at
def make(key,h,live,mode='F',series='curve',pml=2.4,stop=267,y_extra=0.,extent=19.8,rotation=0.,precision=1,pitch=3.,ramp=78.6):
 at=sample(key);q=axes[key]
 assert not rotation
 source_z=-15.6;AP=8.10;offsets=[8.4,9.6,10.8]
 desired='OUT' if q['nominal_direction']==1 else 'IN'
 assert desired==q['forward_branch_reaches']==X[key]['terminal']
 # All compared runs including blank use the active-device simulation domain.
 full=[at(t,v)for v in ('S','R') for t in np.linspace(-extent,extent,81)]
 hi=lambda x:round(h*math.ceil(x/h-1.e-8),8)
 xmax=hi(max(abs(a['x'])for a in full)+10.8)
 ymin=-hi(-min(a['y'] for a in full)+10.8+y_extra);ymax=hi(max(a['y']for a in full)+10.8+y_extra)
 zmax=hi(extent)
 launch=at(source_z,'S')
 head=dict(fdtd_gpu=1,fdtd_gpu_device=0,fdtd_mpi_enable=0,fdtd_float=precision,sim_tool='ST_FULLWAVE',dimension=3,eim=0,structure='STRUCT_CHANNEL',profile_type='PROF_STEPINDEX',free_space_wavelength=1.31,
  background_index=1.5,delta=.0065,width=7,height=7,grid_size=h,grid_size_y=h,step_size=h,boundary_min=-xmax,boundary_max=xmax,boundary_min_y=ymin,boundary_max_y=ymax,domain_min=-zmax,domain_max=zmax,alpha=0,background_alpha=0,polarization=1,
  fdtd_stop_time_auto=0,fdtd_stop_auto=0,fdtd_stop_time=stop,fdtd_time_step_auto=1,fdtd_monitor_time_auto=0,fdtd_monitor_time=.131,fdtd_optimize_warned=1,fdtd_ramp_time=ramp,fdtd_pml_width_x=pml,fdtd_pml_width_y=pml,fdtd_pml_width_z=pml,fdtd_dft_cw_timewindow='8*free_space_wavelength',fdtd_launch_direction=3)
 src=dict(launch_pathway=1,launch_type='LAUNCH_FILE',launch_position=launch['x'],launch_position_y=launch['y'],launch_position_z=source_z,launch_angle=0,launch_theta=0,launch_tilt=0,launch_power=1,launch_file='mode_ey.m01',launch_align_file=0)
 head.update(src)
 body=''.join(f'{k} = {v}\n'for k,v in head.items());path=[];index=1;shape=[]
 for role in ['S','R'] if live else ['S']:
  straight=q[('receiver'if role=='R' else 'source')+'_primitive']['kind']=='line3'
  zends=[-33.,33.] if straight else np.arange(-33.,33.001,pitch)
  assert abs(zends[-1]-33)<1.e-6
  for z0,z1 in zip(zends,zends[1:]):
   a=at(float(z0),role);b=at(float(z1),role)
   par={}
   for p,c in [('begin',a),('end',b)]:
    for name in ('x','y','z','width','height'):par[p+'.'+name]=round(c[name],11)
   body+=f'\nsegment {index}\n'+''.join(f'\t{k} = {v}\n'for k,v in par.items())+'end segment\n\n'
   if role=='S':path.append(index)
   mid=at(float((z0+z1)/2),role)
   sag=np.linalg.norm([mid[u]-.5*(a[u]+b[u]) for u in ['x','y']])
   shape.append(dict(role=role,index=index,z0=z0,z1=z1,center_sag_um=float(sag),xy_shear_um=mid['max_corner_defect_um']))
   index+=1
 body+='pathway 1\n'+''.join(f'\t{j}\n'for j in path)+'end pathway\n\nlaunch_field 1\n'+''.join(f'\t{k} = {v}\n'for k,v in src.items())+'end launch_field\n'
 probes=[]
 for i,z in enumerate(offsets):
  for port,role,sign in [('P1','S',-1),('P2','S',1),('P3','R',1),('P4','R',-1)]:
   p=at(sign*z,role);phi=p['phi']+(180 if sign<0 else 0)
   r=[p['x'],p['y'],p['z']]
   assert abs(p['z'])+AP*abs(math.sin(math.radians(phi)))<zmax-1
   body+=monitor(index,r,2*AP,2*AP,phi,0)
   body+=monitor(index+1,r,2*AP,2*AP,phi,0,0,True)
   probes.append(dict(port=port,ordinal=i,distance_um=z,theta_resid_deg=p['tilt_deg'],terminal=desired if port=='P3'else ('IN'if desired=='OUT'else 'OUT')if port=='P4'else 'OUT'if port=='P2'else 'IN',role=role,xyz=r,phi=phi,net=index,field=index+1))
   index+=2
 body+=monitor(index,[src['launch_position'],src['launch_position_y'],source_z-1.62],2*AP,2*AP,180,0)
 scene=index+1
 # Actual YZ slice for incident and leaked field visualization, not a modal observable.
 body+=monitor(scene,(0,(ymin+ymax)/2,0),2*zmax,ymax-ymin,90,0,0,True)
 name=f'{series}_{key}_{round(1000*h)}_{mode}'
 n=math.prod(1+math.ceil((v+2*pml)/h-1.e-8) for v in [2*xmax,ymax-ymin,2*zmax])
 m=dict(station_shift_um=translation(key)[0],common_length_um=translation(key)[1],series=series,key=name,layout_link=key,source_channel=q['source'],receiver_channel=q['receiver'],source_hash=q['source_hash'],receiver_hash=q['receiver_hash'],axes_sha=sha(B/'cases.json'),profile_sha=sha(B/(key+'.csv'))if (B/(key+'.csv')).exists()else None,
   src='P1',thru='P2',half=False,active=live,pol=1,angle=q['nominal_heading_deg'],h=h,ct=stop,ramp=ramp,pml=pml,domain=[-xmax,-zmax],maximum=[xmax,zmax],yspan=[ymin,ymax],aperture=AP,precision=precision,probes=probes,mode=mode,scene=scene,rear_id=index,source_z=source_z,
   segment_audit=shape,launch=src,launch_axis=launch,center_source=at(0.,'S'),center_receiver=at(0.,'R'),max_shear=max(p['max_corner_defect_um'] for p in full),max_sag=max(p['center_sag_um']for p in shape),cells=n,
   scope='Short local voxelized/sliced approximation. Q faces ordered by increasing source z. Receiver IN means label at minus receiver station. XY shear omitted, slice tilt recorded. No extrapolation over complete segment, no prefix or suffix.')
 return name,body,m
def emit(key,h,live,mode='F',prio=12.79,idx=None,**opts):
 name,body,m=make(key,h,live,mode,**opts)
 code='axmat'if idx is not None else 'axfw'
 label=code+'_'+name+('_on' if live else '_off')+(f'_z{round(idx*10)}' if idx is not None else '')
 d=W/label;d.mkdir(exist_ok=True);p=d/'design.ind'
 if not p.exists():p.write_text(body,encoding='ascii')
 assert p.read_text()==body
 basis=R/'03_DIRECTIONAL_CROSSTALK/aligned/new' if mode=='F' else D/'fdtd/odd'
 for c in COMPONENTS:
  a=basis/f'mode_{c}.m01';b=d/a.name
  if not b.exists():os.link(a,b)
  assert sha(a)==sha(b)
 m.update(id=label,design_sha=sha(p),slice_z=idx)
 if not (d/'task.json').exists():save(d/'meta.json',m)
 cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
 expects=['out.tmn','out.txt','log.txt']+[f'out_m{i}_f1_{c}.dat'for i in [p['field']for p in m['probes']]+[m['scene']] for c in COMPONENTS]
 n=m['cells']*(1 if m['precision'] else 1.9)
 vram=round(290+n*85/2**20);ram=round(190+n*73/2**20)
 if idx is not None:
  cmd+=['index_profile=1','fdtd_index_profile=1','slice_display_mode=DISPLAY_CONTOURMAPXY',f'slice_position_z={idx}']
  expects=['out.ipf'];vram=0;ram=round(140+n*27/2**20)
 assert vram<7160 and ram<5800
 job=dict(id=label,cwd=d.relative_to(R).as_posix(),cmd=cmd,expects=expects,lane='cpu'if idx is not None else 'gpu',threads=1,ram=ram,vram=vram,priority=prio,precision_requested='profile' if idx is not None else ('single' if m['precision'] else 'double'),
   gpu_limit=1 if n>17e6 else 2,timeout=1800 if idx is not None else 24000,deps=[],group=code,limit=1 if idx is not None else 2)
 summary=dict(id=label,layout=key,h=h,mode=mode,on=live,angle=m['angle'],n=m['cells'],ram=ram,vram=vram,max_shear=m['max_shear'],max_sag=m['max_sag'],omitted_source_yaw=m['launch_axis']['phi'],receiver_terminal=m['probes'][2]['terminal'],sha=m['design_sha'],slice=idx)
 return job,summary
def commit(pkg,order):
 table(W/(pkg+'.csv'),[q for _,q in order])
 atomic(D/(pkg+'.queue.jsonl'),lambda p:p.write_text(''.join(json.dumps(j)+'\n'for j,_ in order)))
 print(pkg,len(order))
if __name__=='__main__':
 order=[]
 for i,k in enumerate(['Z1778_396_393','Z1778_741_713','O2_741_713','O2_387_396','O2_396_387','Z1778_178_391','Z2177_637_452']):
  order.append(emit(k,.24 if i==6 else .20,True,idx=0.,prio=1.008+i*.0002))
 commit('ax_profile',order)
