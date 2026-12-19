"""Finite circular three-way crossing cluster on the variable-radius design.
Transform every line and both ports into a frame with the chosen launch along +z.
Constant-height y mirror is appropriate for a projected Ey launch. No x mirror.
"""
from ports import *
import numpy as np
ARC=R/'09_MULTIPLE_CROSSINGS/triangle_690_geometry.json';W=D/'triangle'
data=load(ARC);lines=data['arcs']
assert sha(data['input_path'])==data['input_sha'] and data['width_um']==data['height_um']==7 and data['lambda_um']==1.31
RAD=15000.;LEAD=36.;AP=7.92;REF=[26.64,28.08,29.52]
# Purely geometric constants. Arc coordinate is positive in the routed direction.
def frame(src,yaw=0):
 q=lines[src];phi=q['reference_angle_rad']-LEAD/RAD
 v=np.array([math.cos(phi),math.sin(phi)])
 phi-=math.radians(yaw)
 u=v.copy() if not yaw else np.array([math.cos(phi),math.sin(phi)])
 b=np.stack([-u,[-u[1],u[0]]])
 origin=np.array(q['center_xy_um'])+RAD*v
 F={}
 for route,r in lines.items():
  theta=r['reference_angle_rad']-phi
  while theta>math.pi:theta-=2*math.pi
  while theta<-math.pi:theta+=2*math.pi
  xc,zc=b@(np.array(r['center_xy_um'])-origin)+[0,-LEAD]
  a=dict(route=route,xc=xc,zc=zc,theta=theta,distance=r['spacing_um'],first=r['first'],last=r['last'],radius=r['radius_um'])
  assert abs(a['radius']-RAD)<1e-8 and min(r['available_before_um'],r['available_after_um'])>215
  for s in (0.,r['spacing_um']):
   x,z,_=point(a,s);f=r['first'] if not s else r['last']
   pos=b@(np.array(data['points_xy_um'][str(f)])-origin)+[0,-LEAD]
   assert np.linalg.norm(pos-[x,z])<1e-6
  F[route]=a
 x,z,t=point(F[src],-LEAD)
 assert math.hypot(x,z+LEAD)<1e-8 and abs(t-math.radians(yaw))<1e-10
 return F,dict(center_xy=origin,x_axis=b[0],z_axis=b[1],z_offset=-LEAD)
def point(a,s):
 theta=a['theta']+s/RAD
 return a['xc']-RAD*math.cos(theta),a['zc']+RAD*math.sin(theta),theta
def dist(a,x,z):return np.hypot(x-a['xc'],z-a['zc'])-RAD
def line(i,a):
 x,z,t=point(a,-208.);v,w,u=point(a,a['distance']+208.)
 assert w>z and abs(t)<math.pi/2 and abs(u)<math.pi/2
 params={'begin.x':x,'begin.y':0,'begin.z':z,'end.x':v,'end.y':0,'end.z':w,'position_taper':'TAPER_ARC','arc_type':'ARC_FREE',
         'arc_radius':RAD,'arc_iangle':math.degrees(t),'arc_fangle':math.degrees(u)}
 return f'\nsegment {i}\n'+''.join(f'\t{k} = {n}\n'for k,n in params.items())+'end segment\n\n'
def case(src,other,h,tag='arc',tplus=0,pad=0.,pml=2.16,scene=False,yaw=0):
 ge,trans=frame(src,yaw);order=[src]+list(other)
 probes=[];edge=[(0,-LEAD-2.)];
 if yaw:
  b=math.radians(yaw)
  for u in [-AP,AP]:edge.append((u*math.cos(b)-1.44*math.sin(b),-LEAD-u*math.sin(b)-1.44*math.cos(b)))
 pid=1+len(order)
 for i,d in enumerate(REF):
  for route,a in ge.items():
   for end,s in [('in',-d),('out',d+a['distance'])]:
    x,z,t=point(a,s);beta=t+math.pi if end=='in'else t
    u=np.linspace(-AP,AP,41)
    xx=x+np.cos(beta)*u;zz=z-np.sin(beta)*u
    edge.extend([(xx[0],zz[0]),(xx[-1],zz[-1])])
    clear=min(np.min(np.abs(dist(b,xx,zz)))-3.5 for r,b in ge.items()if r!=route)
    assert clear>4,(route,clear)
    probes.append(dict(ordinal=i,distance_um=d,port=route+'_'+end,route=route,end=end,arc_s=s,xyz=[x,0,z],phi=math.degrees(beta),net=pid,field=pid+1,clearance_um=clear))
    pid+=2
 bounds=np.array(edge);align=lambda v:round(math.ceil((v+3.6+pad)/.72)*.72,8)
 xmin,zmin=[-align(v) for v in -bounds.min(axis=0)]
 xmax,zmax=[align(v) for v in bounds.max(axis=0)]
 y=10.8
 for a in ge.values():
  for l in [-208.,a['distance']+208.]:
   x,z,t=point(a,l)
   assert x<xmin-pml-5 or x>xmax+pml+5 or z<zmin-pml-5 or z>zmax+pml+5
 # Latest path comprises source offset, whole perimeter plus a terminal offset and transient clearance.
 ct=math.ceil((LEAD+sum(a['distance']for a in ge.values())+REF[-1])*1.525+109+tplus)
 header=dict(fdtd_gpu=1,fdtd_gpu_device=0,fdtd_mpi_enable=0,fdtd_float=1,sim_tool='ST_FULLWAVE',dimension=3,eim=0,structure='STRUCT_CHANNEL',profile_type='PROF_STEPINDEX',
   free_space_wavelength=1.31,background_index=1.5,delta=.0065,width=7,height=7,grid_size=h,grid_size_y=h,step_size=h,boundary_min=xmin,boundary_max=xmax,boundary_min_y=0,boundary_max_y=y,
   domain_min=zmin,domain_max=zmax,alpha=0,background_alpha=0,polarization=1,fdtd_stop_time_auto=0,fdtd_stop_auto=0,fdtd_stop_time=ct,fdtd_time_step_auto=1,fdtd_monitor_time_auto=0,fdtd_monitor_time=.131,
   fdtd_optimize_warned=1,fdtd_pml_width_x=pml,fdtd_pml_width_y=pml,fdtd_pml_width_z=pml,fdtd_dft_cw_timewindow='8*free_space_wavelength',fdtd_bc_bottom='FDTD_BC_SYMMETRIC',fdtd_launch_direction=3)
 launch=dict(launch_pathway=1,launch_type='LAUNCH_FILE',launch_position=0,launch_position_y=0,launch_position_z=-LEAD,launch_angle=yaw,launch_theta=0,launch_tilt=int(yaw!=0),launch_power=1,launch_file='lin_ey.m01',launch_align_file=0)
 header.update(launch)
 txt=''.join(f'{k} = {v}\n'for k,v in header.items())
 for i,key in enumerate(order):txt+=line(i+1,ge[key])
 txt+='\npathway 1\n\t1\nend pathway\n\nlaunch_field 1\n'+''.join(f'\t{k} = {v}\n'for k,v in launch.items())+'end launch_field\n\n'
 for p in probes:
  for k,flux,field in [('net',128,False),('field',0,True)]:txt+=monitor(p[k],p['xyz'],2*AP,2*AP,p['phi'],0,flux,field)
 if yaw:txt+=monitor(pid,(-1.44*math.sin(b),0,-LEAD-1.44*math.cos(b)),2*AP,2*AP,180+yaw)
 else:txt+=monitor(pid,(0,0,-LEAD-1.44),2*AP,2*AP,180)
 if scene:txt+=monitor(pid+1,((xmin+xmax)/2,0,(zmin+zmax)/2),xmax-xmin,zmax-zmin,0,90,0,True)
 n=math.prod(math.ceil(v/h-1.e-8)+1 for v in [xmax-xmin+2*pml,zmax-zmin+2*pml,y+pml])
 key=f'{tag}_{src}_{round(h*1000)}';env='-'.join(order)
 m=dict(yaw=yaw,key=key,src=src+'_in',thru=src+'_out',route=src,series=tag,angle=None,h=h,ct=ct,pml=pml,precision=1,active=len(order)>1,half=True,aperture=AP,pol=1,mode=1,ports=order,probes=probes,
    rear_id=pid,aperture_clearance_min=min(p['clearance_um']for p in probes),scene=pid+1 if scene else None,coordinates=ge,transform=trans,indep_geometry=sha(ARC),route_file_sha=data['input_sha'],
    domain=[xmin,zmin],maximum=[xmax,zmax],launch=launch,estimated_cells=n,design_sha=hashlib.sha256(txt.replace('\n','\r\n').encode()).hexdigest(),ymax=y,scope='actual three-arc cluster at a common height, local guided Ey, no prefix or suffix claim')
 return key+'_'+env,txt,m
def write(src,others,h,index,prio,rewrite=None,**kw):
 name,txt,m=case(src,others,h,**kw);k=('trmat_' if index else 'trwave_')+name
 if rewrite:txt,m=rewrite(txt,m)
 d=W/k;d.mkdir(parents=True,exist_ok=True);f=d/'design.ind'
 if not f.exists():f.write_text(txt,encoding='ascii')
 assert f.read_text()==txt
 for c in COMPONENTS:
  file=D/'aligned/new'/f'mode_{c}.m01';out=d/f'lin_{c}.m01'
  if not out.exists():os.link(file,out)
  assert sha(out)==sha(file)
 m['design_sha']=sha(f)
 if not (d/'task.json').exists():save(d/'meta.json',m)
 n=m['estimated_cells']
 cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
 expect=['out.tmn','log.txt','out.txt']+[f'out_m{i}_f1_{c}.dat'for i in [q['field']for q in m['probes']]+([m['scene']]if m['scene']else [])for c in COMPONENTS]
 if index:cmd+=['index_profile=1','fdtd_index_profile=1','slice_display_mode=DISPLAY_CONTOURMAPXZ','slice_position_y=0'];expect=['out.ipf']
 j=dict(id=k,cwd=d.relative_to(R).as_posix(),cmd=cmd,lane='cpu'if index else 'gpu',priority=prio,threads=1,ram=round(120+n*26/2**20) if index else round(160+n*68/2**20),vram=0 if index else round(275+n*85/2**20),timeout=1400 if index else 20000,
     precision_requested='index profile' if index else 'single',expects=expect,deps=[],gpu_limit=1 if n>17e6 else 2,group='triangle_mat'if index else 'triangle_wave',limit=1 if index else 2)
 return j,dict(id=k,h=h,n=n,source=src,order='|'.join(m['ports']),ct=m['ct'],box=[m['domain'],m['maximum']],clearance=m['aperture_clearance_min'],hash=m['design_sha'],ram=j['ram'],vram=j['vram'])
def sets(src):
 a,b=[k for k in lines if k!=src]
 return [[],[a],[b],[a,b]]
def commit(name,rows):
 q=[j for j,m in rows]
 table(W/(name+'.csv'),[m for j,m in rows])
 atomic(D/('triangle_'+name+'.queue.jsonl'),lambda f:f.write_text(''.join(json.dumps(j)+'\n'for j in q)))
 print(len(q))
if __name__=='__main__':
 x=[]
 for i,s in enumerate(lines):
  for ix,h in enumerate([.24,.18]):
   for l,others in enumerate(sets(s)):
    x.append(write(s,others,h,True,1.027+ix*.004+i*.002+l*.0002,scene=len(others)==2))
 commit('material',x)
