"""Paired local parallel-guide FullWAVE. Both guides sampled in one global transverse field.
Preserve mode overlap at small separation. Launch a parity-pure field prepared from 2026 FemSIM.
"""
from pathlib import Path
import sys,os,math
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'02_POWER_NORMALIZATION'))
from poynting import *
from queue_g import monitor,COMPONENTS
from scipy.linalg import eigh
U=D/'fdtd'
def odd():
 # From the whole four-vector higher subspace find a state with dominant Ey and odd X.
 # The two true vector eigenvalues need not coincide. A launch superposition is not a single eigenmode.
 src=D/'fem/ref_7m';folder=U/'odd';folder.mkdir(parents=True,exist_ok=True)
 F=[];meta=[];hashes={};ne=[]
 for i in range(2,6):
  vals=[];head=[]
  for tag in COMPONENTS:
   fn=src/f'out_{tag}.m{i:02d}'
   x,y,v,h=g.field(fn);vals.append(v);head.append(h);hashes[fn.name]=sha(fn)
  ne.append(float(head[0][2].split()[5]));F.append(vals);meta.append(head)
 F=np.array(F);sel=[0,1,3,4];A=F[:,sel].reshape(4,4,-1);W=g.weights(x,y)
 G=g.form(A,A,W).real
 Ey=F[:,1];Ey=(Ey-Ey[:,:,::-1]+Ey[:,::-1,:]-Ey[:,::-1,::-1])/4
 score=Ey.reshape(4,-1).conj()@(Ey.reshape(4,-1)*W).T
 lam,V=eigh(score.real,G);a=V[:,-1]
 v=np.einsum('i,ijkl->jkl',a,F);phase=1 if np.real((v[1]*x[None,:]).sum())>0 else -1
 v*=phase
 # Enforce the physical y parity of Ey-even and x parity of Ey-odd.
 sign=np.array([-1,1,-1,1,-1,1])[:,None,None]
 u=(v+sign*v[:,::-1])*.5
 # Polar vector reflected about x with total eigenvalue -1.
 u=(u+np.array([1,-1,-1,-1,1,1])[:,None,None]*u[:,:,::-1])*.5
 relative=norm(u-v)/norm(v);major=norm(u[1])**2/(norm(u[0])**2+norm(u[1])**2)
 assert relative<.05 and major>.92,(relative,major)
 u/=math.sqrt(g.integrate(g.flux(u[sel]),x,y))
 eff=np.average(ne,weights=a*a)
 for n,c in enumerate(COMPONENTS):
  head=list(meta[0][n]);line=head[2].split();line[5]=f'{eff:.11f}';head[2]=' '.join(line)
  imag='OUTPUT_IMAG' in head[2];raw=u[n].imag if imag else u[n].real
  assert norm(raw*(1j if imag else 1.)-u[n])<1.e-9
  output=folder/('mode_'+c+'.m01')
  if not output.exists():
   with output.open('w',encoding='ascii')as f:f.write('\n'.join(head)+'\n');np.savetxt(f,raw.T,fmt='% .11E')
  assert norm(g.field(output)[2]-u[n])<1e-9
 basis=dict(input_sha=hashes,coeff=a*phase,major_fraction=major,projection_relative_error=relative,neff=ne,effective_index_launch_only=eff,parity='Ey even in y, odd in x',flux=g.integrate(g.flux(u[sel]),x,y))
 save(folder/'mapping.json',basis);print(major,relative)
def single(d,h,mode,active,tag='base',pml=2.4,stop=206,half=True,fp=1,long=False,prio=15):
 name=f'cplf_{tag}_d{d:g}_h{int(h*1000)}_{mode}_'+('on'if active else 'off')
 dd=U/name;dd.mkdir(exist_ok=True,parents=True)
 assert not (dd/'task.json').exists()
 offset=-d/2;z1=-18.;z2=22.5 if not long else 45.
 planes=[-9.,0.,9.,18.] if not long else [-9.,9.,27.,40.5]
 width=math.ceil((d/2+10.8)/h-1.e-7)*h;width=round(width,9);y=12.6;ap=9.
 head=dict(sim_tool='ST_FULLWAVE',dimension=3,eim=0,structure='STRUCT_CHANNEL',profile_type='PROF_STEPINDEX',free_space_wavelength=1.31,
  background_index=1.5,delta=.0065,width=7,height=7,grid_size=h,grid_size_y=h,step_size=h,boundary_min=-width,boundary_max=width,
  boundary_min_y=0 if half else -y,boundary_max_y=y,domain_min=z1,domain_max=z2,alpha=0,background_alpha=0,polarization=1,
  fdtd_gpu=1,fdtd_gpu_device=0,fdtd_mpi_enable=0,fdtd_float=fp,fdtd_stop_time_auto=0,fdtd_stop_auto=0,fdtd_stop_time=stop,
  fdtd_time_step_auto=1,fdtd_monitor_time_auto=0,fdtd_monitor_time=.131,fdtd_optimize_warned=1,
  fdtd_pml_width_x=pml,fdtd_pml_width_y=pml,fdtd_pml_width_z=pml,fdtd_dft_cw_timewindow='8*free_space_wavelength')
 if half:head['fdtd_bc_bottom']='FDTD_BC_SYMMETRIC'
 launch=dict(launch_pathway=1,launch_type='LAUNCH_FILE',launch_position=offset,launch_position_y=0,launch_position_z=-14.4,launch_angle=0,launch_theta=0,launch_tilt=0,launch_power=1,launch_file='mode_ey.m01',launch_align_file=0)
 head.update(launch);body=''.join(f'{k} = {v}\n'for k,v in head.items())
 for i,x in enumerate([offset,-offset] if active else [offset],1):
  body+=f'\nsegment {i}\n\tbegin.x = {x}\n\tbegin.z = -25\n\tend.x = {x}\n\tend.z = 56\n\textended = 1\nend segment\n'
 body+='\npathway 1\n\t1\nend pathway\n\nlaunch_field 1\n'+''.join(f'\t{k} = {v}\n' for k,v in launch.items())+'end launch_field\n'
 idx=3 if active else 2;pts=[];expected=['out.tmn','log.txt','out.txt']
 for z in planes:
  body+=monitor(idx,(0,0,z),d+2*ap,2*ap,0,0)
  body+=monitor(idx+1,(0,0,z),d+2*ap,2*ap,0,0,0,True)
  pts.append(dict(z=z,flux=idx,field=idx+1))
  expected+=[f'out_m{idx+1}_f1_{c}.dat'for c in COMPONENTS];idx+=2
 body+=monitor(idx,(0,0,-16.2),d+2*ap,2*ap,180,0)
 path=dd/'design.ind'
 if not path.exists():path.write_text(body,encoding='ascii')
 assert path.read_text()==body
 basis=R/'03_DIRECTIONAL_CROSSTALK/aligned/new' if mode=='F' else U/'odd'
 for c in COMPONENTS:
  q=basis/f'mode_{c}.m01';to=dd/q.name
  if not to.exists():os.link(q,to)
  assert sha(q)==sha(to)
 n=(1+2*(width+pml)/h)*(1+(z2-z1+2*pml)/h)*(1+(y+pml)/h)*(1 if half else 2)*(1 if fp else 1.9)
 m=dict(id=name,d=d,h=h,incident=mode,active=active,tag=tag,half=half,pol=1,fp=fp,domain_min=z1,domain_max=z2,half_width=width,pml=pml,ct=stop,planes=pts,rear=idx,aperture=ap,source_x=offset,source_z=-14.4,physical_scope='short co-directional pair only, no extrapolation',design_sha=sha(path))
 save(dd/'meta.json',m)
 job=dict(id=name,lane='gpu',cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],cwd=dd.relative_to(R).as_posix(),priority=prio,ram=round(200+n*72/2**20),vram=round(300+n*86/2**20),
   threads=1,deps=[],timeout=36000,expects=expected,gpu_limit=1 if n>17.e6 else 2 if n>8.e6 else 4,precision_requested='single' if fp else 'double')
 assert job['ram']<5700 and job['vram']<7040
 return job
def plan():
 odd();q=[]
 def add(*args,priority=15,**kw):
  for active in [False,True]:q.append(single(*args,**kw,active=active,prio=priority+.0002*len(q)))
 for i,(d,mode) in enumerate([(15,'X'),(10,'F'),(50,'X'),(27,'X'),(50,'F'),(15,'F'),(10,'X'),(35,'X')]):
  add(d,.18,mode,priority=8.40+i*.003 if i<3 else 12.45)
 for d,mode in [(15,'X'),(10,'F'),(50,'X'),(27,'X')]:
  add(d,.15,mode,priority=15.42)
  add(d,.12,mode,priority=16.71)
 for tag,kw in [('full',dict(half=False)),('pml',dict(pml=3.6)),('double',dict(fp=0)),('time',dict(stop=310)),('long',dict(long=True,stop=280))]:
  for d in [15,50]:add(d,.18,'X',tag=tag,priority=18.22,**kw)
 atomic(D/'fdtd_local.queue.jsonl',lambda z:z.write_text(''.join(json.dumps(j)+'\n'for j in q)))
 print(len(q),max(j['vram']for j in q))
if __name__=='__main__':plan()
