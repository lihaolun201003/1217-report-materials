"""Open boundary after a measured, matched common plane. Complete trajectory and source split.
Paraxial transfer on a finite-difference Laplacian with an extended fourth-power absorber.
No incoming phase is fitted. The supported native launch comparison is paired on the file SHA.
"""
from pathlib import Path
import sys,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
sys.path.insert(0,str(V/'scripts'))
import open_pair as op
from postbeam import read_field,ortho_projector
import numpy as np
from scipy import fft
D=Path(__file__).resolve().parent;U=D/'branches';B=D/'continuation'
def enqueue():
 plans=[];manifest=[]
 def add(board,tier,outer,step,sel,damping,terminal,pr=9.2):
  for v in ['on','off']:
   parent=f"brx_{board}_{tier}_BC_STBC_{'24.5' if tier=='C' else '24'}_6000_{sel}18_{v}"
   input_dir=U/parent
   assert (input_dir/'incident.fld').is_file()
   ident=f"brn_{board}_{tier}_{outer}_{step:g}_{sel}_{damping:g}_{'end'if terminal else '6mm'}_{v}"
   d=B/ident;d.mkdir(parents=True,exist_ok=True)
   m=load(input_dir/'branch.json')
   assert sha(input_dir/'incident.fld')==m['incident_selected_sha']
   j=dict(id=ident,board=board,tier=tier,parent=parent,sha_incident=m['incident_selected_sha'],receiver=m['receiver'],step=step,outer_um=outer,selection=sel,damping=damping,terminal=terminal,archived_code_sha=sha(Path(op.__file__)))
   save(d/'parameters.json',j);manifest.append(j)
   plans.append(dict(id=ident,lane='num',cmd=['python','../../branch_fft.py','run'],cwd=d.relative_to(R).as_posix(),priority=pr+.0001*len(plans),group='br_fft',limit=3,ram=220 if tier=='C' else 315,threads=1,timeout=48000,deps=[],expects=['trajectory.npz','outcome.json']))
 for sel in ('total','source','other'):add('Z2177','C',21,1.,sel,.12,True,9.0 if sel=='total' else 10.1)
 add('Z2177','M',21,1.,'total',.12,True,12.5)
 add('Z2177','C',35,1.,'total',.12,True,11.4)
 add('Z2177','C',21,.5,'total',.12,True,17.1)
 for tag in ('Z2177','Z1778'):
  add(tag,'C',35,1.,'total',.06,False,19.03)
  add(tag,'M',21,1.,'total',.12,False,13.15)
 add('Z1778','C',21,1.,'total',.12,True,11.5)
 add('Z1778','C',35,1.,'total',.12,True,17.35)
 add('Z1778','M',21,1.,'total',.12,True,19.2)
 table(D/'continuation_plan.csv',manifest)
 atomic(D/'continuation.queue.jsonl',lambda x:x.write_text(''.join(json.dumps(j)+'\n' for j in plans)))
 print('fft trajectories',len(plans))
def run():
 info=load('parameters.json');fdir=U/info['parent'];m=load(fdir/'branch.json')
 assert info['sha_incident']==sha(fdir/'incident.fld') and info['archived_code_sha']==sha(Path(op.__file__))
 x0,y0,u,z0=read_field(fdir/'incident.fld')
 h=m['mesh'];dx=m['dx'];dy=m['dy'];outer=info['outer_um'];step=info['step'];on=m['receiver']
 board=m['board'];q=load(op.D/op.BOARDS[board]/'C/projection.json')
 assert np.max(abs(np.diff(x0)-h))<1e-7 and np.max(abs(np.diff(y0)-h))<1e-7
 assert abs(z0-m['start_um'])<.001 and 0<=q['peel_um']-z0<1.01
 x,ix,ax=op.extend(x0,outer,h);y,iy,ay=op.extend(y0,outer,h)
 frame=op.split(q,x[0],x[-1]);part=next(k for k,v in enumerate(frame) if v[-1]=='peel')
 assert abs(sum(i[0] for i in frame[:part])-q['peel_um'])<1e-6
 segments=[(q['peel_um']-z0,0.,0.,True,True,'')]+frame[part:]
 assert abs(sum(i[0] for i in segments)+z0-m['terminal_um'])<1e-6
 zmax=m['terminal_um'] if info['terminal'] else z0+6000.
 tx,cell,dev=ortho_projector(tuple(x0),tuple(y0))
 rx,_,dev2=ortho_projector(tuple(x0-dx),tuple(y0-dy))
 proj=np.vstack([tx,rx]);del tx,rx
 f=np.zeros((len(y),len(x)),np.complex128)
 # Match the entire initial window, including the measured power outside the three guided modes.
 f[iy,ix]=u*math.sqrt(m['initial_window']/m['original_norm'])
 def profile(u,v):return np.outer(op.fraction(y,v,7.,h),op.fraction(x,u,7.,h))
 main=profile(0.,0.);target=profile(dx,dy)
 assert abs(target.sum()*h*h-49)<1.e-6
 K=2*math.pi/1.31;beta=K*1.5;atten=info['damping']*(ay[:,None]+ax[None,:])
 lap=lambda n:-4*np.sin(math.pi*fft.fftfreq(n))**2/h**2
 freq=(lap(len(x))[None,:]+lap(len(y))[:,None])/(2*beta)
 T0=np.exp(1j*step*freq)
 samples=[];events=[];count=0;z=z0
 def observe(z0,field):
  a=proj@field[iy,ix].ravel();v=abs(a)**2;p=np.vdot(field,field).real*h*h
  assert max(v[:3].sum(),v[3:].sum())<=p+1e-10
  samples.append([z0,p,*v,*a.real,*a.imag])
 observe(z0,f)
 for length,kx,ky,primary,passive,moving in segments:
  if z>=zmax-1e-7:break
  length=min(length,zmax-z);n=int(length//step);rem=length-n*step
  rb=1.5-1.503*(x[None,:]*kx+y[:,None]*ky)
  if primary:rb+=.0065*main
  if passive and on:rb+=.0065*target
  if moving:
   assert moving=='peel'
   yy=op.fraction(y,0.,7.,h);use=np.flatnonzero(yy>1e-9)
   sl=slice(use[0],use[-1]+1)
  loc=0.
  for ds,steps in [(step,n),(rem,1)]:
   if ds<1.e-9 or steps<=0:continue
   fac=1j*K*K*ds/(4*beta)
   W=np.exp(fac*(rb**2-1.5**2)-.5*ds*atten);W2=W*W
   T=T0 if ds==step else np.exp(1j*ds*freq);stride=max(1,round(10./ds))
   if not moving:f*=W
   for i in range(steps):
    if moving:
     l,r=op.wall(q,False,loc+(i+.5)*ds)
     d=.0065*np.outer(yy[sl],op.fraction(x,(l+r)/2,r-l,h))
     extra=np.exp(fac*d*(2*rb[sl]+d))
     f*=W;f[sl]*=extra
    f=fft.fft2(f,overwrite_x=True,workers=1);f*=T;f=fft.ifft2(f,overwrite_x=True,workers=1)
    last=i+1==steps;sample=(i+1)%stride==0
    s=z+loc+(i+1)*ds;count+=1
    if moving:f*=W;f[sl]*=extra
    elif last:f*=W
    elif sample:observe(s,f*W);f*=W2
    else:f*=W2
    if last or (moving and sample):observe(s,f)
    if count%1600==0:save(Path('progress.json'),dict(z=s,start=z0,max=zmax,clock=time.time()))
   loc+=ds*steps
  assert abs(loc-length)<1e-6
  z+=loc;events.append(z)
 a=np.array(samples)
 assert abs(a[-1,0]-zmax)<1e-6 and np.max(np.diff(a[:,1]))<1e-8
 assert np.all(np.diff(a[:,0])>0) and np.isfinite(a).all()
 np.savez_compressed('trajectory.npz',samples=a,x=x,y=y,field=f,entrance_x=x0,entrance_y=y0)
 r=dict(**info,sha_npz=sha(Path('trajectory.npz')),start=z0,end=zmax,peel=m['peel_um'],h=h,steps=count,entry_norm=a[0,1],end_norm=a[-1,1],entry_rx=db(a[0,5:8].sum()),output_rx=db(a[-1,5:8].sum()),max_growth=np.max(np.diff(a[:,1])),boundaries=events,absolute_xt=False)
 save(Path('outcome.json'),r)
 print(r)
if __name__=='__main__':
 if len(sys.argv)==1:enqueue()
 else:run()
