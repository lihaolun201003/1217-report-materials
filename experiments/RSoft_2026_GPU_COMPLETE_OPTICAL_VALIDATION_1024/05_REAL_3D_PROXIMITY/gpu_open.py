"""Reproduce open_pair on CUDA complex128. No use of surrogate power factors.
One torch/FFT process can run alongside a native GPU job only through dispatch.
Base launch, exact bend positions, windows, dt and discrete operators retained.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
sys.path.insert(0,str(V/'scripts'))
import open_pair as op
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy import fft
D=Path(__file__).resolve().parent;Q=D/'cuda_open'
def tag_name(b,t,on,variant):return f'cuop_{variant}_{b}_{t}_'+('active'if on else 'blank')
def controls(b,t,on,priority,variant='same',**kw):
 k=tag_name(b,t,on,variant);p=Q/k;p.mkdir(exist_ok=True,parents=True)
 h,dz,pad,outer=op.SETTINGS[t];cfg=dict(id=k,tier=t,board=b,active=on,variant=variant,h=h,dz=dz,pad=pad,outer=outer,
  absorber=.12,reference_n=1.5,matched_n=1.5,lap='FD',graph=True,code=sha(Path(op.__file__)),
  geometry=sha(op.D/op.BOARDS[b]/'C/projection.json'),mode=sha(op.BASIS/op.BFILES[0]))
 cfg.update(kw)
 if (p/'parameters.json').exists():assert cfg==load(p/'parameters.json')
 else:save(p/'parameters.json',cfg)
 return dict(id=k,cwd=p.relative_to(R).as_posix(),lane='gpu',cmd=['python','../../gpu_open.py','run'],priority=priority,threads=1,ram=1550,vram=1450,
  timeout=8800,deps=[],expects=['answer.json','trajectory.npz','device.json','receipt.json'],group='cuda_open',limit=1,
  precision_requested='complex128',gpu_limit=2,model='split-step Fourier',native=False)
def file(name,specs):
 atomic(D/('cuda_'+name+'.queue.jsonl'),lambda p:p.write_text(''.join(json.dumps(j)+'\n' for j in specs)))
def validate(cfg,x,y,f,samples):
 if cfg['variant'] not in ('same','eager'):return dict(status='extension',cpu_xcheck=False,not_native=True)
 key=f"{cfg['board']}_{cfg['tier']}_"+('active' if cfg['active']else'blank')
 row=next(r for r in read(D/'open_individual.csv') if r['key']==key)
 file=op.HOME/(key+'.npz') if row['origin']=='historical'else D/'open_boundary'/key/'output.npz'
 assert sha(file)==row['raw_hash']
 with np.load(file,allow_pickle=False)as f0:
  assert np.array_equal(x,f0['x']) and np.array_equal(y,f0['y'])
  a=f0['samples'];F=f0['output']
  assert a.shape==samples.shape and np.max(abs(a[:,0]-samples[:,0]))<1e-7
  eL2=np.linalg.norm(f-F)/np.linalg.norm(F)
  ca=a[:,8:14]+1j*a[:,14:20];cb=samples[:,8:14]+1j*samples[:,14:20]
  delta=abs(ca-cb);dev=np.max(abs(a[:,1]-samples[:,1]))
  x0=a[:,5:8].sum(axis=1);x1=samples[:,5:8].sum(axis=1)
  sel=x0>1.e-14
  dbdiff=np.max(abs(10*np.log10(x1[sel]/x0[sel]))) if sel.any() else None
  assert cfg['code']==row['code'] and cfg['mode']==row['launch_sha'] and cfg['geometry']==row['projection_def']
  ok=bool(eL2<1e-8 and delta.max()<1e-8 and dev<1e-8 and (dbdiff is None or dbdiff<.001))
  return dict(status='PASS'if ok else 'UNCONVERGED',cpu_xcheck=ok,cpu_source=file.as_posix(),cpu_sha=sha(file),cpu_original_s=float(row['runtime_s']),origin=row['origin'],
    end_field_relative_L2=eL2,max_abs_modal_complex_diff=delta.max(),max_total_power_diff=dev,max_rx_excess_delta_above_minus140_db=dbdiff,
    n_compared=int(sel.sum()),n_frames=len(a),end_cpu_rx_db=db(x0[-1]),end_gpu_rx_db=db(x1[-1]),absolute_xt=False)
def propagate(cfg):
 import torch
 cr=time.time()
 torch.set_num_threads(1)
 assert torch.cuda.is_available() and torch.cuda.device_count()==1
 device=torch.device('cuda:0')
 torch.cuda.set_device(device)
 torch.backends.cuda.matmul.allow_tf32=False
 attrs=dict(torch=str(torch.__version__),cuda_version=torch.version.cuda,card=torch.cuda.get_device_name(0),
   dtype='complex128',tf32=False,compute_capability=list(torch.cuda.get_device_capability(0)),started=cr,
   free_device_bytes=torch.cuda.mem_get_info()[0],source_sha=sha(Path(__file__)))
 save(Path('device.json'),attrs)
 assert attrs['free_device_bytes']>880*2**20
 qfile=op.D/op.BOARDS[cfg['board']]/'C/projection.json'
 assert cfg['geometry']==sha(qfile) and cfg['code']==sha(Path(op.__file__)) and cfg['mode']==sha(op.BASIS/op.BFILES[0])
 q=load(qfile);h,step,pad,outer,live=[cfg[c]for c in ('h','dz','pad','outer','active')]
 dx=q['dx'];dy=q['dy'];x0=op.aperture(dx,h,pad);y0=op.aperture(dy,h,pad)
 x,ix,ax=op.extend(x0,outer,h);y,iy,ay=op.extend(y0,outer,h);frame=op.split(q,x[0],x[-1])
 def full(u,v):return np.outer(op.fraction(y,v,7.,h),op.fraction(x,u,7.,h))
 source=full(0.,0.);receiver=full(dx,dy)
 assert all(abs(a.sum()*h*h-49)<1.e-7 for a in [source,receiver])
 X0,Y0=np.meshgrid(x0,y0);g,j,w,_=op.read_field(op.BASIS/op.BFILES[0])
 seed=RegularGridInterpolator((j,g),w,bounds_error=False,fill_value=0.)((Y0,X0))
 f0=np.zeros((len(y),len(x)),np.complex128);f0[iy,ix]=seed/(h*np.linalg.norm(seed))
 tx,cell,e=op.ortho_projector(tuple(x0),tuple(y0));rx,_,r=op.ortho_projector(tuple(x0-dx),tuple(y0-dy))
 assert abs(cell-h*h)<1e-9
 proj=np.vstack([tx,rx]);del tx,rx
 k0=2*math.pi/1.31;B=k0*cfg['reference_n'];gamma=cfg['absorber']*(ay[:,None]+ax[None,:])
 def lap(n):
  k=2*math.pi*fft.fftfreq(n)/h
  if cfg['lap']=='FD':return -4*np.sin(math.pi*fft.fftfreq(n))**2/h**2
  if cfg['lap']=='FD4':return (-4*np.sin(k*h/2)**2/h**2)*(1.+np.sin(k*h/2)**2/3.)
  if cfg['lap']=='spectral':return -k*k
  raise ValueError(cfg['lap'])
 freq=(lap(len(x))[None,:]+lap(len(y))[:,None])/(2*B)
 trans=np.exp(1j*step*freq)
 def arr(a):return torch.from_numpy(np.ascontiguousarray(a,dtype=np.complex128)).to(device)
 with torch.no_grad(),torch.cuda.stream(torch.cuda.Stream()):
  f=arr(f0);tmp=torch.empty_like(f);T=arr(trans);H=arr(trans);HH=arr(trans);G=arr(proj)
  frames=[];times=[];walls=[];s=0.;total=0;tic=time.monotonic();trace=[]
  def observe(z):
   u=G@f[iy,ix].reshape(-1)
   norm=torch.linalg.vector_norm(f)**2*(h*h)
   frames.append(torch.cat([norm.reshape(1),u.abs().square(),u.real,u.imag]))
   times.append(z)
  def stepfft():
   torch.fft.fft2(f,out=tmp);tmp.mul_(T);torch.fft.ifft2(tmp,out=f)
  def group(nd):
   f.mul_(H)
   for ii in range(nd):
    stepfft();f.mul_(H if ii==nd-1 else HH)
  period=max(1,round(25./step));captured=None
  # Warmup and graph construction always use a throwaway copy on a non-default stream.
  group(2);group(2);torch.cuda.synchronize()
  if cfg.get('graph'):
   captured=torch.cuda.CUDAGraph()
   with torch.cuda.graph(captured,stream=torch.cuda.current_stream()):group(period)
  f.copy_(arr(f0));observe(0.)
  def batch():
   if captured:captured.replay()
   else:group(period)
  torch.cuda.synchronize()
  attrs.update(setup_s=time.time()-cr,graph=bool(captured),nx=len(x),ny=len(y));save(Path('device.json'),attrs)
  for ci,(length,kx,ky,primary,passive,motion) in enumerate(frame):
   n=int(math.floor(length/step));rem=length-n*step
   base=1.5-1.503*(kx*x[None,:]+ky*y[:,None])
   if primary:base+=.0065*source
   if passive and live:base+=.0065*receiver
   dynamic=motion and (motion=='peel' or live)
   if dynamic:
    entry=motion=='entry';line=op.fraction(y,dy if entry else 0.,7.,h);rng=np.flatnonzero(line>1.e-8)
    cut=slice(rng[0],rng[-1]+1);assert np.max((source if entry else receiver)[cut])==0.
    b0=base[cut];by=line[cut]
    for a in np.linspace(0,length,17):
     l0,r0=op.wall(q,entry,a-length if entry else a);walls.append([s+a,l0,r0,dy if entry else 0.])
   local=0.
   for ds,count in ((step,n),(rem,1)):
    if ds<1.e-9 or count<=0:continue
    fact=1j*k0*k0*ds/(4*B);gamma0=cfg['matched_n']
    mask=np.exp(fact*(base**2-gamma0**2)-.5*ds*gamma)
    H.copy_(arr(mask));HH.copy_(arr(mask**2));T.copy_(arr(trans if ds==step else np.exp(1j*ds*freq)))
    if dynamic:
     for jj in range(count):
      z=local+(jj+.5)*ds
      l,r=op.wall(q,entry,z-length if entry else z)
      add=.0065*np.outer(by,op.fraction(x,.5*(l+r),r-l,h))
      W=arr(np.exp(fact*add*(2*b0+add)))
      f.mul_(H);f[cut].mul_(W);stepfft();f.mul_(H);f[cut].mul_(W)
      if (jj+1)%period==0 or jj+1==count:observe(s+local+(jj+1)*ds)
    else:
     blocks=count//period
     for u in range(blocks):
      batch();observe(s+local+(u+1)*period*ds)
      if u%200==199:
       torch.cuda.synchronize()
       save(Path('progress.json'),dict(z=s+local+(u+1)*period*ds,ci=ci,clock=time.time(),L=q['length_um']))
     last=count-blocks*period
     if last:
      group(last);observe(s+local+count*ds)
    local+=ds*count;total+=count
   assert abs(local-length)<1e-6
   s+=length;torch.cuda.synchronize()
   trace.append(dict(segment=ci,z=s,time=time.monotonic()-tic,moving=motion,mem_mib=torch.cuda.max_memory_reserved()/2**20))
   save(Path('progress.json'),dict(z=s,ci=ci,clock=time.time(),L=q['length_um']))
  f_out=f.cpu().numpy();samples=np.column_stack([times,torch.stack(frames).cpu().numpy()])
  elapsed=time.monotonic()-tic
  attrs.update(peak_reserved_MiB=torch.cuda.max_memory_reserved()/2**20,allocated_MiB=torch.cuda.max_memory_allocated()/2**20)
  save(Path('device.json'),attrs)
 table(Path('segments.csv'),trace)
 assert abs(samples[-1,0]-q['length_um'])<1.e-7 and np.all(np.diff(samples[:,0])>0) and np.isfinite(samples).all()
 assert abs(samples[0,1]-1)<1.e-8 and samples[0,2]>.9999999
 assert np.max(np.diff(samples[:,1]))<1e-8 and np.min(samples[:,1])>0
 np.savez_compressed('trajectory.npz',samples=samples,x=x,y=y,output=f_out,wall_um=np.array(walls))
 v=samples[:,5:8].sum(1);end=np.argmin(abs(samples[:,0]-q['peel_um']))
 assert abs(samples[end,0]-q['peel_um'])<1e-6
 ans=dict(**cfg,steps=total,runtime_s=elapsed,common_db=db(v[end]),output_db=db(v[-1]),max_growth=np.max(np.diff(samples[:,1])),
  input=samples[0,2],final_norm=samples[-1,1],absolute_xt=False,output_sha=sha(Path('trajectory.npz')))
 save(Path('answer.json'),ans)
 proof=validate(cfg,x,y,f_out,samples)
 save(Path('receipt.json'),proof)
 print('output',ans['output_db'],ans['common_db'],'runtime',elapsed,proof,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='plan':file('verify',[controls('Z2177','C',True,10.502)])
 else:propagate(load(Path('parameters.json')))
