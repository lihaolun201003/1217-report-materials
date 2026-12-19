"""Full transverse complex128 Strang propagation of a device and a matched ruler.
This is an independent numerical model and does not use a native solver.
All writes go through the scheduler's per-job working directory.
"""
from pathlib import Path
import sys,os,math,time,hashlib
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
from prepare_migration import P,R,V,sha
sys.path.insert(0,str(V/'scripts'))
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import save
def digest(x):return hashlib.sha256(x.copy(order='C').tobytes()).hexdigest()
def propagate(cfg,seq,profiles=False,extra=None):
    import numpy as np
    import torch
    from field import Config,basis
    start=time.time();t0=time.monotonic()
    assert torch.cuda.is_available() and torch.cuda.device_count()==1
    torch.set_num_threads(1);torch.cuda.set_device(0)
    torch.backends.cuda.matmul.allow_tf32=False
    torch.backends.cudnn.allow_tf32=False
    cfg=Config(**cfg);x,n2,modes,kin,absorb,meta=basis(cfg)
    assert meta['eigen_residual']<1.e-8 and meta['odd_odd_eigen']<0
    k=2*math.pi/cfg.wave;B=k*cfg.no;n=len(x)
    seg=[[float(cfg.lead),0.,0.],*seq,[float(cfg.lead),0.,0.]]
    assert all(L>0 for L,_,_ in seg)
    assert n==modes.shape[-1]==modes.shape[-2] and modes.dtype==np.float64
    timing=dict(start_utc_epoch=start,model='complex128 paired full-domain split-step, finite-difference kinetic term',
        source=sha(Path(__file__)),definition=sha(V/'scripts/field.py'),n=n,dx=cfg.dx,ds=cfg.ds,mode_sha=digest(modes),
        field_basis='scalar even, odd X, odd Y of the centered, reflection-split eigenproblem',
        torch=str(torch.__version__),cuda_version=torch.version.cuda,card=torch.cuda.get_device_name(0),dtype='complex128',
        capability=list(torch.cuda.get_device_capability(0)),tf32=False,paired=True,graph=True,
        device_free_bytes=torch.cuda.mem_get_info()[0],fractional_endpoints=True)
    if extra:timing['case']=extra
    def cuda(z):
        return torch.from_numpy(np.ascontiguousarray(z,dtype=np.complex128)).to('cuda')
    def potential(kx,ky):
        g=kx*x[None,:]+ky*x[:,None]
        if cfg.law=='metric':return (k*k*(n2*(1-g)**2-cfg.no**2)+(kx*kx+ky*ky)*.25)/(2*B)
        if cfg.law=='lin':return k*k*(n2*(1-2*g)-cfg.no**2)/(2*B)
        if cfg.law=='add':return k*k*((np.sqrt(n2)-1.503*g)**2-cfg.no**2)/(2*B)
        raise KeyError(cfg.law)
    coords=[];status=[];planes=[];times=[];actions=[]
    free0=np.exp(1j*kin*cfg.ds)
    straight=potential(0.,0.);ds0=cfg.ds;period=max(1,round(25/ds0))
    with torch.no_grad(),torch.cuda.stream(torch.cuda.Stream()):
        origin=cuda(np.stack([modes[0],modes[0]]));f=origin.clone()
        assert f.dtype==torch.complex128
        half=torch.ones_like(f);both=torch.ones_like(f);free=cuda(free0)
        scratch=torch.empty_like(f);snap=torch.empty_like(f)
        projector=cuda(modes.reshape(3,-1))
        def observe(v,z,i):
            a=projector@v.reshape(2,-1).T
            power=a.abs().square().T
            windows=torch.linalg.vector_norm(v,dim=(-2,-1)).square().reshape(2,1)
            status.append(torch.cat([power,windows,a.real.T,a.imag.T],dim=1))
            coords.append((z,i))
            if profiles:
                I=v[0].abs().square()
                planes.append(torch.stack((I.sum(0),I.sum(1)))/cfg.dx)
        def fftstep():
            torch.fft.fft2(f,out=scratch)
            scratch.mul_(free)
            torch.fft.ifft2(scratch,out=f)
        def block(count):
            # Interior points only. Do not split the potential across trace sampling.
            for _ in range(count-1):
                fftstep();f.mul_(both)
            fftstep()
            torch.mul(f,half,out=snap)
            f.mul_(both)
        # Keep every warmup and graph operation outside the measurement.
        block(2);block(2);torch.cuda.synchronize()
        captured=torch.cuda.CUDAGraph()
        with torch.cuda.graph(captured,stream=torch.cuda.current_stream()):block(period)
        f.copy_(origin)
        observe(f,0.,-1);torch.cuda.synchronize()
        timing.update(setup_s=time.monotonic()-t0,period=period)
        save(Path('device.json'),timing)
        first=torch.cuda.Event(enable_timing=True);last=torch.cuda.Event(enable_timing=True)
        first.record()
        ss=0.;steps=0;replays=0
        t1=time.monotonic()
        for i,(L,kx,ky) in enumerate(seg):
            pot=np.stack([potential(kx,ky),straight])
            cnt=int(L/ds0);rem=L-cnt*ds0
            for ds,N in [(ds0,cnt),(rem,1)]:
                if ds<1.e-10 or N<=0:continue
                h=np.exp((1j*pot-absorb)*(ds/2))
                half.copy_(cuda(h));both.copy_(cuda(h**2))
                free.copy_(cuda(free0 if ds==ds0 else np.exp(1j*kin*ds)))
                f.mul_(half)
                p=0
                while p+period<=N:
                    captured.replay();replays+=1;p+=period
                    if p<N:observe(snap,ss+p*ds,i-1)
                    else:f.copy_(snap)
                if p<N:
                    for t in range(p,N):
                        fftstep()
                        f.mul_(half if t==N-1 else both)
                steps+=N;ss+=ds*N
                actions.append(dict(segment=i-1,L=ds*N,ds=ds,num_steps=N,last_z=ss))
            observe(f,ss,i-1)
            torch.cuda.synchronize()
            times.append(dict(segment=i-1,z_um=ss,steps=steps,time_s=time.monotonic()-t1,
                reserved_MiB=torch.cuda.max_memory_reserved()/2**20))
            print('segment',i-1,'z',round(ss,6),'steps',steps,'elapsed',round(times[-1]['time_s'],3),flush=True)
        last.record();torch.cuda.synchronize()
        timing.update(wall_propagation_s=time.monotonic()-t1,gpu_event_s=first.elapsed_time(last)*.001,
            replays=replays,steps=steps,measured_arms=2,samples=len(status),progress=times)
        measures=torch.stack(status).cpu().numpy()
        fields=f.cpu().numpy()
        if planes:profile=torch.stack(planes).cpu().numpy()
        timing.update(peak_reserved_MiB=torch.cuda.max_memory_reserved()/2**20,
               peak_allocated_MiB=torch.cuda.max_memory_allocated()/2**20,total_calculation_s=time.monotonic()-t0)
    assert len(status)==len(coords) and np.isfinite(measures).all()
    assert abs(ss-sum(g[0] for g in seg))<1e-6
    gain=float(np.max(np.diff(measures[:,:,3],axis=0)))
    projection=float(np.max(np.sum(measures[:,:,:3],axis=2)-measures[:,:,3]))
    assert measures[:,:,0].min()>0 and np.max(measures[:,:,3])<=1.+2.e-9 and projection<2.e-10 and gain<=5.e-9
    for idx in range(2):
        u=modes.reshape(3,-1)@fields[idx].ravel()
        assert np.max(abs(u-(measures[-1,idx,4:7]+1j*measures[-1,idx,7:10])))<1.e-10
        assert abs(np.linalg.norm(fields[idx])**2-measures[-1,idx,3])<1.e-10
    timing.update(max_sampled_gain=gain,max_observed_guide_minus_window=projection)
    trace=np.column_stack([coords,measures[:,0]]);reference=np.column_stack([coords,measures[:,1]])
    archive=dict(x_um=x,s_um=trace[:,0],trace=trace,reference=reference,field=fields[0],reference_field=fields[1],
                segment_steps=np.asarray([[v[k] for k in ('segment','L','ds','num_steps','last_z')] for v in actions]),
                sequence=np.asarray(seq))
    if planes:archive['profile']=profile
    def one(q):
        return dict(length_um=ss,steps=steps,fund=q[0],guided=sum(q[:3]),odd_x=q[1],odd_y=q[2],window=q[3],
                   amps=q[4:].tolist(),**meta)
    a,b=[one(v) for v in measures[-1]]
    ans=dict(sample=a,reference=b,**{sc+'_db':-10*math.log10(a[sc]/b[sc]) for sc in ['fund','guided','window']})
    return ans,archive,timing
