"""Straight-only CUDA error scan. No device input or reference is modified or replaced.
This diagnostic keeps the finite spatial operator and varies only the propagation step at each grid.
"""
from pathlib import Path
import os,sys,math,json,time,gc
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
from cuda_route import sha,queue,load,save,table,read,R,P,B,V,qualification
from cuda_pack import D as PACK
D=B/'cuda_step/straight';ARCH=D.parent/'archive'
FROZEN=((192,.25,24.,8.,[300,200,150,120,110,105,100,90,85,75],75),
        (224,.25,28.,10.,[300,150,110,105,100,75],100),
        (260,.20,26.,8.,[300,200,170,165,160,150,120],150),
        (320,.175,28.,10.,[300,250,225,220,215,200,150],200))
PROBE='bfit_cuda_ruler_'
def design(idx):
    runs=[];lookup={.25:1.50376111230,.2:1.50375323801,.175:1.50375831872}
    for n,dx,half,cap,counts,control in FROZEN[2*idx:2*idx+2]:
        k=2*math.pi/1.31;B0=1.5*k;bf=(lookup[dx]-1.5)*k
        Kmax=4/(B0*dx**2);even=Kmax*math.cos(math.pi/n)**2
        for r in counts+[control]:
            tag=f'n{n}_r{r}'
            if any(a['label']==tag for a in runs):tag+='_closed'
            h=75./r;damp=0. if tag.endswith('_closed') else .09
            assert r%5==0 and abs(n*dx-2*half)<1.e-6
            runs.append(dict(label=tag,n=n,dx_um=dx,half_um=half,cap_um=cap,damp=damp,r=r,h_um=h,
                 steps=60*r,total_um=4500.,nominal_neff=lookup[dx],straight_beta_rad_um=bf,
                 first_cycle_all_um=2*math.pi/(Kmax+bf),first_cycle_even_um=2*math.pi/(even+bf),
                 free_phase_max_rad=Kmax*h,extra_shell_available=bool((even+bf)*h>=2*math.pi),
                 cycle_margin_rad=(even+bf)*h-2*math.pi,free_symbol_even_max=even))
    return dict(id=PROBE+str(idx),cases=runs,source=sha(Path(__file__)),field=sha(V/'scripts/field.py'),
        cpu_gpu_control=qualification(),r9=sha(PACK/'00/receipt.json'),r9_input=sha(PACK/'00/input.json'),
        baseline='Measured complex field versus the exact fundamental of the same transverse conservative semidiscrete operator. The 0.25 um run includes the ordinary absorber. No coupling to adjacent guides.',
        lead='No optical bend or interface. The launch plane is z=0. Every saved plane is a multiple of 75 um. The terminal sample is always z=4500 um.')
def prepare():
    from prepare_kbar import frozen
    D.mkdir(exist_ok=True,parents=True)
    if (D/'protocol.json').exists():
        print('Already frozen',sha(D/'protocol.json'));return
    rows=[];jobs=[];ids=[]
    for idx in range(2):
        q=design(idx);d=D/str(idx);d.mkdir(exist_ok=True)
        frozen(d/'input.json',q);ids.append(sha(d/'input.json'))
        priority=[10.91,10.93][idx]
        rows.extend(dict(**v,id=q['id'],priority=priority,input_sha=ids[-1]) for v in q['cases'])
        jobs.append(dict(id=q['id'],lane='gpu',cmd=['python','-B','../../../../06_SPATIAL_BEND_CONVERGENCE/cuda_ruler.py','run'],
           cwd=d.relative_to(R).as_posix(),priority=priority,threads=1,ram=1200,vram=950,timeout=1800,
           deps=['bfit_cuda_pack_00'],expects=['receipt.json','observations.csv','fields.npz','traces.npz'],
           gpu_limit=2,group='cudaBPM',limit=1,precision_requested='complex128',model='straight split-step control',native=False))
    table(D/'predictions.csv',rows)
    q=B/'89_cuda_ruler.pending.jsonl';queue(q,jobs)
    frozen(D/'protocol.json',dict(program=sha(Path(__file__)),source=sha(ARCH/'proof.json'),cases=sha(D/'predictions.csv'),
        input=ids,queue=sha(q),created=time.time(),number=len(rows),steps=sum(r['steps'] for r in rows),
        preregistered_checks=[
         dict(test='short_prefix_9',criterion='The unmodified 192, h=1 straight replays the #9 matched straight, samples every 75 um to 4500 um, within 1e-8 in complex fundamental amplitude and window power.'),
         dict(test='zero_absorber',criterion='At each zero-damping control, the window power at every saved plane remains within 1e-9 of one. The guided fraction need not remain one.'),
         dict(test='phase_permission',criterion='A first extra wrapped free-frequency shell for an even/even wave is kinematically allowed only if (K_even_max+beta_f)*h reaches 2*pi. Full Nyquist rows have odd reflection parity. This does not guarantee strong power transfer.'),
         dict(test='phase_driven_enrichment',criterion='At dx=.25, half=24 and h=1, the fractional terminal power in |K+beta_f-2*pi/h|<0.02 exceeds 1e-8 and the window loss per centimeter exceeds 1e-4 dB.'),
         dict(test='step_025',criterion='Each standard 0.25 um step reference has terminal straight loss below 1e-5 dB on 4.5 mm.'),
         dict(test='0.75_vs_0.5',criterion='For the 224-square grid the 0.75 step has larger terminal fundamental loss than 0.5 by at least 10 times.'),
         dict(test='0.375_vs_0.25',criterion='For the 320-square grid the 0.375 step has larger terminal fundamental loss than 0.25 by at least 10 times.'),
         dict(test='unequal_severity',criterion='The 260-square step 0.5 can fold but has smaller window loss than both 192-square step 1 and 320-square step 0.375.')],
        sources='The measured #9 and 1026 archived runs informed these specified contrasts. These are follow-up mechanism controls, not blind prediction intervals.',
        error_budget='Record fundamental attenuation, window attenuation, radiation outside the guided basis, unwrapped carrier drift, unaligned and aligned L2, five shell widths, and same-grid change from the smallest step. The nominal 0.05 dB/cm is excluded.',
        isolation='All controls are new straight-only tests. Do not substitute any of them for the original route-specific straight.'))
    q.replace(B/'89_cuda_ruler.queue.jsonl')
    print('scheduled controls',len(rows),'steps',sum(r['steps'] for r in rows))
def solve_group(jobs):
    import torch
    import numpy as np
    from cuda_bpm import digest
    from field import Config,basis
    N=jobs[0]['n'];c=jobs[0];cfg=Config(dx=c['dx_um'],ds=.25,half=c['half_um'],cap=c['cap_um'])
    x,n2,modes,kin,absorb,meta=basis(cfg)
    assert kin.shape==(N,N) and meta['eigen_residual']<1.e-8
    u=modes[0];launch=u.astype(np.complex128)
    k=2*math.pi/cfg.wave;B0=k*cfg.no;beta=k*(meta['neff'][0]-cfg.no)
    V0=k*k*(n2-cfg.no**2)/(2*B0)
    Hv=np.fft.ifft2(kin*np.fft.fft2(u))+V0*u
    residual=float(np.linalg.norm(Hv-beta*u))
    assert residual<1.e-8 and np.array_equal(u,u[::-1,:]) and np.array_equal(u,u[:,::-1])
    def gpu(arr):return torch.from_numpy(np.ascontiguousarray(arr,dtype=np.complex128)).to('cuda')
    summary=[];fields={'u'+str(N):u,'K'+str(N):kin,'A'+str(N):absorb,'V'+str(N):V0};traces={}
    with torch.no_grad(),torch.cuda.stream(torch.cuda.Stream()):
        start=gpu(launch);f=start.clone();scratch=torch.empty_like(f);snap=torch.empty_like(f)
        free=torch.ones_like(f);half=torch.ones_like(f);both=torch.ones_like(f);projector=gpu(modes.reshape(3,-1))
        def advance():
            for i in range(5):
                torch.fft.fft2(f,out=scratch);scratch.mul_(free);torch.fft.ifft2(scratch,out=f)
                if i==4:torch.mul(f,half,out=snap)
                f.mul_(both)
        def observe(v):
            a=projector@v.ravel()
            return torch.cat([a.abs().square(),torch.linalg.vector_norm(v).square().reshape(1),a.real,a.imag])
        advance();advance();torch.cuda.synchronize()
        graph=torch.cuda.CUDAGraph()
        with torch.cuda.graph(graph,stream=torch.cuda.current_stream()):advance()
        for q in jobs:
            assert q['n']==N and q['dx_um']==cfg.dx and q['cap_um']==cfg.cap
            h=q['h_um'];r=q['r'];name=q['label']
            assert abs(q['straight_beta_rad_um']-beta)<1.e-8 and abs(75.-r*h)<1e-10
            damping=absorb if q['damp'] else 0.
            d0=np.exp((1j*V0-damping)*(.5*h))
            half.copy_(gpu(d0));both.copy_(gpu(d0*d0));free.copy_(gpu(np.exp(1j*kin*h)))
            f.copy_(start);status=[observe(f)];f.mul_(half)
            torch.cuda.synchronize()
            st=torch.cuda.Event(enable_timing=True);stop=torch.cuda.Event(enable_timing=True)
            t0=time.monotonic();st.record()
            for section in range(60):
                for b in range(r//5):graph.replay()
                status.append(observe(snap))
            stop.record();torch.cuda.synchronize()
            elapsed=time.monotonic()-t0;device_ms=st.elapsed_time(stop)
            data=torch.stack(status).cpu().numpy();end=snap.cpu().numpy().copy()
            assert end.dtype==np.complex128 and data.shape==(61,10) and np.isfinite(data).all()
            assert np.max(abs(data[:,1:3]))<1.e-15 and abs(data[0,0]-1)<1.e-9
            assert np.max(data[:,3])<=1.+1.e-8 and np.max(np.diff(data[:,3]))<1.e-8
            a=modes.reshape(3,-1)@end.ravel()
            assert np.max(abs(a-(data[-1,4:7]+1j*data[-1,7:10])))<1.e-10
            assert abs(np.vdot(end,end).real-data[-1,3])<1.e-10
            traces[name]=np.column_stack([75.*np.arange(61),data]);fields[name]=end
            summary.append(dict(label=name,n=N,h_um=h,steps=r*60,damping=q['damp'],phase_slope_exact=beta,
                     mode_sha=digest(modes),residual=residual,elapsed_s=elapsed,gpu_ms=device_ms,
                     fund=data[-1,0],window=data[-1,3],max_odd=float(np.max(data[:,1:3])),
                     phase_deg=float(np.angle(a[0],deg=True)),max_growth=float(np.diff(data[:,3]).max())))
            print(name,'step',round(h,7),'wall',round(elapsed,3),'P0',round(float(data[-1,0]),11),flush=True)
    return fields,traces,summary
def run():
    d=Path.cwd();assert d.parent==D
    inp=load(d/'input.json');idx=int(d.name);protocol=load(D/'protocol.json')
    assert inp==design(idx) and protocol['input'][idx]==sha(d/'input.json')
    assert sha(B/'89_cuda_ruler.queue.jsonl')==protocol['queue'] and protocol['program']==sha(Path(__file__))
    import numpy as np
    import torch
    assert torch.cuda.is_available() and torch.cuda.device_count()==1
    torch.set_num_threads(1);torch.cuda.set_device(0);torch.backends.cuda.matmul.allow_tf32=False;torch.backends.cudnn.allow_tf32=False
    allfields={};alltraces={};answers=[]
    for n in sorted({a['n'] for a in inp['cases']}):
        a,b,c=solve_group([q for q in inp['cases'] if q['n']==n])
        allfields.update(a);alltraces.update(b);answers.extend(c)
        gc.collect()
    table(d/'observations.csv',answers)
    np.savez(d/'fields.npz',**allfields);np.savez(d/'traces.npz',**alltraces)
    save(d/'receipt.json',dict(id=inp['id'],dtype='complex128',native=False,source=sha(Path(__file__)),
          hardware=torch.cuda.get_device_name(0),torch=torch.__version__,cuda=torch.version.cuda,
          steps=sum(q['steps'] for q in answers),n_cases=len(answers),tf32=torch.backends.cuda.matmul.allow_tf32,
          input=sha(d/'input.json'),protocol=sha(D/'protocol.json'),plan=protocol['cases'],
          peak_mib=torch.cuda.max_memory_allocated()/2**20,peak_pool_mib=torch.cuda.max_memory_reserved()/2**20,
          outputs={f:sha(d/f) for f in ['observations.csv','fields.npz','traces.npz']}))
if __name__=='__main__':
    if 'run' in sys.argv:run()
    elif '--prepare' in sys.argv:prepare()
