"""Generation and execution of local-frame weak-guidance 3-D BeamPROP jobs.
Sequence rows are [arc length in um, kx, ky] with k signed INWARD in 1/um.
The global propagation variable in the .ind project is centerline arclength.
"""
from common import *
import psutil,re

EXE=Path(shutil.which('bsimw32') or r'C:\Synopsys\PhotonicSolutions\2020.03\RSoft\bin\bsimw32.exe')
BFILES=[f'basis{i}.dat' for i in range(3)]
def attrs(d):
    return '\n'.join(f'{k} = {v}' for k,v in d.items())
def block(name,d):
    return name+'\n\t'+attrs(d).replace('\n','\n\t')+'\nend '+name.split()[0]+'\n'
def seg(n,start,end,**kw):
    return block(f'segment {n}',{'begin.x':0,'begin.y':0,'begin.z':f'{start:.12f}','end.x':0,'end.y':0,'end.z':f'{end:.12f}',**kw})
def make(seq,dx=.25,dz=.5,pad=24,lead=100,bc='BC_STBC',ref=False,
         width=7,ncore=1.5065,nclad=1.5,wave=1.31,vector=0,pol=None,
         profile_n=1.503,order=0,shift=0,slice_step=50,**extra):
    length=sum(v[0] for v in seq)+lead*2
    opts=dict(sim_tool='ST_BEAMPROP',dimension=3,eim=0,structure='STRUCT_CHANNEL',
       profile_type='PROF_STEPINDEX',free_space_wavelength=wave,background_index=nclad,
       delta=round(ncore-nclad,12),width=width,height=width,alpha=0,background_alpha=0,
       grid_size=dx,grid_size_y=dx,boundary_min=-pad+shift,boundary_max=pad+shift,
       boundary_min_y=-pad+shift,boundary_max_y=pad+shift,vector=vector,
       step_size=dz,bc_type=bc,scheme='SCHEME_CN',field_output_format='OUTPUT_AMP_PHASE_3D',
       monitor_output=1,pade_order=1 if not order else order,pade_order_denominator=order,
       slice_display_mode='DISPLAY_CONTOURMAPXZ',slice_step_size=slice_step,
       slice_output_format='OUTPUT_AMPLITUDE',slice_output_both=1,**extra)
    if pol is not None:opts['polarization']=pol
    parts=[attrs(opts)]
    sections=[seg(1,0,length)]
    z=lead; w=pad+8
    for L,kx,ky in seq:
        if not ref and math.hypot(kx,ky)>1e-13:
            n=len(sections)
            assert n<=16
            # n_eff ~ n(x,y) - n_ref (kx*x+ky*y). x',y' are normalized to half-width.
            q=-profile_n*w/opts['delta']
            expr=f'({q*kx:.15g})*x+({q*ky:.15g})*y'
            parts.append(block(f'user_profile {n}',dict(type='UF_EXPRESSION',expression=expr)))
            sections.append(seg(n+1,z,z+L,profile_type=f'PROF_USER_{n}',combine_mode='COMBINE_ADD',
                        **{'begin.width':2*w,'end.width':2*w,'begin.height':2*w,'end.height':2*w}))
        z+=L
    parts+=sections+['pathway 1\n\t1\nend pathway\n',
        block('launch_field 1',dict(launch_pathway=1,launch_type='LAUNCH_FILE',launch_file=BFILES[0]))]
    for i,(m,mt) in enumerate([(0,'FILE_POWER'),(-1,'TOTAL_POWER'),(1,'FILE_POWER'),(2,'FILE_POWER'),
                                (0,'FILE_PHASE'),(1,'FILE_PHASE'),(2,'FILE_PHASE')],1):
        kw=dict(pathway=int(m>=0),monitor_type='MONITOR_'+mt,monitor_mode=max(0,m),monitor_tilt=int(m>=0))
        if m>=0:kw['monitor_file']=BFILES[m]
        parts.append(block(f'monitor {i}',kw))
    return '\n\n'.join(parts).encode('ascii')
def launch(folder,design,args=None,timeout=1800,exe=EXE,threads=1,basis=BASIS,expected=('out.mon','out.fld'),data=None,affinity=None,auxiliary=None):
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=False)
    p=folder/'design.ind'
    p.write_bytes(design)
    if basis:
        for f in BFILES:
            try:os.link(basis/f,folder/f)
            except OSError:shutil.copyfile(basis/f,folder/f)
    for name,src in (auxiliary or {}).items():
        assert Path(name).name==name and not (folder/name).exists()
        try:os.link(src,folder/name)
        except OSError:shutil.copyfile(src,folder/name)
    cmd=[str(exe),'-hide','design.ind','prefix=out','wait=0',f'num_threads={threads}',*(args or [])]
    start=time.monotonic()
    env={**os.environ,'PATH':str(exe.parent)+os.pathsep+os.environ['PATH'],'OMP_NUM_THREADS':str(threads),'OMP_THREAD_LIMIT':str(threads),'MKL_NUM_THREADS':str(threads),
         'OMP_WAIT_POLICY':'PASSIVE','KMP_BLOCKTIME':'0'}
    meta=dict(start_utc=utc(),exe=exe.name,solver_sha256=sha(exe),design_sha256=sha(design),
              args=cmd[1:],basis_sha256={f:sha(folder/f) for f in BFILES} if basis else {},timeout_s=timeout,
              data=data)
    if auxiliary:meta['auxiliary_sha256']={name:sha(src) for name,src in auxiliary.items()}
    samples=[]
    with (folder/'stdout.log').open('wb') as out,(folder/'stderr.log').open('wb') as err:
        proc=subprocess.Popen(cmd,cwd=folder,env=env,stdout=out,stderr=err,
                         creationflags=0x08000000 | 0x00004000)
        if affinity:
            try:psutil.Process(proc.pid).cpu_affinity(affinity)
            except psutil.NoSuchProcess:pass
        meta.update(pid=proc.pid,affinity=affinity,thread_limit=threads)
        jwrite(folder/'running.json',meta)
        ps=psutil.Process(proc.pid)
        while proc.poll() is None:
            try:
                mt=ps.memory_info()
                samples.append([round(time.monotonic()-start,3),ps.cpu_percent(),mt.rss,ps.num_threads(),psutil.virtual_memory().available])
            except psutil.NoSuchProcess:break
            if time.monotonic()-start>timeout:
                proc.kill()
                meta['timeout']=True
                break
            try:proc.wait(timeout=2)
            except subprocess.TimeoutExpired: pass
        meta['rc']=proc.wait()
    jwrite(folder/'resources.json',samples,None)
    text='\n'.join(p.read_text(errors='replace') for p in (folder/'log.txt',folder/'stderr.log',folder/'stdout.log') if p.exists())
    errs=[x.strip() for x in text.splitlines() if re.search('error:|fatal|license checkout failed|license error|not authorized|invalid symbol',x,re.I)]
    missing=[x for x in expected if not (folder/x).exists() or (folder/x).stat().st_size<=0]
    meta.update(elapsed_s=round(time.monotonic()-start,3),end_utc=utc(),outputs=file_digest(folder),errors=errs,missing=missing,
                success=(meta['rc']==0 and not missing and not errs and not meta.get('timeout')),rss_max=max((r[2] for r in samples),default=None))
    jwrite(folder/'execution.json',meta)
    return meta
def probe():
    seq=[[866.145730218,0,1/15000],[866.145730218,0,-1/15000]]
    d=make(seq)
    for z in [20,400,1200]:
        p=S/'probe'/f'{time.time_ns()}_{z}'
        m=launch(p,d,['index_profile=1',f'domain_min={z}',f'domain_max={z}','slice_display_mode=DISPLAY_CONTOURMAPXY'],timeout=35,expected=['out.ipf'])
        print(p,m['success'],m['elapsed_s'],m['errors'],flush=True)
        if not m['success']:break
    else:
        for ref in [False,True]:
            p=S/'probe'/f'{time.time_ns()}_ref{int(ref)}'
            m=launch(p,make(seq,ref=ref),['monitor_step_size=2'],timeout=180)
            print(p,m['success'],m['elapsed_s'],m['errors'],flush=True)
if __name__=='__main__':probe()

def exact_source(design,mode=0):
    """Single source at global scope. 2020.03 does not honour a launch_field
    block alone in these CLI decks. Validate using the odd-file negative control."""
    src=design.decode('ascii')
    exp=r'launch_field 1\n[\s\S]*?end launch_field\n'
    assert len(re.findall(exp,src))==1
    body=re.sub(exp,'',src)
    return (f'launch_pathway = 1\nlaunch_type = LAUNCH_FILE\nlaunch_file = basis{mode}.dat\n'+body).encode('ascii')

