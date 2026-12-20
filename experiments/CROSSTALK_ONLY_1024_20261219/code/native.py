"""Bounded, resumable local FullWAVE checks. Never opens the previous job queue.
CLI with explicit --run is required for any solver invocation. A group is a live/blank pair.
Large domains use the verified one-job class. No benchmarking, no persistent task."""
from paths_xt import *
import time,datetime,shutil,subprocess as sp,psutil,ctypes,math,argparse
from ctypes import wintypes
BIN=Path(os.environ.get('RSOFT_BIN','C:/Keysight/PhotonicSolutions/2026/RSoft/bin'))
CREATE=getattr(sp,'CREATE_NO_WINDOW',0)
MIB=1048576
# (identifier, reference, isolating control, purpose, crop apertures)
PLAN=[
 ('origin_75_120_P1','far_75_120_P1','origin','quarter-cell origin shift, unchanged physical ports', [8.]),
 ('late_75_100_P1','far_75_100_P1','late','+105 um c*t, central 16 um at same samples plus 20 um aperture',[8.,9.,10.]),
 ('pml_75_120_P1','far_75_120_P1','pml','PML 2.4 to 3.6 um, all else fixed',[8.]),
 ('q90_90_100_P1','quarter_90_100_P1','copy','matched quarter control for finer grid',[8.]),
 ('q90_90_80_P1','quarter_90_80_P1','copy','next grid at original distant P3, no synthetic P4',[8.]),
 ('remote_45_150_P1','outer_45_150_P1','copy','remote matched pair after 0.18 um near-plane failure',[6.,7.,8.]),
 ('remote_45_120_P1','outer_45_120_P1','copy','adjacent remote grid for directional test',[6.,7.,8.]),
 ('fine_75_94737_P1','far_75_100_P1','refine','verify 75 deg three-cut stability at 19 cells per 1.8 um',[6.,7.,8.]),
 ('bridge_5_160_P1','smooth_5_240_P1','lowgrid','resolve 11 dB disagreement on 5 degree straight crossing next to dominant G4 arcs',[6.,7.,8.])]
ENV=dict(os.environ,KMP_BLOCKTIME='0',OMP_WAIT_POLICY='PASSIVE',OMP_THREAD_LIMIT='1',
         OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
def now():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def log(**r):
    with (WORK/'control_log.jsonl').open('a',encoding='utf8') as f:f.write(json.dumps(dict(time=now(),**r),ensure_ascii=False)+'\n')
def edit(text,k,val):
    txt,n=re.subn('(?m)^'+re.escape(k)+r' = [^\n]*$',k+' = '+str(val),text)
    require(n==1,k);return txt
def prepare(rec,role):
    ident,ref,ctrl,why,crops=rec
    raw=CROSS/'jobs'/(ref+'_'+role);d=NATIVE/(ident+'_'+role)
    d.mkdir(exist_ok=True)
    book={}
    m=json.loads(tracked(raw/'meta.json',book));txt=tracked(raw/'design.ind',book).decode('ascii').replace('\r\n','\n')
    require(m['active']==(role=='on') and m['src']=='P1' and 'fdtd_gpu = 1' in txt and m['precision']==1,'native deck')
    m.update(key=ident,series=ident.split('_')[0],reused=ref)
    if ctrl=='lowgrid':
        h=.16
        for name in ['grid_size','grid_size_y','step_size']:txt=edit(txt,name,h)
        require(all(abs(r/h-round(r/h))<1.e-8 for r in [m['x'],m['y'],m['z'],m['source_radius']]),'source and domain alignment')
        m.update(h=h)
    if ctrl=='refine':
        # The three cuts, source and all outer domain edges are exact multiples of 1.8.
        # One extra cell per 1.8 um keeps the Yee origin and physical geometry fixed.
        h=1.8/19
        for name in ['grid_size','grid_size_y','step_size']:txt=edit(txt,name,format(h,'.16g'))
        require(all(abs(r/h-round(r/h))<1.e-8 for r in [*m['plane_radius'],m['x'],m['y'],m['z'],m['source_radius']]),'physical alignment')
        m.update(h=h)
    if ctrl=='origin':
        z=round(m['h']/4,8)
        for key,a in [('boundary_min',-m['x']),('boundary_max',m['x']),('domain_min',-m['z']),('domain_max',m['z'])]:
            txt=edit(txt,key,round(a+z,8))
        m.update(shift=.25,domain=[round(-m['x']+z,8),round(-m['z']+z,8)])
    if ctrl=='late':
        m['ct']+=105;txt=edit(txt,'fdtd_stop_time',m['ct'])
        require(m['h']==.1,'common detector nodes only')
        # Preserve all signed flux monitors, including behind the source.
        def enlarge(match):
            s=match[0]
            if 'fieldoutputmask = 126' in s:s=s.replace('begin.width = 16.0','begin.width = 20.0').replace('begin.height = 16.0','begin.height = 20.0')
            return s
        txt=re.sub(r'(?ms)^time_monitor \d+.*?^end time_monitor',enlarge,txt)
        require(txt.count('begin.width = 20.0')==12,'DFT field expansion')
        m.update(aperture=10.,flux_aperture=8.)
        for p in m['probes']:p['clearance_um']-=2*abs(math.cos(math.radians(m['angle'])))
    if ctrl=='pml':
        m['pml']=3.6
        for tag in 'xyz':txt=edit(txt,'fdtd_pml_width_'+tag,3.6)
    if m.get('quadrant'):require(m['angle']==90 and all(p['port']!='P4' for p in m['probes']),'quarter domain')
    p=m['pml'];h=m['h']
    cells=int(math.ceil(((1 if m.get('quadrant') else 2)*(m['x']+p)/h+1)*(2*(m['z']+p)/h+1)*((m['y']+p)/h+1)))
    m['estimated_cells']=cells
    inputs={}
    def put(name,b):
        f=d/name
        if f.exists(): require(sha(f.read_bytes())==sha(b),f'changed input {d.name}/{name}')
        else:atomic(f,b)
        inputs[name]=sha(b)
    for c in ('ex','ey','ez','hx','hy','hz'):
        s=f'lin_{c}.m01';put(s,tracked(raw/s,book))
    put('design.ind',txt.replace('\n','\r\n').encode('ascii'))
    put('meta.json',json.dumps(m,ensure_ascii=False,indent=2).encode('utf8'))
    # The 71.46 M cell 75 degree control at identical dimensions consumed
    # 4,345 MiB (63.8 B/cell) on this device. Allow 70 B/cell plus 390 MiB.
    vram=round(275+cells*(70 if ctrl=='refine' else 85)/MIB)
    ctx=dict(id=d.name,prev=book,why=why,inputs=inputs,grid=h,cell_count=cells,vram=vram,
      # The largest matched jobs used at most 55.6 committed bytes/cell in a stable
      # admission window. Reserve 60 plus fixed overhead for this refinement.
      ram=round(170+cells*(60 if ctrl=='refine' else 70)/MIB),gpu_limit=1 if cells>17e6 else 2 if cells>8e6 else 4,
      outputs_required=['log.txt','out.txt','out.tmn']+[f"out_m{z['field']}_f1_{c}.dat" for z in m['probes'] for c in ('ex','ey','ez','hx','hy','hz')])
    return d,ctx
class Status(ctypes.Structure):
    _fields_=[('len',wintypes.DWORD),('load',wintypes.DWORD)]+[(k,ctypes.c_ulonglong) for k in ('total','physical','commit','commitfree','virtual','vfree','extended')]
def resources():
    mem=Status();mem.len=ctypes.sizeof(mem)
    require(ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(mem)),'memory query')
    r=sp.check_output(['nvidia-smi','--query-gpu=memory.free,utilization.gpu','--format=csv,noheader,nounits','-i','0'],text=True,creationflags=CREATE,timeout=12)
    v,u=[int(s.strip()) for s in r.strip().split(',')]
    return dict(ram=round(mem.physical/MIB),commit=round(mem.commitfree/MIB),vram=v,util=u)
def runone(d,j,maxwait):
    f=d/'task.json'
    if f.is_file() and obj(f)['state']=='COMPLETED':
        t=obj(f);require(t['inputs']==j['inputs'],'receipt deck')
        return True
    if f.exists() or (d/'out.tmn').exists():
        log(case=j['id'],step='prior_attempt_kept')
        return False
    start=time.monotonic()
    while True:
        r=resources()
        # WDDM host staging can be paged. Use actual free *commit* as a second limit.
        # Maintain free physical RAM for the foreground and the independent postprocessor.
        enough=(r['vram']>=j['vram']+115 and r['ram']>=min(1900,round(.55*j['ram'])+300)
                and r['commit']>=j['ram']*.95+340 and shutil.disk_usage(d).free>20*2**30)
        if enough:break
        if time.monotonic()-start>=maxwait:
            log(step='admission_deferred',case=d.name,available=r,requested=[j['vram'],j['ram']]);return False
        time.sleep(20)
    cmd=[str(BIN/'fullwave.exe'),'-hide','design.ind','prefix=out','wait=0']
    j.update(argv=cmd,state='RUNNING',start=now(),available=r,threads=1,solver='FullWAVE',precision='requested single')
    t=time.monotonic()
    with (d/'console.log').open('wb') as out:
        proc=psutil.Popen(cmd,cwd=d,stdin=sp.DEVNULL,stdout=out,stderr=sp.STDOUT,env=ENV,creationflags=CREATE)
        j.update(pid=proc.pid);save(f,j);log(step='start',case=d.name,pid=proc.pid,free=r)
        peak=0;last_change=time.monotonic();size0=-1;why=None
        while proc.poll() is None:
            try:proc.wait(timeout=12)
            except (sp.TimeoutExpired,psutil.TimeoutExpired):pass
            if proc.poll() is not None:break
            try:
                rss=proc.memory_info().rss/MIB
                peak=max(peak,rss)
                sizes=sum((d/q).stat().st_size for q in ('out.tmn','log.txt','console.log') if (d/q).is_file())
                if size0!=sizes:size0=sizes;last_change=time.monotonic()
                log(step='monitor',case=d.name,rss=round(rss),bytes=sizes,**resources())
                if time.monotonic()-last_change>1050 or time.monotonic()-t>5400:
                    why='no output change for 1050 s or wall cap';proc.terminate();break
            except (psutil.NoSuchProcess,FileNotFoundError):pass
            except (OSError,sp.SubprocessError) as exc:log(step='sensor',error=str(exc))
        rc=proc.wait()
    elapsed=time.monotonic()-t
    miss=[n for n in j['outputs_required'] if not (d/n).is_file() or not (d/n).stat().st_size]
    text=(d/'log.txt').read_text(errors='replace') if (d/'log.txt').is_file() else ''
    gpu='GPU Device=0' in text and 'Using GPU Enabled Code' in text and '2026 Build' in text and 'Actual Computation Time' in text
    confirmed=(not miss and rc==0 and gpu)
    outputs={n:sha((d/n).read_bytes()) for n in j['outputs_required'] if n not in miss}
    j.update(rc=rc,end=now(),elapsed=elapsed,peak_rss_mib=peak,missing=miss,outputs=outputs,reason=why,gpu=gpu,state='COMPLETED' if confirmed else 'FAILED')
    save(f,j);log(step=j['state'],case=d.name,elapsed=elapsed,rc=rc,gpu=gpu,missing=miss[:3])
    print(d.name,j['state'],round(elapsed,1),flush=True)
    return confirmed
def runplan(selection,execute,maxwait):
    items=[v for v in PLAN if not selection or v[0] in selection]
    require(len(items)==len(selection) or not selection,'unknown check')
    done=[];blocked=[]
    for rec in items:
        ident=rec[0]
        if execute and ident=='pml_75_120_P1':
            # Stop extra verification if the first two perturbations already contradict both branches.
            ctrl=CACHE/'origin_75_120_P1.pair.json'
            ref=CACHE/'far_75_120_P1.pair.json'
            def sub(p):
                return {(r['port'],r['ordinal']):r['xt_db'] for r in obj(p)['rows'] if r['mode']=='all' and r['aperture']==8}
            if ctrl.is_file() and ref.is_file():
                u,v=sub(ctrl),sub(ref)
                if all(max(abs(u[port,i]-v[port,i]) for i in range(3))>1 for port in ['P3','P4']):
                    log(step='skip_nondecisive_pml',case=ident);continue
        if execute and ident=='q90_90_80_P1' and not (CACHE/'q90_90_100_P1.pair.json').exists():
            blocked.append(ident);continue
        for role in ('off','on'):
            d,j=prepare(rec,role)
            if not execute:print(d.name,j['ram'],j['vram']);continue
            if not runone(d,j,maxwait):blocked.append(ident);break
        else:
            if execute:
                call=[sys.executable,'-B',str(CODE/'fields.py'),ident,'--native','--crops']+list(map(str,rec[4]))
                res=sp.run(call,cwd=CODE,env=ENV,creationflags=CREATE,capture_output=True,text=True)
                log(step='readout',case=ident,rc=res.returncode,stdout=res.stdout,stderr=res.stderr)
                if res.returncode:blocked.append(ident);print(res.stderr[-700:]);continue
                done.append(ident);print(res.stdout.strip(),flush=True)
    if execute:
        log(step='end',completed=done,pending=blocked)
        print('completed',done,'pending',blocked,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('cases',nargs='*');p.add_argument('--run',action='store_true');p.add_argument('--wait',type=int,default=180)
    p.add_argument('--after-45',action='store_true',help='chain the single refinement after the running 45 degree controls')
    p.add_argument('--after-75',action='store_true')
    args=p.parse_args()
    if args.after_75:
        limit=time.monotonic()+6600
        while not (CACHE/'fine_75_94737_P1.pair.json').is_file():
            if time.monotonic()>limit:raise TimeoutError('75 confirmation still pending')
            time.sleep(55)
    if args.after_45:
        limit=time.monotonic()+5400
        while not (CACHE/'remote_45_120_P1.pair.json').is_file():
            if time.monotonic()>limit:raise TimeoutError('remote45 pending, no simultaneous launch')
            time.sleep(60)
    runplan(args.cases,args.run,args.wait)
