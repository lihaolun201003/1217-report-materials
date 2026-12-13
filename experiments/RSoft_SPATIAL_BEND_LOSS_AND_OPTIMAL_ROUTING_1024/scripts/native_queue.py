"""Licensed RSoft batch execution. Each command has its own directory.
A straight run of sufficient physical length gives distinct native, not interpolated,
samples at exactly the monitored stations of multiple structures. See matching check.
"""
from beam import *
from spatial import G
from field import vertical
import argparse,concurrent.futures as cf,traceback,msvcrt,threading
slot_lock=threading.Lock()
slot_for_worker={}
LEGACY=os.environ.get('SP3D_LEGACY','0')=='1'
NROOT=S/('beam' if LEGACY else 'beam_mode')
CONFIGS={
    'C':dict(dx=.35,dz=1.,pad=24.5),
    'M':dict(dx=.25,dz=1.,pad=24),
    'F':dict(dx=.25,dz=.5,pad=24),
    'U':dict(dx=.2,dz=.5,pad=26),
    'wide':dict(dx=.25,dz=1.,pad=30),
    'tbc':dict(dx=.25,dz=1.,pad=24,bc='BC_TBC'),
    'ports':dict(dx=.25,dz=1.,pad=24,lead=300),
    'shift':dict(dx=.25,dz=1.,pad=24,shift=.125),
}
def job(name,seq,tier,*,ref=False,options=None,output='compact',threads=1,kind='sample',args=(),suffix=''):
    opts={**(CONFIGS[tier] if tier in CONFIGS else {}),**(options or {})}
    design=make(seq,**opts,ref=ref)
    if not LEGACY:design=exact_source(design)
    if output=='compact':
        design=design.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
    opts['length_um']=sum(v[0] for v in seq)+2*opts.get('lead',100)
    inp=[f'monitor_step_size={opts["dz"]}',*args]
    expected=['out.mon','out.fld']
    if opts.get('vector')==1:
        expected=['out.mon',*(['out_ex.fld','out_hy.fld'] if opts.get('pol')==0 else ['out_ey.fld','out_hx.fld'])]
    if kind=='slice':expected=['out.ipf']
    return dict(name=name,tier=tier,kind=kind,ref=ref,sequence=seq,settings=opts,design=design.decode('ascii'),output=output,args=inp,threads=threads,expected=expected,suffix=suffix)
def reference(tier,L=76000,**extras):
    return job('A',[[L,0,0]],tier,ref=True,kind='reference',**extras)
def plans():
    db=jread(G/'centerlines.json')
    pairs=cread(G/'matched_endpoints.csv')
    occ=cread(G/'occurrences.csv')
    h741=next(r['id'] for r in occ if r['board']=='Z1778' and r['route_id']=='741')
    ids=[x['id'] for x in occ if x['board']=='Z1778']
    paired=[q for i in [637,897,139,643,793,873,629,650,973,697,701] for r in pairs if int(r['route_id'])==i for q in (r['new_id'],r['control_id'])]
    order=list(dict.fromkeys([paired[0],h741,paired[1]]+paired[:4]+ids+paired+[x['id'] for x in occ if x['board']=='Z2177']+list(db)))
    def device(h,tier='M',**kw):
        return job(h,db[h]['sequence'],tier,**kw)
    def panel(tier):
        return [reference(tier),*[device(h,tier) for h in order]]
    return dict(first=[reference('M'),*[device(h) for h in order[:5]]],all=panel('M'),fine=panel('F'),coarse=panel('C'),
                anchor=[job('V50',vertical(50),'M'),job('V450',vertical(450),'M'),job('P90',[[15000*math.pi/2,1/15000,0]],'M')],
                controls=[j for t in ('wide','tbc','ports','shift','U') for j in [reference(t,36000),device(h741,t),device(paired[0],t)]])
def jobcode(a):
    ident=dict(design_sha256=sha(a['design'].encode()),solver_sha256=sha(EXE),args=a['args'],threads=a['threads'],
               basis=[sha(BASIS/i) for i in BFILES])
    return uid(ident)
def folder(a):return NROOT/a['name']/a['tier']/jobcode(a)[:16]
def complete(a):
    path=folder(a)
    if not (path/'success.json').exists():return
    success=jread(path/'success.json')
    assert success['key']==jobcode(a)
    d=path/success['attempt']
    r=jread(d/'execution.json')
    assert (r['success'] or verified_vector(d,a,r)) and r['design_sha256']==sha(a['design'].encode())
    assert all(sha(d/f)==r['outputs'][f] for f in a['expected']+['design.ind'])
    return d
def verified_vector(d,a,r):
    # The initial scalar file gate incorrectly asked the semi-vector engine
    # for out.fld. Preserve the failed gate and independently re-read both
    # actual field components and monitor before accepting a payload.
    if a['settings'].get('vector')!=1 or r['rc']!=0 or r['missing']!=['out.fld'] or r['errors']:return False
    from postbeam import read_field
    if not all(f in r['outputs'] and sha(d/f)==r['outputs'][f] for f in a['expected']):return False
    mon=np.loadtxt(d/'out.mon',skiprows=5)
    if mon.shape[1]!=8 or not np.isfinite(mon).all() or np.min(mon[:,1:5])<0:return False
    if abs(mon[-1,0]-a['settings']['length_um'])>a['settings']['dz']+.01:return False
    for f in a['expected'][1:]:
        x,y,w,z=read_field(d/f)
        if not np.isfinite(w).all() or np.max(abs(w))==0 or abs(z-mon[-1,0])>.12:return False
    return True
def recover_vector(a):
    if a['settings'].get('vector')!=1:return False
    root=folder(a)
    for p in sorted(root.glob('attempt-*/execution.json')):
        r=jread(p)
        if verified_vector(p.parent,a,r):
            jwrite(root/'requalification.json',dict(reason='semi_vector_component_files',new_expected=a['expected'],original_gate=r['missing'],attempt=p.parent.name))
            jwrite(root/'success.json',dict(key=jobcode(a),attempt=p.parent.name,requalified=True))
            return True
    return False
def execute(a):
    if complete(a):return 'cache'
    if recover_vector(a):return 'cache'
    key=jobcode(a)
    d=folder(a);d.mkdir(parents=True,exist_ok=True)
    jwrite(d/'input.json',a)
    p=d/f'attempt-{time.time_ns()}'
    with slot_lock:
        slot=slot_for_worker.setdefault(threading.get_ident(),len(slot_for_worker))
    cpus=psutil.Process().cpu_affinity()
    limit=[cpus[(2+2*slot)%len(cpus)],cpus[(4+2*slot)%len(cpus)]] if len(cpus)>=16 else None
    m=launch(p,a['design'].encode('ascii'),a['args'],timeout=21600,threads=a['threads'],expected=a['expected'],
             data={k:v for k,v in a.items() if k!='design'},affinity=limit)
    if m['success'] and a['kind']!='slice':
        try:
            f=np.loadtxt(p/'out.mon',skiprows=5)
            err=abs(f[-1,0]-a['settings']['length_um'])
            if not (f.shape[1]==8 and np.all(np.isfinite(f)) and np.min(f[:,1:5])>=0 and err<1.11*a['settings']['dz']+.01):
                raise ValueError((f.shape,f[-1].tolist(),err))
            if not LEGACY and f[0,1]<.9999:raise ValueError(('unexpected launch',f[0].tolist()))
            jwrite(p/'ports.json',dict(first=f[0],last=f[-1],length_error_um=err,rows=len(f)))
        except Exception as e:
            jwrite(p/'reject.json',dict(error=str(e)))
            return 'port_error'
    if m['success']:jwrite(d/'success.json',dict(key=key,attempt=p.name))
    return 'success' if m['success'] else 'failed'
def run(plan,label,workers):
    q=S/'queues'/label
    q.mkdir(parents=True,exist_ok=True)
    jwrite(q/'plan.json',plan)
    pending=[a for a in plan if not complete(a)]
    pool=cf.ThreadPoolExecutor(max_workers=workers)
    active={}; failures=[]; done=len(plan)-len(pending)
    cap=1;t0=time.monotonic();psutil.cpu_percent()
    lastinc=t0
    with (q/'resource.csv').open('a',newline='') as f,(q/'journal.jsonl').open('a') as log:
        while True:
            now=time.monotonic()
            cpu=psutil.cpu_percent()
            mem=psutil.virtual_memory().available/2**30; disk=shutil.disk_usage(S).free/2**30
            if hasattr(psutil.process_iter,'cache_clear'):psutil.process_iter.cache_clear()
            procs=[p for p in psutil.process_iter(['name']) if p.info['name'].lower() in ('bsimw32.exe','femsim.exe','fullwave.exe')]
            read_limit=(q/'limit.txt')
            limit=int(read_limit.read_text(encoding='utf-8-sig')) if read_limit.exists() else workers
            if (now-lastinc)>35 and cpu<85 and mem>1.55 and len(failures)<3:
                cap=min(cap+1,workers)
                lastinc=now
            if cpu>91 or mem<1.22:cap=max(1,cap-1)
            if (q/'stop').exists() or len(failures)>2:pending.clear()
            cap1=min(limit,cap) if mem>1.35 and disk>18 and not (q/'pause').exists() else 0
            # Count every process already launched on this pass. Other
            # queues share RAM, so admit at most two new jobs per poll.
            global_limit=min(16,workers+1)
            burst=min(2,max(0,global_limit-len(procs)),max(0,int((mem-1.28)/.095))) if cpu<90 else 0
            while pending and len(active)<cap1 and burst>0:
                burst-=1
                a=pending.pop(0)
                active[pool.submit(execute,a)]=a
                print(utc(),'launch',a['name'],a['tier'],flush=True)
            def checkpoint():
                jwrite(q/'checkpoint.json',dict(utc=utc(),total=len(plan),completed=done,failed=failures,pending=len(pending),
                   active=[dict(name=a['name'],tier=a['tier']) for a in active.values()],elapsed_s=round(time.monotonic()-t0,2),pid=os.getpid()))
            checkpoint()
            csv.writer(f).writerow([utc(),cpu,round(mem,3),round(disk,3),len(procs),cap1,done,len(pending),len(failures)])
            f.flush()
            if not active:
                if not pending:break
                time.sleep(8);continue
            for fut in cf.wait(active,timeout=8,return_when=cf.FIRST_COMPLETED)[0]:
                a=active.pop(fut)
                try:state=fut.result()
                except Exception:
                    (q/f'exception-{time.time_ns()}.txt').write_text(traceback.format_exc(),encoding='utf-8')
                    state='exception'
                row=[utc(),a['name'],a['tier'],state]
                print(*row,flush=True)
                if state in ['success','cache']:done+=1
                else:
                    failures.append(row);cap=1
                log.write(json.dumps(row)+'\n');log.flush()
    pool.shutdown()
if __name__=='__main__':
    pa=argparse.ArgumentParser()
    pa.add_argument('name');pa.add_argument('--workers',type=int,default=2)
    opts=pa.parse_args()
    with (S/'native.lock').open('a+b') as fp:
        if not fp.tell():fp.write(b'X');fp.flush()
        fp.seek(0);msvcrt.locking(fp.fileno(),msvcrt.LK_NBLCK,1)
        run(plans()[opts.name],os.environ.get('SP3D_QUEUE','native_'+opts.name),opts.workers)
