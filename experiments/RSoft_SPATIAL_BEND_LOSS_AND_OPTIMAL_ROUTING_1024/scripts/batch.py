"""Checkpointed CPU work queue for the independent beam propagation method."""
import os
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
from common import *
import psutil,queue,argparse,traceback,uuid
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
from field import *
from spatial import G
FOLDER=S/'field'
def init():
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
def task(name,tier,seq,trace=False,cfg=None):
    opts=asdict(cfg or LEVELS[tier])
    return dict(id=name,tier=tier,sequence=seq,options=opts,trace=bool(trace))
def identity(job):
    return uid(dict(seq=job['sequence'],opt=job['options'],engine=sha(Path(__file__).with_name('field.py'))))
def location(job):return FOLDER/job['id']/job['tier']
def valid(job):
    p=location(job)
    jf=p/'result.json'
    if not jf.exists():return False
    r=jread(jf)
    assert r['key']==identity(job),str(p)
    return not job['trace'] or (p/'trace.npz').is_file() and sha(p/'trace.npz')==r.get('trace_sha256')
def run(job):
    t0=time.monotonic()
    key=identity(job); start=utc()
    p=location(job)
    p.mkdir(parents=True,exist_ok=True)
    assert not valid(job)
    jwrite(p/'input.json',dict(**job,start_utc=start,pid=os.getpid(),key=key))
    try:
        r,tr=run_pair(job['sequence'],Config(**job['options']),job['trace'])
        if tr:
            np.savez_compressed(p/'trace.npz',**tr)
            r['trace_sha256']=sha(p/'trace.npz')
        r.update(job=job,key=key,start_utc=start,finish_utc=utc(),elapsed_s=round(time.monotonic()-t0,3),
                 rss_bytes=psutil.Process().memory_info().rss)
        jwrite(p/'result.json',r)
        return [job['id'],job['tier'],'complete',r['elapsed_s'],r['fund_db'],r['guided_db']]
    except Exception:
        (p/f'failure{time.time_ns()}.txt').write_text(traceback.format_exc(),encoding='utf-8')
        raise

def dispatch(jobs,label,limit):
    event=S/'queues'/label
    event.mkdir(parents=True,exist_ok=True)
    assert len({(j['id'],j['tier']) for j in jobs})==len(jobs)
    jwrite(event/'plan.json',jobs)
    todo=[j for j in jobs if not valid(j)]
    done=len(jobs)-len(todo)
    active={}; fails=[]
    peak=0; cap=2; last=0
    t0=time.monotonic()
    psutil.cpu_percent()
    print(utc(),label,len(jobs),'cached',done,flush=True)
    with ProcessPoolExecutor(max_workers=limit,initializer=init) as pool,(event/'resource.csv').open('a',encoding='utf-8',newline='') as f,(event/'journal.jsonl').open('a',encoding='utf-8') as log:
        while todo or active:
            now=time.monotonic()
            vm=psutil.virtual_memory(); free=vm.available/2**30
            cpu=psutil.cpu_percent()
            disk=shutil.disk_usage(S).free/2**30
            if now-last>8:
                if free<1.3 or cpu>91:cap=max(1,cap-1)
                elif free>=1.65 and cpu<82:cap=min(limit,cap+1)
                last=now
            if (event/'limit.txt').exists():cap=min(cap,int((event/'limit.txt').read_text(encoding='utf-8-sig').strip()))
            if (event/'pause').exists() or free<1.12 or disk<10:cap=0
            if (event/'stop').exists():todo.clear()
            while todo and len(active)<cap:
                j=todo.pop(0)
                w=pool.submit(run,j)
                active[w]=j
            peak=max(peak,len(active))
            nw=sum(1 for p in psutil.process_iter(['name']) if p.info['name'].lower() in {'bsimw32.exe','femsim.exe','fullwave.exe'})
            csv.writer(f).writerow([utc(),cpu,round(free,3),round(disk,3),len(active),cap,nw,done,len(todo),len(fails)])
            f.flush()
            def check():
                jwrite(event/'checkpoint.json',dict(utc=utc(),elapsed_s=round(time.monotonic()-t0,1),pid=os.getpid(),total=len(jobs),completed=done,
                    pending=len(todo),failed=fails,active=[(j['id'],j['tier']) for j in active.values()],peak=peak))
            check()
            if not active:
                if todo:time.sleep(5)
                continue
            for future in wait(active,timeout=4,return_when=FIRST_COMPLETED)[0]:
                job=active.pop(future)
                try:
                    result=future.result(); done+=1
                except Exception as e:
                    result=[job['id'],job['tier'],'failed',str(e)]
                    fails.append(result)
                    if len(fails)>=3:raise
                log.write(json.dumps([utc(),*result])+'\n')
                log.flush()
                if done%12==0 or done<=4 or result[2]!='complete':print(utc(),done,'/',len(jobs),result,flush=True)
            check()
    print(utc(),label,'finished',done,len(fails),flush=True)
def primary():
    db=jread(G/'centerlines.json'); occ=cread(G/'occurrences.csv'); pairs=cread(G/'matched_endpoints.csv')
    first=[next(x['id'] for x in occ if x['board']=='Z1778' and x['route_id']=='741')]
    ordered=list(dict.fromkeys(first+[x[q] for rid in ['637','793','139','643'] for x in pairs if x['route_id']==rid for q in ['new_id','control_id']]+
                         [x[q] for x in pairs for q in ['new_id','control_id']]+[x['id'] for x in occ if x['board']=='Z1778']+list(db)))
    core=set(ordered[:9]); must=set(ordered[:34])|{r['id'] for r in occ if r['board'] in ['Z1778','Z2177']}
    jobs=[]
    for tier in ['C','M']:
        jobs.extend(task(h,tier,db[h]['sequence'],trace=(tier=='M' and h in must)) for h in ordered if h in must)
    for h in [50,100,150,200,250,300,350,400,450,700]:
        jobs.extend(task(f'V{h}',t,vertical(h),trace=(t=='F')) for t in ['M','F'])
    for a in [2,5,15,45,90]:
        jobs.extend(task(f'P{a}',t,[[15000*math.radians(a),1./15000.,0]],trace=(t=='F')) for t in ['M','F'])
    jobs.extend(task(h,'F',db[h]['sequence'],True) for h in ordered if h in must)
    for tier in ['C','M','F']:
        jobs.extend(task(h,tier,db[h]['sequence'],tier=='F') for h in ordered if h not in must)
    for tier in ['dx','ds','box','cap','lead','nref','linear','U']:
        jobs.extend(task(h,tier,db[h]['sequence'],tier=='U') for h in ordered if h in core)
    return jobs
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=9)
    a=parser.parse_args()
    dispatch(primary(),'primary',a.workers)
