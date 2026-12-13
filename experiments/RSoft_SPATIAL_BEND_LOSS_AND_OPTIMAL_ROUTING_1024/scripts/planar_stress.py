"""Manufacturing sensitivities of the complete planar groups used by the
finite option library. Shared prefixes preserve the exit and reference lead.
For vertical-only scaling the planar centreline is exactly invariant.
"""
from process_stress import *
from planar import Even,init
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
import psutil

STRESS=[s for s in TEST if not s.startswith('pitch')]
W=S/'fab_B'
def domain():
    rows=cread(G/'planar_domains.csv')
    return {r['group_id']:r for r in rows if int(r['LIB'] or 0)>0}
@lru_cache(maxsize=1)
def engine(scenario):
    return Even(replace(LEVELS['M'],**SKETCH.get(scenario,{})))
def plan():
    groups=defaultdict(list); by=domain()
    for k,r in by.items():
        seq=json.loads(r['sequence'])
        if len(seq)==1:groups[seq[0][1]].append((seq[0][0],k))
        else:groups[k].append((seq,k))
    for priority in [0,1]:
        for s in STRESS:
            tasks=[]
            for selector,seq in groups.items():
                is_benchmark=any(by[k]['Z1778'] or int(by[k]['LIB'])>=3 for _,k in seq)
                if is_benchmark!=(priority==0):continue
                if type(selector)==str:
                    desc=dict(kind='group',scenario=s,sequence=seq[0][0],id=selector)
                    length=sum(x[0] for x in seq[0][0])
                else:
                    desc=dict(kind='prefix',scenario=s,k=selector,ends=sorted(seq))
                    length=max(v[0] for v in seq)
                tasks.append((length,desc))
            for _,t in sorted(tasks,key=lambda a:-a[0]):yield t
def code(d):
    return uid([d,sha(Path(__file__).with_name('field.py')),sha(Path(__file__).with_name('planar.py')),'affine-M-1'])
def place(d):
    return W/d['scenario']/(code(d)[:20]+'.json')
def compute(j):
    t0=time.monotonic()
    op=j['scenario'];e=engine(op);xy=AFFINE.get(op,(1.,1.))[0]
    if j['kind']=='group':
        seq=[[L*xy,k/xy] for L,k in j['sequence']]
        a={j['id']:e.group(seq)};b={j['id']:e.group(seq,True)}
    else:
        seq=[(x*xy*1000.,k) for x,k in j['ends']]
        a=e.series(j['k']*.001/xy,seq);b=e.series(0.,seq)
    r=dict(key=code(j),utc=utc(),task=j,arc=a,ref=b,elapsed_s=round(time.monotonic()-t0,3))
    jwrite(place(j),r,None)
    return r['elapsed_s']
def run(workers):
    q=S/'queues'/'fab_B'
    q.mkdir(exist_ok=True,parents=True)
    alljobs=list(plan());total=len(alljobs)
    jwrite(q/'plan.json',alljobs,None)
    todo=[j for j in alljobs if not place(j).exists()]
    done=total-len(todo);print(utc(),'fab_B',total,'cached',done,flush=True)
    cap=1;active={};t0=0.;psutil.cpu_percent()
    with ProcessPoolExecutor(max_workers=workers,initializer=init) as pool,(q/'resource.csv').open('a',newline='') as f,(q/'journal.jsonl').open('a') as log:
        while todo or active:
            cpu=psutil.cpu_percent();mem=psutil.virtual_memory().available/2**30;disk=shutil.disk_usage(S).free/2**30
            if time.monotonic()-t0>20.:
                if mem<1.35 or cpu>90:cap=max(1,cap-1)
                if mem>1.7 and cpu<83:cap=min(workers,cap+1)
                t0=time.monotonic()
            limit=int((q/'limit.txt').read_text(encoding='utf-8-sig')) if (q/'limit.txt').exists() else workers
            cur=min(limit,cap)
            if (q/'pause').exists() or mem<1.12 or disk<12:cur=0
            if (q/'stop').exists():todo.clear()
            while todo and len(active)<cur:
                j=todo.pop(0);active[pool.submit(compute,j)]=j
            def write():
                jwrite(q/'checkpoint.json',dict(utc=utc(),pid=os.getpid(),completed=done,pending=len(todo),total=total,active=[place(j).stem for j in active.values()],failed=[]))
            write();csv.writer(f).writerow([utc(),cpu,mem,disk,len(active),cur,done,len(todo)]);f.flush()
            if not active:
                if todo:time.sleep(6.)
                continue
            for future in wait(active,timeout=6,return_when=FIRST_COMPLETED)[0]:
                job=active.pop(future);elapsed=future.result();done+=1
                log.write(json.dumps([utc(),place(job).stem,job['scenario'],elapsed])+'\n');log.flush()
                if done%100==0 or done<=4:print(utc(),done,total,job['scenario'],elapsed,flush=True)
            write()
def collect(strict=True):
    data={};by=domain()
    ref={r['group_id']:r for r in cread(ROOT/'03_real_geometry_simulations/planar_blocks.csv') if r['tier']=='M'}
    rows=[];visited=set()
    for j in plan():
        p=place(j)
        if not p.exists():
            if strict:raise FileNotFoundError(p)
            continue
        r=jread(p);assert r['key']==code(j)
        op=j['scenario'];factor=AFFINE.get(op,(1.,1.))[0]
        for k,x in r['arc'].items():
            if k not in ref:
                if strict:raise KeyError(k)
                continue
            assert (k,op) not in visited;visited.add((k,op))
            y=r['ref'][k];a,b=-10*np.log10(np.divide(x,y))
            assert np.isfinite([a,b]).all() and 0<min(x) and max(x)<=1.+1.e-7
            rows.append(dict(id=k,scenario=op,fund_db=a,guided_db=b,change_fund_db=a-float(ref[k]['fund_db']),
                   change_guided_db=b-float(ref[k]['guided_db']),length_mm=factor*float(by[k]['total_length_mm']),key=r['key']))
    if strict:assert len(rows)==len(by)*len(STRESS)
    path=S/'planar_response.csv'
    cwrite(path,rows)
    with (OUTDIR/'planar_response.csv.gz').open('wb') as f,gzip.GzipFile(fileobj=f,filename='',mode='wb',mtime=0) as z:
        z.write(path.read_bytes())
    print('computed responses',len(rows),len(by),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=0);p.add_argument('--collect',action='store_true')
    p.add_argument('--partial',action='store_true');a=p.parse_args()
    if a.workers:run(a.workers)
    if a.collect or a.workers:collect(not a.partial)
    else:
        print('plan',len(list(plan())),len(domain()),Counter(v['scenario'] for v in plan()))

