"""Non-reset propagation validation. This code does no route optimization.

Use complete centreline histories. Retain a co-transported square even after an
inclined part. On historical crossing boards this models the isolated paths
only; the separate through-crossing charge must be explicitly added later.
"""
import argparse,gzip,io,traceback
from sem_check import *
from recipes import G,BOARDS,HIST,derive,read_recipes,old_boards,routes,lib
from functools import lru_cache
from collections import defaultdict
FRONT=['Z1778','Z2177','Z2188','Z2015','Z2993','Z2170','Z8204']
TAGS=[*FRONT,*HIST]
def representation(tag):
    if tag=='parts':
        z=jread(G/'centerlines.json')
        return [dict(tag=tag,id=k,route_hash=k,kind=a['kind'],seq_key=uid(a['sequence']),length_mm=a['stats']['length_mm'],
                     sequence=a['sequence']) for k,a in z.items()]
    reg=list(read_recipes([tag]))
    assert len(reg)==(9427 if tag=='LIB' else 1024)
    if tag=='LIB':pool=[r for group in lib() for r,_ in group]
    elif tag in HIST:pool=old_boards()[tag]
    else:pool=routes(BOARDS[tag])
    out=[]
    assert len(pool)==len(reg)
    for d,r in zip(reg,pool):
        assert r['route_id']==d['route_id'] and uid(r)==d['route_hash']
        q=derive(r['parts']);seq=q['sequence']
        assert abs(q['stats']['length_mm']-d['length_mm'])<1.e-7
        out.append(dict(tag=tag,id=d['route_id'],variant=d['variant'],index=d['index'],route_hash=d['route_hash'],kind='complete_route',
                        seq_key=uid(seq),length_mm=d['length_mm'],sequence=seq,twist_deg=q['stats']['twist_to_board_deg']))
    return out

def recipe_sha(tag):
    return uid([sha(G/('route_recipes.csv.gz' if tag!='parts' else 'centerlines.json')),tag,
               sha(Path(__file__).with_name('spatial.py')),sha(Path(__file__).with_name('legacy.py')),'coherent-v1'])
def load(tag,refresh=False):
    p=CACHE/'geometry'/(tag+'.json')
    chk=recipe_sha(tag)
    if p.exists() and not refresh:
        x=jread(p);assert x['identity']==chk
        return x['entries']
    start=time.perf_counter()
    rows=representation(tag)
    jwrite(p,dict(identity=chk,entries=rows),None)
    print(utc(),'geometry',tag,len(rows),round(time.perf_counter()-start,2),flush=True)
    return rows

def route_plan(tags,pt=False):
    todo={};seen=Counter()
    sample=(
        {('Z1778',str(i)) for i in [1,637,741,117,593,897,1024]}|
        {(n,r['route_id']) for n in ['Z2177','Z2188'] for r in cread(G/'matched_endpoints.csv')})
    for tag in tags:
        entries=load(tag)
        if pt and tag=='parts':
            occ=cread(G/'occurrences.csv');pairs=cread(G/'matched_endpoints.csv')
            keep={a['id'] for a in occ if a['board'] in ['Z1778','Z2177']}|{a['control_id'] for a in pairs}
        for q in entries:
            if pt:
                if tag=='parts':
                    if q['id'] not in keep:continue
                elif (tag,str(q['id'])) not in sample:continue
            k=q['seq_key']
            if k in todo:assert todo[k]['sequence']==q['sequence']
            else:todo[k]=q
            seen[tag]+=1
    print(utc(),'sequences',len(todo),seen,flush=True)
    return list(todo.values())

def output(level,seq_key):
    return CACHE/'results'/level/(seq_key[:24]+'.json')
def cache_ok(p,seq_key,identity):
    if not p.exists():return False
    a=jread(p)
    assert a['seq_key']==seq_key
    return a['identity']==identity
def compress(name,entries):
    path=DEST/(name+'.csv.gz')
    with path.open('wb') as f,gzip.GzipFile(fileobj=f,filename='',mode='wb',mtime=0) as raw,io.TextIOWrapper(raw,encoding='utf-8',newline='') as g:
        cols=list(dict.fromkeys(k for r in entries for k in r))
        w=csv.DictWriter(g,cols,lineterminator='\n');w.writeheader();w.writerows(entries)
def collect(level,tags,strict=True):
    identity=encode(CONFIGS[level]);all_rows=[];out=[]
    for tag in tags:
        entries=load(tag);by=[]
        for q in entries:
            path=output(level,q['seq_key'])
            if not cache_ok(path,q['seq_key'],identity):
                if strict:raise FileNotFoundError(path)
                continue
            r=jread(path)
            assert abs(q['length_mm']*1000-r['result']['length_um'])<1.e-5
            by.append(dict(level=level,**{k:v for k,v in q.items() if k!='sequence'},
                      **{k:v for k,v in r['result'].items() if k not in ['trace','out','ref']},
                      solution_sha=sha(path),identity=identity))
        if not by:continue
        if strict or len(by)==len(entries):compress(level+'_'+tag,by)
        else:compress(level+'_'+tag+'_partial',by)
        for scope in ['fund','guided']:
            val=np.array([a[scope+'_db'] for a in by])
            tot=val+np.array([a['length_mm'] for a in by])*.005
            out.append(dict(tag=tag,level=level,scope=scope,n=len(by),eligible_full_board=bool(tag in FRONT and len(by)==1024),
                    crossing_omitted=bool(tag in HIST),isolated_mean_excess_db=val.mean(),isolated_mean_with_propagation_db=tot.mean(),
                    isolated_p95_with_propagation_db=np.quantile(tot,.95),isolated_max_with_propagation_db=tot.max(),
                    min_ref=min(a['ref_fund'] for a in by),max_gain=max(a['maximum_step_gain'] for a in by),
                    max_rounding_integral=max(a['rounding_integral_rad'] for a in by)))
        all_rows.extend(by)
    if out:cwrite(DEST/(level+('_summary.csv' if strict else '_controls.csv')),out)
    return all_rows

def run(level,tags,pt=False):
    v=CONFIGS[level];identity=encode(v)
    proof=jread(CACHE/'controls'/(level+'.json'))
    assert proof['identity']==identity and all(row['passed_reference'] for row in proof['records'])
    if level in ['s24w','s28w','h24w','h28w','h32w']:assert len(proof['symmetries'])>=7
    q=S/'queues'/('sem_'+level)
    q.mkdir(exist_ok=True,parents=True)
    todo=route_plan(tags,pt)
    plan=[t['seq_key'] for t in todo];total=len(plan)
    jwrite(q/'plan.json',dict(identity=identity,tags=tags,controls_only=pt,total=total,keys=plan))
    todo=[t for t in todo if not cache_ok(output(level,t['seq_key']),t['seq_key'],identity)]
    solver=Solver(v,cache=True,save_min=1)
    assert abs(solver.info['beat_um']-proof['guide']['beat_um'])<1.e-7
    t0=time.monotonic();done=total-len(todo);p0=done
    print(utc(),'start',level,'cached',done,'to solve',len(todo),flush=True)
    last=0.
    with (q/'resource.csv').open('a',newline='') as stream,(q/'journal.jsonl').open('a') as log:
        def cp():
            info=dict(utc=utc(),completed=done,total=total,active=[k] if done<total else [],pid=os.getpid(),
                   elapsed_s=round(time.monotonic()-t0,2),failed=[],operators=len(solver.events))
            jwrite(q/'checkpoint.json',info)
            csv.writer(stream).writerow([info['utc'],psutil.cpu_percent(),psutil.virtual_memory().available/2**30,
                     shutil.disk_usage(S).free/2**30,len(solver.events),done,total]);stream.flush()
        k=None;cp()
        for row in todo:
            k=row['seq_key'];seq=row['sequence']
            assert uid(seq)==k
            if time.monotonic()-last>8:
                cp();last=time.monotonic();guard()
            if (q/'stop').exists():raise InterruptedError
            while (q/'pause').exists():time.sleep(10)
            try:
                r=solver.run(seq,detail=(row['tag']=='parts' or pt))
                assert abs(r['length_um']-row['length_mm']*1000)<1e-5
                assert r['rounding_integral_rad']<1.e-9
                jwrite(output(level,k),dict(seq_key=k,identity=identity,level=level,utc=utc(),result=r),None)
                done+=1
                log.write(json.dumps([utc(),k,r['elapsed_s'],r['fund_db'],r['guided_db']])+'\n');log.flush()
                if done%125==0 or done-p0 in [1,5,20] or done==total:
                    print(utc(),level,done,'/',total,len(solver.events),'operations',round(time.monotonic()-t0,1),flush=True)
            except Exception:
                jwrite(q/('issue_'+str(time.time_ns())+'.json'),dict(seq_key=k,entry=row,when=utc(),error=traceback.format_exc()))
                raise
        cp()
    cwrite(q/('operators_'+str(time.time_ns())+'.csv'),solver.events)
    del solver
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('tags',nargs='*')
    parser.add_argument('--level',default='s24w')
    parser.add_argument('--controls',action='store_true')
    parser.add_argument('--geometry',action='store_true')
    parser.add_argument('--collect',action='store_true')
    parser.add_argument('--refresh',action='store_true')
    args=parser.parse_args()
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    tags=args.tags or (['parts',*FRONT[:3]] if args.controls else [*TAGS,'parts','LIB'])
    if args.geometry:
        for tag in tags:guard();load(tag,args.refresh)
    else:
        if not args.collect:run(args.level,tags,args.controls)
        collect(args.level,tags,not args.controls)

