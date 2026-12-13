"""Common, non-interpolated straight-reference runs for single planar arcs.

Only single-arc references share a trajectory across radii. For a given
physics and grid, all the complete nominal steps are identical. Evolve from
the last such step by the exact fractional remainder, then use the transpose
of the output lead. Multi-arc controls retain *every* internal fractional step.
The older one-straight-per-radius outputs remain independently replayable.
"""
from common import *
import planar as bp, planar_stress as fab
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from functools import lru_cache
import argparse,traceback,psutil
from collections import defaultdict
from dataclasses import asdict
CACHE=S/'common_ref'
LEVELS=['M','F',*fab.STRESS]
NOM=['M','F']
SOURCE={f:sha(Path(__file__).with_name(f)) for f in ('field.py','planar.py','planar_stress.py','process_stress.py')}
def nominal(label):
    return label in NOM
def cfg(label):
    return bp.LEVELS[label] if nominal(label) else fab.replace(bp.LEVELS['M'],**fab.SKETCH.get(label,{}))
def ends(label):
    result={}
    a=fab.AFFINE.get(label,(1.,1.))[0]
    for k,(seq,r) in bp.inputs().items():
        if len(seq)==1 and (nominal(label) or r['LIB']):result[k]=seq[0][0]*a*1000.
    return result

def key(label,items):
    return uid(['straight-1',SOURCE,label,asdict(cfg(label)),items])
def outfile(label):return CACHE/(label+'.json')
@lru_cache(maxsize=1)
def load(label):
    r=jread(outfile(label))
    v=ends(label)
    assert r['key']==key(label,v) and r['ends']==v and set(r['ref'])==set(v)
    assert np.all(np.isfinite(list(r['ref'].values())))
    return r

def make(label):
    p=outfile(label)
    if p.exists():return load(label)['elapsed_s']
    t=time.monotonic()
    e=bp.Even(cfg(label));v=ends(label)
    x=e.series(0.,[(L,k) for k,L in v.items()])
    assert x.keys()==v.keys()
    # Single-version independent calculations with the original per-device code.
    # Choose by length and include both integer and fractional steps if present.
    tests=[]
    order=sorted(v,key=v.get)
    which={order[0],order[len(order)//3],min(order,key=lambda k:abs(v[k]-2000.))}
    for k in sorted(which):
        u=e.group([[v[k]/1000.,0.]],True)
        delta=float(np.max(np.abs(np.subtract(x[k],u))))
        tests.append(dict(tier=label,id=k,um=v[k],original=u,shared=x[k],max_diff=delta))
        assert delta<1.e-9
    d=dict(key=key(label,v),tier=label,cfg=asdict(e.cfg),tests=tests,ends=v,ref=x,
           elapsed_s=round(time.monotonic()-t,3),utc=utc(),source=SOURCE)
    jwrite(p,d,None)
    return d['elapsed_s']
def path(typ,j):return bp.outname(j) if typ=='planar' else fab.place(j)
def saved(typ,j):
    p=path(typ,j)
    if not p.exists():return False
    v=jread(p)
    assert v['key']==(uid(j) if typ=='planar' else fab.code(j))
    return True
def calc(typ,j):
    p=path(typ,j)
    if saved(typ,j):return 0.
    t=time.monotonic()
    if typ=='planar':
        pr,label,kind,tag,item=j
        if kind=='arc' or (kind=='block' and len(item)>1):return bp.compute(j)
        d=load(label);v=d['ref']
        if kind=='ref':
            assert all(d['ends'][i]==L for L,i in item[1])
            val={i:v[i] for L,i in item[1]}
        else:
            assert kind=='block' and len(item)==1 and item[0][0]*1000.==d['ends'][tag]
            val=[bp.engine(label).group(item),v[tag]]
        out=dict(tier=label,kind=kind,key=uid(j),tag=tag,results=val)
    else:
        assert typ=='fab_B'
        if j['kind']=='group':return fab.compute(j)
        label=j['scenario'];d=load(label)
        a=fab.AFFINE.get(label,(1.,1.))[0]
        targets=[(x*a*1000.,i) for x,i in j['ends']]
        assert all(d['ends'][i]==L for L,i in targets)
        arc=fab.engine(label).series(j['k']*.001/a,targets)
        out=dict(key=fab.code(j),task=j,arc=arc,ref={i:d['ref'][i] for L,i in targets})
    out.update(utc=utc(),elapsed_s=round(time.monotonic()-t,3),straight_run=d['key'])
    assert not p.exists()
    jwrite(p,out,None)
    return out['elapsed_s']
def checks(final=False):
    matched=defaultdict(list)
    summary=[];tests=[]
    for label in LEVELS:
        if not outfile(label).exists():
            if final:raise FileNotFoundError(outfile(label))
            continue
        d=load(label)
        tests+=d['tests']
        matched[label]=[dict(level=label,group_id=k,length_um=d['ends'][k],original_power=None,shared_power=v,legacy=False) for k,v in d['ref'].items()]
        summary.append(dict(tier=label,n=len(d['ref']),max_length_um=max(d['ends'].values()),elapsed_s=d['elapsed_s'],
                            run_identity=d['key'],file_sha256=sha(outfile(label))))
    index={(row['level'],row['group_id']):row for entries in matched.values() for row in entries}
    for typ,plans in [('planar',bp.jobs(NOM)),('fab_B',fab.plan())]:
        for j in plans:
            p=path(typ,j)
            if not p.exists():
                if final:raise FileNotFoundError(p)
                continue
            if typ=='planar':
                _,label,kind,k,item=j
                if kind=='arc' or (kind=='block' and len(item)>1):continue
                r=jread(p)
                ref=r['results'] if kind=='ref' else {k:r['results'][1]}
            else:
                if j['kind']=='group':continue
                label=j['scenario'];r=jread(p);ref=r['ref']
            if label not in matched:continue
            for i,u in ref.items():
                row=index[label,i]
                assert row['original_power'] is None
                row['original_power']=u
                row['legacy']='straight_run' not in r
                err=float(np.max(np.abs(np.subtract(u,row['shared_power']))))
                assert err<1.e-9
                row['max_diff']=err
    for r in summary:
        q=[x for x in matched[r['tier']] if x['original_power'] is not None]
        if final:assert len(q)==r['n']
        old=[x['max_diff'] for x in q if x['legacy']]
        r.update(delivered=len(q),old_count=len(old),shared_count=len(q)-len(old),old_max_diff=max(old) if old else None)
        print(r['tier'],r['delivered'],len(old),r['old_max_diff'],flush=True)
    cv=ROOT/'05_numerical_convergence'
    if tests:cwrite(cv/'prefix_endpoints.csv',tests)
    if summary:cwrite(cv/'prefix_audit.csv',summary)


def run(typ,workers):
    q=S/'queues'/typ;q.mkdir(exist_ok=True,parents=True)
    p=q/'plan.json'
    jobs=LEVELS if typ=='common_ref' else bp.jobs(NOM) if typ=='planar' else list(fab.plan())
    if p.exists():assert uid(jread(p))==uid(jobs)
    else:jwrite(p,jobs,None)
    if typ=='common_ref':
        todo=[a for a in jobs if not outfile(a).exists()]
        for a in jobs:
            if outfile(a).exists():load(a)
    else:
        for a in NOM if typ=='planar' else fab.STRESS:load(a)
        todo=[j for j in jobs if not saved(typ,j)]
        # Materialize the already sampled references before launching more FFT work.
        if typ=='planar':todo.sort(key=lambda j:(j[2]!='ref',j[0],j[1]!='M'))
    total=len(jobs);done=total-len(todo)
    print(utc(),typ,done,total,'cached',flush=True)
    t0=0.;cap=1;active={};psutil.cpu_percent()
    log=(q/'resume.jsonl').open('a')
    with ProcessPoolExecutor(max_workers=workers,initializer=bp.init) as pool,(q/'resource.csv').open('a',newline='') as f:
        while todo or active:
            cpu=psutil.cpu_percent();mem=psutil.virtual_memory().available/2**30;disk=shutil.disk_usage(S).free/2**30
            if time.monotonic()-t0>16:
                if mem<1.42 or cpu>90:cap=max(1,cap-1)
                if mem>1.66 and cpu<84:cap=min(cap+1,workers)
                t0=time.monotonic()
            limit=int((q/'limit.txt').read_text(encoding='utf-8-sig')) if (q/'limit.txt').exists() else workers
            cur=min(cap,limit)
            if (q/'pause').exists() or mem<1.18 or disk<14:cur=0
            if (q/'stop').exists():todo.clear()
            while todo and len(active)<cur:
                j=todo.pop(0)
                fu=pool.submit(make,j) if typ=='common_ref' else pool.submit(calc,typ,j)
                active[fu]=j
            def desc(j):return j if typ=='common_ref' else j[1:4] if typ=='planar' else fab.place(j).stem
            def cp():
                jwrite(q/'checkpoint.json',dict(utc=utc(),completed=done,total=total,active=[desc(k) for k in active.values()],
                       pid=os.getpid(),pending=len(todo),failed=[],driver='shared_straight'))
            cp()
            fields=[len(active),cur] if typ=='fab_B' else [cur,len(active)]
            csv.writer(f).writerow([utc(),cpu,mem,disk,*fields,done,len(todo)]);f.flush()
            if not active:
                if todo:time.sleep(6.)
                continue
            for w in wait(active,timeout=5,return_when=FIRST_COMPLETED)[0]:
                j=active.pop(w)
                try:elapsed=w.result()
                except Exception:
                    issue=dict(when=utc(),task=j,detail=traceback.format_exc())
                    jwrite(q/('failure_'+str(time.time_ns())+'.json'),issue)
                    raise
                done+=1
                log.write(json.dumps([utc(),desc(j),elapsed])+'\n');log.flush()
                if done%50==0 or done==total or typ=='common_ref':
                    print(utc(),typ,done,total,desc(j),elapsed,flush=True)
            cp()
    log.close()
    if done==total and typ=='planar':
        data=bp.collect(NOM)
        assert len(data)==26828
        cwrite(ROOT/'03_real_geometry_simulations/planar_blocks.csv',data)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('label',choices=['planar','fab_B','common_ref','checks'])
    p.add_argument('--workers',type=int,default=4);p.add_argument('--final',action='store_true')
    a=p.parse_args()
    if a.label=='checks':checks(a.final)
    else:run(a.label,a.workers)

