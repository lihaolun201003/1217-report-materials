"""Expand the frozen straight-beat comparator without observing route losses.
All paths use the continuous propagated state. No optimization in this module.
"""
from prospective import *
from sem_routes import TAGS,HIST,FRONT
from modal_proxy import Q as PROXY
from ledger import compressed
from recipes import DB
from collections import defaultdict
import traceback
Q=S/'queues'/'calibrated_paths'
D=S/'modal_proxy'/'routes'
def guard(job,done=0,total=0,starting=False):
    while True:
        cpu=psutil.cpu_percent(.37)
        mem=psutil.virtual_memory().available/2**30
        disk=shutil.disk_usage(S).free/2**30
        with (Q/'resource.csv').open('a',newline='') as g:csv.writer(g).writerow([utc(),cpu,mem,disk,done,total,job])
        if (Q/'stop').exists():raise InterruptedError
        if cpu<(84 if starting else 90) and mem>(1.94 if starting else 1.39) and disk>18 and not (Q/'pause').exists():break
        time.sleep(17)
def schedule():
    meta={};seqs={}
    for tag in ['LIB',*TAGS]:
        rows=load(tag)
        meta[tag]=[(r['id'],r['route_hash'],r['seq_key'],r['length_mm']) for r in rows]
        for e in rows:
            h=e['seq_key'];v=e['sequence']
            if h in seqs:assert seqs[h]==v
            else:seqs[h]=v
    return meta,seqs

def start():
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    Q.mkdir(exist_ok=True,parents=True);D.mkdir(exist_ok=True,parents=True)
    predict()
    guard('geometry',starting=True)
    meta,seqs=schedule()
    cal=calibrate(TIERS)
    control=jread(BASE/'declaration.json')
    token=uid([control,LEVEL,cal,'transfer_routes_v1',sha(__file__),uid(meta)])
    plan=list(seqs)
    jwrite(Q/'plan.json',dict(constraints=control,level=LEVEL,identity=token,seq_keys=plan))
    rows={}
    # Reuse the locked route predictions as exact controls.
    for r in cread(WORK):
        h=r['seq_key']
        k=rows.setdefault(h,dict(seq_key=h))
        assert h in seqs and abs(sum(q[0] for q in seqs[h])-float(r['length_um']))<1.e-5
        for c in ['fund_db','guided_db','window_db','ref_fund','step_gain']:k[r['tier']+'_'+c]=float(r[c])
    assert len(rows)==17
    plan=[q for q in plan if q not in rows]
    z,fn=compiled(cal,LEVEL)
    total=len(seqs);last=time.monotonic()
    for num,start in enumerate(range(0,len(plan),80)):
        batch=plan[start:start+80]
        path=D/f'{token[:12]}_{num:03d}.json'
        if path.is_file():
            info=jread(path)
            assert info['identity']==token and [x['seq_key'] for x in info['rows']]==batch
            rows.update({x['seq_key']:x for x in info['rows']})
            continue
        fresh=[]
        for h in batch:
            if time.monotonic()-last>15:
                guard('propagate',len(rows),total)
                last=time.monotonic()
            v=propagate(z,fn,seqs[h])
            u=dict(seq_key=h)
            for t,b in v.items():
                for c in ['fund_db','guided_db','window_db','ref_fund','step_gain']:u[t+'_'+c]=b[c]
            fresh.append(u);rows[h]=u
        jwrite(path,dict(identity=token,rows=fresh),None)
        jwrite(Q/'checkpoint.json',dict(utc=utc(),total=total,completed=len(rows),active=[] if len(rows)==total else ['propagate'],failed=[]))
        if num%10==0 or len(rows)==total:print(utc(),len(rows),total,flush=True)
    cols=list(next(iter(rows.values())))
    assert len(rows)==total and len(cols)==16
    out=BASE/'path_predictions.csv.gz'
    compressed(out,cols,([rows[h][c] for c in cols] for h in sorted(rows)))
    jwrite(BASE/'model.json',dict(identity=token,locked_prediction_sha=sha(WORK),predicted_path_count=total,model=control['model'],
        sha=sha(out),significance='continuous numerical comparator, NOT an observed result; use the isolated through charge at crossings'))
    return meta,rows
def summarize(meta,rows):
    cross={(r['board'],r['route_hash']):r for r in cread(DB/'frozen_crossings.csv')}
    stats=[]
    for tag,entries in meta.items():
        if tag=='LIB':continue
        assert tag in TAGS and len(entries)==1024
        for s in ['fund','guided']:
            for t in TIERS:
                vals=[]
                for i,dig,h,length in entries:
                    x=0. if tag in FRONT else float(cross[tag,dig][s+'_db'])
                    v=rows[h]
                    assert v[t+'_step_gain']<1.e-7 and v[t+'_ref_fund']>.997
                    vals.append(v[t+'_'+s+'_db']+x+length*.005)
                stats.append(dict(board=tag,tier=t,scope=s,channels=len(vals),mean_db=mean(vals),p95_db=np.quantile(vals,.95),
                          p99_db=np.quantile(vals,.99),max_db=max(vals),worst_id=int(np.argmax(vals))+1,
                          model=LEVEL,calibration='straight_only',crossing_additive=tag in HIST))
    cwrite(BASE/'boards.csv',stats)
if __name__=='__main__':
    try:summarize(*start())
    except Exception:
        jwrite(Q/('error_'+str(time.time_ns())+'.json'),dict(utc=utc(),error=traceback.format_exc()))
        raise

