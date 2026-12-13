"""Apply the separately locked variable-reference-k emulator to the full catalogue.
No selection, labels, or fitted spatial response information used in propagation.
"""
from dynamic_comparator import *
from calibrated_paths import schedule,FRONT,HIST,TAGS,TIERS,DB,compressed,load
from modal_proxy import jobs,G
import traceback,gzip
H=S/'modal_proxy'/'variable_reference'
QUEUE=S/'queues'/'variable_reference'
SC=['fund','guided']
COLUMNS=['seq_key',*[t+'_'+s+'_db' for t in TIERS for s in SC]]
def expand(entries):
    cols=['seq_key',*[t+'_'+s+'_db' for t in TIERS for s in SC]]
    return [entries[x] for x in cols]
def all_jobs():
    meta,seq=schedule()
    assert len(seq)==14782
    parts=jobs()
    parts.update({j:q['sequence'] for j,q in jread(G/'centerlines.json').items() if q['kind']=='traditional'})
    ids={k:uid(v) for k,v in parts.items()}
    for k,v in parts.items():assert seq.setdefault(ids[k],v)==v
    return meta,seq,ids
def check(done,total,job,starting=False):
    while True:
        cpu=psutil.cpu_percent(.35)
        mem=psutil.virtual_memory().available/2**30
        disk=shutil.disk_usage(S).free/2**30
        with (QUEUE/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,disk,done,total,job])
        if (QUEUE/'stop').exists():raise InterruptedError
        if cpu<(83 if starting else 92) and mem>(2.04 if starting else 1.31) and disk>20 and not (QUEUE/'pause').exists():break
        time.sleep(17)
def calc():
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    for q in (QUEUE,H):q.mkdir(exist_ok=True,parents=True)
    lock()
    check(0,0,'prepare',True)
    meta,seq,ids=all_jobs()
    c=calibrate(TIERS);s,fn=compiled(c,LEVEL)
    rows={}
    for r in cread(PRED):
        h=r['seq_key'];assert h in seq
        v=rows.setdefault(h,dict(seq_key=h))
        for k in SC:v[r['tier']+'_'+k+'_db']=float(r[k+'_db'])
    assert len(rows)==17
    remaining=[h for h in seq if h not in rows]
    token=uid([sha(__file__),jread(DECL),uid(meta),ids,remaining])
    jwrite(QUEUE/'plan.json',dict(lock=sha(DECL),identity=token,keys=list(seq),tiers=TIERS))
    tic=time.monotonic()
    for i in range(0,len(remaining),80):
        batch=remaining[i:i+80]
        p=H/(token[:12]+f'_{i//80:03d}.json')
        if not p.exists():
            stages=[]
            for h in batch:
                if time.monotonic()-tic>13.:
                    check(len(rows),len(seq),'propagate')
                    tic=time.monotonic()
                y=run(s,fn,c,seq[h])
                f=dict(seq_key=h)
                for t,m in y.items():
                    for sc in SC:
                        x=m[sc+'_db']
                        assert np.isfinite(x) and x>-.001
                        f[t+'_'+sc+'_db']=x
                    f[t+'_max_step_gain']=m['max_gain']
                stages.append(f)
            jwrite(p,dict(utc=utc(),token=token,results=stages),None)
        data=jread(p)
        assert data['token']==token and [r['seq_key'] for r in data['results']]==batch
        rows.update({q['seq_key']:q for q in data['results']})
        jwrite(QUEUE/'checkpoint.json',dict(utc=utc(),completed=len(rows),total=len(seq),active=[] if len(rows)==len(seq) else ['propagate'],failed=[]))
        if i%800==0 or len(rows)==len(seq):print(utc(),len(rows),len(seq),flush=True)
    assert set(rows)==set(seq)
    compressed(TARGET/'coherent_paths.csv.gz',COLUMNS,([rows[h][k] for k in COLUMNS] for h in sorted(rows)))
    cwrite(TARGET/'parts.csv',[dict(id=k,**rows[h]) for k,h in sorted(ids.items())])
    jwrite(TARGET/'model.json',dict(method=LEVEL,total=len(seq),parts=len(ids),identity=token,
             calibration=c,sha256=sha(TARGET/'coherent_paths.csv.gz'),control_sha256=sha(DECL)))
    return meta,rows
def retrieve():
    lock()
    p=TARGET/'coherent_paths.csv.gz'
    assert sha(p)==jread(TARGET/'model.json')['sha256']
    with gzip.open(p,'rt',encoding='utf-8-sig') as f:
        return {r['seq_key']:{k:float(r[k]) for k in COLUMNS[1:]} for r in csv.DictReader(f)}
def collect(meta,rows):
    cross={(r['board'],r['route_hash']):r for r in cread(DB/'frozen_crossings.csv')}
    with gzip.open(BASE/'path_predictions.csv.gz','rt',encoding='utf-8-sig') as f:
        prior={r['seq_key']:r for r in csv.DictReader(f)}
    assert len(prior)==14782
    stats=[]
    for tag,r in meta.items():
        if tag=='LIB':continue
        assert tag in TAGS and len(r)==1024
        for s in SC:
            stack={}
            for t in TIERS:
                key=t+'_'+s+'_db'
                def values(v):
                    return np.array([float(v[h][key])+.005*length+(0. if tag in FRONT else float(cross[tag,dig][s+'_db'])) for i,dig,h,length in r])
                x=values(rows);old=values(prior)
                stack[t]=x
                stats.append(dict(board=tag,tier=t,scope=s,mean_db=x.mean(),median_db=np.median(x),p95_db=np.quantile(x,.95),p99_db=np.quantile(x,.99),
                                 max_db=max(x),worst_route=int(np.argmax(x))+1,previous_mean_db=old.mean(),mean_abs_update_db=mean(abs(x-old)),
                                 max_abs_update_db=max(abs(x-old)),crossing_additive=tag in HIST,angle_charge_sha=sha(DB/'frozen_crossings.csv')))
            for a in stats[-3:]:
                dt=stack[a['tier']]-stack['U']
                a.update(mean_vs_U_db=mean(dt),rms_vs_U_db=np.sqrt(mean(dt*dt)),max_abs_vs_U_db=max(abs(dt)))
        if tag in ['Z1778','Z2177','variable_radius']:
            print(tag,[(v['tier'],round(v['mean_db'],6),round(v['max_db'],6)) for v in stats[-6:-3]])
    cwrite(TARGET/'boards.csv',stats)
if __name__=='__main__':
    if '--run' in sys.argv:collect(*calc())
    elif '--collect' in sys.argv:collect(schedule()[0],retrieve())
