"""Auditable memory-only corrections for queued numerical calculations with compatible completed siblings."""
from pathlib import Path
import hashlib,json,math,sqlite3,time,sys
HOME=Path(__file__).resolve().parent
ROOT=HOME.parent
DB=ROOT/'17_AUTOMATION/jobs.sqlite'
def json_read(path):return json.loads(path.read_text(encoding='utf-8-sig'))
def sha(b):return hashlib.sha256(b).hexdigest()
def save(path,obj):
    with path.open('x',encoding='utf8')as f:json.dump(obj,f,indent=2,ensure_ascii=False,allow_nan=False)
def digest(s):return sha(s.encode('utf8'))
def bucket(x):
    script=x['cmd'][2];args=x['cmd'][3:]
    if script=='../../crossfull_archive.py':return ('archive',args[1])
    if script=='../../node_history.py':return ('history',args[1])
    if script=='../../node_contacts_v2.py':return ('contacts',args[1])
    if script=='../../role_bridge.py'and len(args)==2:return ('replay',args[1])
    if script=='../../paired_basis.py':return ('basis',args[1])
    if script=='../../residual_diffraction.py':return ('free',args[1])
    if script in ('../../arc_pair.py','../../terminal_pair.py')and args[0]=='history':return ('prefix',args[-1])
    if script=='../../contact476.py'and args[0]in ('24','28','32'):return ('prefix',args[0])
    return None
def audit(commit):
    con=sqlite3.connect(DB.as_uri()+'?mode='+('rw'if commit else'ro'),uri=True,timeout=5.,isolation_level=None)
    entries=con.execute("select id,state,spec,priority,details from jobs where id like 'board_%' and lane='num' and state in ('COMPLETED','NOT_STARTED')").fetchall()
    plan={};actual={};pending=[];sources={};unchanged={}
    def evidence(p):
        if p not in sources:sources[p]=sha(p.read_bytes())
    evidence(Path(__file__))
    for name,state,text,priority,details in entries:
        if not name.startswith('board_'):continue
        x=json.loads(text);arg=x['cmd']
        if len(arg)<3 or arg[:2]!=['python','-B']or x['lane']!='num':continue
        lab=bucket(x)
        if not lab:continue
        assert x['cwd']=='11_BOARD_EVALUATION/jobs/'+name[6:]and x['id']==name
        kind,scale=lab;aux=HOME/'jobs'/name[6:];n=1
        if kind in ('archive','history','contacts','replay'):
            ck=HOME/'jobs'/('trace_'+arg[3]+'_'+scale)/'checks.json';evidence(ck)
            n=int(json_read(ck)['quadrature_stations'])
        elif kind in ('free','basis'):
            meta=HOME/'jobs'/('mix'+arg[3]+'_'+scale+'_src')/'meta.json';evidence(meta);z=json_read(meta);v=z['src_window']
            n=math.prod(1+round((v['boundary_max'+a]-v['boundary_min'+a])/z['x_um'])for a in ('','_y'))
        if state=='COMPLETED':
            j=json.loads(details);rss=j.get('max_rss_mib')
            if not rss:continue
            task=aux/'task.json';evidence(task);t=json_read(task)
            assert t['state']=='COMPLETED' and t['max_rss_mib']==rss and t['rc']==0
            actual.setdefault(lab,[]).append(dict(id=name,measured_peak_mib=rss,units=n))
        elif not (aux/'task.json').exists():
            pending.append((name,text,lab,n,priority))
    for name,raw,lab,n,priority in pending:
        kind,scale=lab;ref=lab;x=json.loads(raw)
        if kind in ('contacts','history','replay')and lab not in actual:
            if scale=='F'and (kind,'M')in actual:ref=(kind,'M')
            elif scale=='F'and kind=='replay'and(kind,'C')in actual:ref=(kind,'C')
        if ref not in actual:unchanged[name]='No completed comparable tier';continue
        trials=actual[ref];observed=max(y['measured_peak_mib']for y in trials);unit=max(y['units']for y in trials)
        # Constant working buffers plus incremental memory per true node. C/M peak differences justify >= 650/600 MiB per million.
        if kind in ('history','contacts','replay'):
            slope={'history':.00065,'contacts':.00060,'replay':.00064}[kind]
            by_mesh=[]
            for group,records in actual.items():
                if group[0]!=kind or 'CMF'.index(group[1])>'CMF'.index(scale):continue
                high=max(v['measured_peak_mib']for v in records);m=max(v['units']for v in records)
                by_mesh.append(high+slope*max(0,n-m))
            size=max(by_mesh)
            # A finer quadrature increases the station count, not the per-node array precision.
            method=f'Largest compatible measured peak at this or lower grid, plus {slope*1.e6:.0f} MiB per million excess nodes. h24 never receives less memory than the matching h28 control.'
        else:
            size=observed*max(1.,n/unit)
            method='Maximum observed at matching precision, scaled upward linearly if more units. Alignment and fixed buffers are retained.'
        proposed=math.ceil(size*1.30)
        if proposed>=x['ram']:unchanged[name]='Prior allowance retained';continue
        if proposed<130:proposed=130
        old=x['ram'];x['ram']=proposed;updated=json.dumps(x)
        diff=[k for k,v in json.loads(raw).items()if x[k]!=v];assert diff==['ram']
        assert old>proposed and proposed>=1.30*observed
        plan[name]=dict(kind=kind,tier=scale,reference_tier=ref[1],units=n,reference_max_units=unit,observed_max_mib=observed,
          method=method,estimated_mib=size,multiplier=1.30,ram_before=old,ram_after=proposed,
          old=raw,new=updated,old_sha256=digest(raw),new_sha256=digest(updated),priority=priority)
    sizes={}
    for r in plan.values():sizes.setdefault(r['kind']+'_'+r['tier'],[]).append(r['ram_after'])
    print({k:[len(v),min(v),max(v)]for k,v in sizes.items()},flush=True)
    if not commit or not plan:con.close();return
    run='ram_'+str(time.time_ns());p=HOME/'registry'/run;p.mkdir(exist_ok=False,parents=True)
    reason='Numerical jobs only. Update memory reservations from completed sibling peak RSS plus 30 percent and upward scaling for larger grids. Same IDs, physical inputs, priority, thread count, algorithms and output destinations. No running or completed rows changed.'
    save(p/'intent.json',dict(run=run,reason=reason,actual={k[0]+'_'+k[1]:v for k,v in actual.items()},
      unchanged=unchanged,evidence={x.relative_to(ROOT).as_posix():v for x,v in sources.items()},plan=plan))
    changed=[];busy=[];t=time.perf_counter()
    try:
        con.execute('BEGIN IMMEDIATE')
        for name,item in plan.items():
            state,lane,prior,pid,start,spec=con.execute('select state,lane,priority,pid,start,spec from jobs where id=?',(name,)).fetchone()
            if state!='NOT_STARTED':busy.append(name);continue
            assert lane=='num'and pid is None and start is None and prior==item['priority']and spec==item['old']
            result=con.execute("update jobs set spec=? where id=? and lane='num' and state='NOT_STARTED' and spec=? and pid is null and start is null",
                 (item['new'],name,item['old']))
            if result.rowcount!=1:raise RuntimeError(name)
            changed.append(name)
        con.commit()
    except BaseException:
        con.rollback();raise
    elapsed=time.perf_counter()-t
    for name in changed:assert digest(con.execute('select spec from jobs where id=?',(name,)).fetchone()[0])==plan[name]['new_sha256']
    con.close()
    save(p/'commit.json',dict(run=run,verified=len(changed),changed=changed,started_during_preparation=busy,
       transaction_seconds=elapsed,intent_sha256=sha((p/'intent.json').read_bytes())))
    print(run,len(changed),'committed',round(elapsed,5),flush=True)
if __name__=='__main__':audit(sys.argv[1:]==['--commit'])
