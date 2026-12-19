"""Authorized in-place adjustment only to not-started board_crossfull_* records. Keep both specs auditable."""
import json,sqlite3,hashlib,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
DB=ROOT.parent/'17_AUTOMATION/jobs.sqlite'
files=[ROOT/'all_core_first.queue.jsonl',ROOT/'all_core_remaining.queue.jsonl']
targets=[json.loads(z)for p in files for z in p.read_text(encoding='utf-8-sig').splitlines()if z.strip()]
def digest(v):return hashlib.sha256(v.encode('utf8')).hexdigest()
def save(p,v):
    with p.open('x',encoding='utf8')as f:json.dump(v,f,indent=2,ensure_ascii=False)
def apply():
    assert len(targets)==33 and len(set(p['id']for p in targets))==33
    plan={};old_jobs=[];run='nodes_'+str(time.time_ns());place=ROOT/'registry'/run;place.mkdir(parents=True,exist_ok=False)
    con=sqlite3.connect(DB.as_uri()+'?mode=rw',uri=True,timeout=5.,isolation_level=None)
    for q in targets:
        ident=q['id'];assert ident.startswith('board_crossfull_')
        state,spec,priority,lane=con.execute('select state,spec,priority,lane from jobs where id=?',(ident,)).fetchone()
        if state!='NOT_STARTED':
            old_jobs.append(ident);continue
        item=json.loads(spec)
        assert item==q and item['lane']==lane=='num'and item['group']=='board_true_core'
        assert item['cmd'][2]=='../../crossfull_production.py'and item['limit']==2
        assert item['cwd']=='11_BOARD_EVALUATION/jobs/'+ident[6:]
        assert not (ROOT.parent/item['cwd']/'task.json').exists()
        item['cmd'][2]='../../crossfull_archive.py';item['limit']=3;item['ram']=756;item['expects'].append('nodes.npy')
        updated=json.dumps(item)
        plan[ident]=dict(old=spec,old_sha256=digest(spec),new=updated,new_sha256=digest(updated),priority=priority)
    assert plan
    reason='Panel midpoints fail the full dynamic nodal replay in 12 of 32 O2 C chart tests. Preserve unweighted responses at every existing quadrature node. Same geometry, mesh, input, matching, attenuation, tapers, group, priority and working directory. Reserve 756 MiB and allow up to three slots.'
    path_hashes={f.name:hashlib.sha256(f.read_bytes()).hexdigest()for f in [*files,ROOT/'crossfull_production.py',ROOT/'crossfull_archive.py',ROOT/'jobs/panel_O2_C_28/controls.csv',Path(__file__)]}
    save(place/'intent.json',dict(id=run,reason=reason,sources=path_hashes,original_immutable=old_jobs,plan=plan))
    changed=[];busy=[];t=time.perf_counter()
    try:
        con.execute('begin immediate')
        for ident,j in plan.items():
            state,spec,pid,started=con.execute('select state,spec,pid,start from jobs where id=?',(ident,)).fetchone()
            if state!='NOT_STARTED':
                busy.append(ident);continue
            assert pid is None and started is None and spec==j['old']
            result=con.execute("update jobs set spec=? where id=? and state='NOT_STARTED' and spec=? and pid is null and start is null",(j['new'],ident,spec))
            if result.rowcount!=1:raise RuntimeError(ident)
            changed.append(ident)
        con.commit()
    except BaseException:
        con.rollback();raise
    elapsed=time.perf_counter()-t
    for ident in changed:
        saved=con.execute('select spec from jobs where id=?',(ident,)).fetchone()[0]
        assert digest(saved)==plan[ident]['new_sha256']
    con.close()
    record=dict(id=run,elapsed_seconds=elapsed,verified=len(changed),changed=changed,not_changed=old_jobs+busy,
        intent_sha256=hashlib.sha256((place/'intent.json').read_bytes()).hexdigest())
    save(place/'commit.json',record)
    print(run,len(changed),'changed',round(elapsed,5),'seconds, untouched',record['not_changed'])
if __name__=='__main__':apply()
