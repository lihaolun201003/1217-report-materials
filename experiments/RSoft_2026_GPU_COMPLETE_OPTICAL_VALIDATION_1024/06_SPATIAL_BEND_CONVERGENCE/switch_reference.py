"""Archive the old numerical worker and authorize equivalent straight reductions.
Permitted only for untouched pending inputs after all five full FFT comparisons,
a successful benchmark and explicit cessation of new bnum launches.
"""
from pathlib import Path
from prepare_migration import P,R,V,sha
import sqlite3,json,time,sys,os,shutil
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import load,save,read,table,atomic
from datetime import datetime
orig_sha='563d070a1168acc8a0cf879cbe899349cfa0da35e0b7a78bc5d76846a3f67707'
v1=P/'quarter/revision_1';v2=P/'quarter/revision_2';pause=P/'pause_new_bnum.flag'
def inventory():
    db=sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').as_uri()+'?mode=ro',uri=True,timeout=10)
    data=list(db.execute("SELECT id,state,spec,start,end FROM jobs WHERE id GLOB 'bnum_*'"))
    db.close()
    return data
def preflight():
    summary=load(P/'quarter_status.json')
    assert summary['qualified_for_switch'] and summary['n']==summary['expected']==5
    assert summary['quarter_sha']==sha(P/'quarter_reference.py') and summary['benchmark']==sha(P/'quarter_validation.csv')
    validation=read(P/'quarter_validation.csv')
    assert len(validation)==5 and min(float(v['wall_speedup']) for v in validation)>1.
    assert all(v['passed']=='True' for v in validation)
    configs=[]
    for q in validation:
        f=R/q['evidence'];m=load(f.parent/'task.json');z=load(f);u=load(f.parent/'input.json')
        assert sha(f)==m['outputs']['checked.json'] and m['state']=='COMPLETED'
        assert z['validation'] and z['inputs']==sha(f.parent/'input.json')
        assert z['field_sha']==sha(V/'scripts/field.py') and z['source_sha']==summary['quarter_sha']
        assert all(v<=u['cmp'][k] for k,v in z['errors'].items())
        if u['job']['cfg'] not in configs:configs.append(u['job']['cfg'])
    return summary,configs
def prepare():
    summary,cfg=preflight()
    assert sha(P/'numeric_worker.py')==orig_sha
    assert not (v2/'release.json').exists()
    for p in (v1,v2):p.mkdir(exist_ok=True,parents=True)
    for source,dest in [(P/'numeric_worker.py',v1/'numeric_worker.py'),
          (P/'quarter_validation.csv',v2/'quarter_validation.csv'),(P/'quarter_status.json',v2/'quarter_status.json')]:
        if dest.exists():assert sha(dest)==sha(source)
        else:shutil.copyfile(source,dest)
    for path in (v1/'numeric_worker.py',P/'numeric_dispatcher.py',P/'numeric_worker_v2.py',P/'quarter_reference.py'):
        compile(path.read_text(encoding='utf8'),str(path),'exec')
    assert not pause.exists()
    pause.write_text(datetime.now().astimezone().isoformat()+' Wait for in-flight workers to exit before updating the controlled reference implementation.\n',encoding='utf8')
    print('drain',[(k,st) for k,st,_,_,_ in inventory() if st=='RUNNING'])
def switch():
    summary,configs=preflight()
    assert pause.exists() and 5.<time.time()-pause.stat().st_mtime<2100.
    assert sha(v1/'numeric_worker.py')==orig_sha==sha(P/'numeric_worker.py')
    jobs={};running=[]
    for k,state,s,start,end in inventory():
        if state=='RUNNING':running.append(k)
        if state!='NOT_STARTED' or start is not None or end is not None or not k.startswith('bnum_proc3d_'):continue
        spec=json.loads(s);d=R/spec['cwd']
        assert d.parent==P/'numeric' and k=='bnum_'+d.name
        if (d/'task.json').exists() or list(d.glob('out_*.json')):continue
        data=load(d/'input.json')
        if not all(x['family']=='process_3d' and x['cfg'] in configs and not x.get('trace') for x in data['items']):continue
        assert all(sha(V/'scripts'/file)==h for file,h in data['source'].items())
        jobs[d.name]=dict(id=k,original_command=spec['cmd'],input_sha=sha(d/'input.json'),keys=[z['key'] for z in data['items']])
    if running:print('deferred',running);return
    assert jobs and not (v2/'release.json').exists()
    assert sha(v2/'quarter_validation.csv')==summary['benchmark']
    assert not any(state=='RUNNING' for _,state,_,_,_ in inventory())
    plan=dict(time=datetime.now().astimezone().isoformat(),validation_sha=summary['benchmark'],quarter_sha=summary['quarter_sha'],
      v2_sha=sha(P/'numeric_worker_v2.py'),v1_sha=orig_sha,dispatcher_sha=sha(P/'numeric_dispatcher.py'),
      calibrated_cfg=configs,approved_batches=len(jobs),approved_cases=sum(len(q['keys']) for q in jobs.values()),jobs=jobs)
    save(v2/'release.json',plan)
    assert load(v2/'release.json')==plan
    atomic(P/'numeric_worker.py',lambda dest:shutil.copyfile(P/'numeric_dispatcher.py',dest))
    assert sha(P/'numeric_worker.py')==plan['dispatcher_sha']
    pause.replace(P/'pause_new_bnum.done')
    print('switched',len(jobs),plan['approved_cases'],sha(v2/'release.json'))
if __name__=='__main__':
    if '--prepare' in sys.argv:prepare()
    elif '--switch' in sys.argv:switch()
    else:print('active',[(k,st) for k,st,_,_,_ in inventory() if st=='RUNNING'])
