"""Read the existing STOP/Pause controls, plans and execution receipts without dispatch."""
from common import *
from collections import Counter,defaultdict
E=ROOT/'evidence'
Q=S/'queues'
def verify():
    record=jread(E/'scope_freeze.json')
    ledger=cread(ROOT/'native_simulation_ledger.csv')
    seen={a['attempt_dir']:a for a in ledger}
    assert len(seen)==len(ledger)
    stop=record['when']
    assert not [r for r in ledger if r['start_utc']>=stop]
    inflight={x['path']:x for x in record['running']}
    assert len(inflight)==15
    running=[]
    for p,d in inflight.items():
        a=seen.get(p,{})
        assert not a or (a['start_utc']<stop<=a['end_utc'] and a['design_sha256']==d['design'])
        running.append(dict(attempt_dir=p,design_sha256=d['design'],age_at_stop_s=d['age_at_stop'],
             start_utc=a.get('start_utc'),end_utc=a.get('end_utc'),rc=a.get('rc'),action='allow_to_finish',status=a.get('disposition','in_flight_at_inventory')))
    for a in ledger:
        if a['end_utc']>stop:assert a['attempt_dir'] in inflight
    return record,ledger,inflight,running
def main(final=False):
    record,ledger,inflight,running=verify()
    if final:assert all(v['end_utc'] for v in running)
    assert jread(Q/'scope_freeze.json')==record
    assert record['reason'].startswith('User scope change')
    stop=record['when'];reason=record['reason']
    index=defaultdict(list)
    for p in set(r['attempt_dir'] for r in ledger).union(inflight):index[p.rsplit('/',1)[0]].append(p)
    assert (EX/'ZERO_CROSSING_1024/result/routes_ramp.json').is_file()
    solver,={r['solver_sha256'] for r in ledger if r['series']=='beam_mode'}
    basis=[sha(BASIS/('basis'+str(j)+'.dat')) for j in range(3)]
    plans=defaultdict(dict)
    def insert(queue,raw_id,tag,tier,design,identity,path=None):
        item=plans[identity]
        if not item:
            item.update(queue_refs=[],job_key=identity,series=raw_id,name=tag,tier=tier,design_sha256=design)
            if path:
                attempts=index.get(path,[])
            else:
                attempts=[p for p,r in inflight.items() if p.startswith(raw_id+'/'+tag+'/') and r['design']==design]
                attempts+= [r['attempt_dir'] for r in ledger if r['series']==raw_id and r['case']==tag and r['design_sha256']==design]
            item['attempts']=sorted(set(attempts))
            if any(f in inflight for f in attempts):item['state']='in_flight_before_stop'
            elif attempts:item['state']='prior_attempt_no_retry'
            else:item.update(state='cancelled_unstarted',reason=reason)
        item['queue_refs'].append(queue)
    summaries=[]
    for label in record['stopped_dispatch']+record['independent_jobs_hold']:
        loc=Q/label;cp=loc/'checkpoint.json';spec=loc/'plan.json'
        for f in (loc/'stop',loc/'pause'):
            assert f.is_file() and 'User scope change' in f.read_text(encoding='utf-8-sig')
        task=jread(cp) if cp.is_file() else {}
        if label in record['stopped_dispatch'] and 'pending' in task:assert task['pending']==0
        source=spec
        if label=='lab':source=ROOT/'05_numerical_convergence/symmetry/vertical_protocol.json'
        if label=='exit_control':source=ROOT/'06_physical_mechanism/escape/edges/protocol.json'
        meta=dict(queue=label,stop_utc=stop,reason=reason,stop_sha256=sha(loc/'stop'),pause_sha256=sha(loc/'pause'),
         plan_sha256=sha(source) if source.is_file() else None,checkpoint_completed=task.get('completed'),
         checkpoint_total=task.get('total'),checkpoint_pending=task.get('pending'),
         type='optical dispatch' if label in record['stopped_dispatch'] else 'additional holds')
        if source.is_file() and label in record['stopped_dispatch']:
            data=jread(source)
            if label=='lab':
                for o in data['spec']['trials']:
                    name=f"VerticalNegative_{abs(o['height_um'])}_{o['shape']}"
                    insert(label,label,name,'parity',o['design_sha256'],uid([label,name,o['design_sha256']]))
            elif label=='exit_control':
                for o in data['spec']['jobs']:
                    insert(label,label,o['label'],'edges',o['design_sha256'],uid([label,o['label'],o['design_sha256']]))
            elif label=='exposure_checks':
                for i,t,on,h in data:
                    for a in ['index','bpm']:
                        name=f"{a}_test_{i}_{t}_"+('live' if on else 'blank')
                        insert(label,label,name,t,h,uid([label,name,h]))
            elif isinstance(data,list) and data and 'design' in data[0]:
                for a in data:
                    raw={'whole_extremes':'extremes','matched_history':'matched_history','oriented':'oriented'}.get(label,'beam_mode')
                    h=sha(a['design'].encode())
                    key=uid(dict(design_sha256=h,solver_sha256=solver,args=a['args'],threads=a['threads'],basis=basis))
                    path='/'.join([raw,a['name'],a['tier'],key[:16]])
                    insert(label,raw,a['name'],a['tier'],h,uid(path),path)
        rows=[u for u in plans.values() if label in u['queue_refs']]
        if rows:
            meta.update(listed_leaf_jobs=len(rows),cancelled_unstarted=sum(a['state']=='cancelled_unstarted' for a in rows))
        summaries.append(meta)
    cwrite(E/'stopped_queues.csv',summaries)
    cwrite(E/'frozen_jobs.csv',plans.values())
    cwrite(E/'inflight_at_stop.csv',running)
    tally=Counter(r['state'] for r in plans.values())
    block=dict(freeze_utc=stop,reason=reason,native_at_stop=len(inflight),last_recorded_start=max(r['start_utc'] for r in ledger),
       post_stop_launches=0,finished_after_stop=sum(bool(r['end_utc']) for r in running),sealed=bool(final),
       recorded_queues=len(summaries),distinct_explicit_jobs=len(plans),plan_states=tally,
       scope='Explicit leaf jobs only, deduplicated by queue target. Serial follow-ups and unmaterialized plans are stopped at the queue level. No synthetic attempt IDs.',
       sha256={x:sha(E/x) for x in ['scope_freeze.json','stopped_queues.csv','frozen_jobs.csv','inflight_at_stop.csv']})
    jwrite(E/'dispatch_audit.json',block)
    print(tally,len(summaries),'queues','at stop',len(inflight),'completed since',block['finished_after_stop'],'post-stop launches',0)
    print([(a['queue'],a['listed_leaf_jobs'],a['cancelled_unstarted']) for a in summaries if a.get('listed_leaf_jobs')])
if __name__=='__main__':main('--final' in sys.argv)
