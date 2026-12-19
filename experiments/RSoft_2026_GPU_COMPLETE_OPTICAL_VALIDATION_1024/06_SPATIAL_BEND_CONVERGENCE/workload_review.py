"""Observed P5/P6 workload. Worker-hours at recent throughput are not wall-clock ETAs."""
from aggregate import *
import sqlite3,json,statistics,time
from datetime import datetime
def update():
    now=datetime.now().astimezone().isoformat(timespec='seconds')
    costs=read(P/'dispatcher_costs.csv')
    live={r['id']:r for r in readq(P/'inflight_progress.csv')}
    controlled={r['id'] for r in readq(P/'throughput_samples.csv') if flag(r['controlled_profile'])}
    history={r['id']:r for r in read(P/'historical_dispatch_926.csv')}
    allowed=P/'quarter/revision_2/release.json'
    approval=load(allowed) if allowed.exists() else {}
    quarter={v['id'] for v in approval.get('jobs',{}).values()}
    with sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').as_uri()+'?mode=ro',uri=True,timeout=10) as db:
        status={q[0]:q for q in db.execute("SELECT id,state,start,end FROM jobs WHERE id GLOB 'bpm_*' OR id GLOB 'bnum_*' OR id GLOB 'phase_bend_*' OR id GLOB 'bfit_kbar_fft_*'")}
    units=[];observed=defaultdict(list);active=defaultdict(list)
    for q in costs:
        k=q['id'];d=status.get(k);s=d[1] if d else 'RESERVE' if q['stage']=='RESERVE' else 'UNREGISTERED'
        if q['stage']=='SUPERSEDED':
            assert not d or s=='BLOCKED'
            continue
        native=q['lane']=='cpu'
        metric='m_equivalent_steps' if native else 'fft_m_equivalent_steps'
        ticks=val(q,metric)
        if not ticks:continue
        group=(q['lane'],q['model'],q['requested_threads'],q['category'] if not native else 'native',
                'even_ref' if k in quarter else 'default')
        family=history[k]['family'] if k in history else q['category']
        panel=q['source'].split('/')[-1].split('.')[0]
        if panel.startswith('51_O2_'):panel='51_O2_reserve'
        done=s=='COMPLETED'
        actual=d[3]-d[2] if done and d[2] and d[3] else None
        if actual and (not native or k in controlled):
            observed[group].append(ticks/actual)
        position=val(live.get(k),'fraction_of_length') if s=='RUNNING' else None
        if position is not None:
            rate=val(live[k],'m_equivalent_steps_per_s')
            if rate:active[group].append(rate)
        left=ticks*(1-max(0,min(1,position or 0))) if s in ('NOT_STARTED','UNREGISTERED','RESERVE','RUNNING') else 0.
        units.append(dict(id=k,panel=panel,category=q['category'],family=family,registered=k in history,lane=q['lane'],
                metric=metric,stage=q['stage'],group=group,total=ticks,done=done,state=s,left=left,elapsed=actual))
    by=defaultdict(list)
    for v in units:by[v['lane'],v['stage'],v['panel'],v['category'],v['group']].append(v)
    result=[]
    for (lane,stage,panel,category,g),a in by.items():
        speed=observed[g]
        origin='measured'
        if not speed:
            speed=active[g]
            origin='running_position' if speed else 'no_rate'
        rate=statistics.median(speed) if speed else None
        ticks=sum(z['left'] for z in a)
        estimate=ticks/rate/3600 if rate else None
        entry=dict(snapshot=now,lane=lane,stage=stage,panel=panel,category=category,model=g[1],
           reference_solver=g[-1],requested_threads=g[2],count=len(a),legacy_independent=sum(v['registered'] for v in a),
           completed=sum(v['done'] for v in a),running=sum(v['state']=='RUNNING' for v in a),
           failed=sum(v['state'] in ('FAILED','BLOCKED') for v in a),units=a[0]['metric'],remaining_million_steps=ticks/1e6,
           observed_rate_origin=origin,n_rate_samples=len(speed),median_steps_per_s=rate,serial_worker_hours=estimate,
           rate_unmeasured=bool(rate is None and ticks>0),completed_worker_hours=sum(z['elapsed'] or 0 for z in a)/3600)
        result.append(entry)
    result.sort(key=lambda q:(q['stage'],q['lane'],-q['remaining_million_steps']))
    table(P/'remaining_by_family.csv',result)
    by=defaultdict(list)
    for z in units:
        if z['registered']:by[z['family']].append(z)
    table(P/'legacy_926_workload.csv',[dict(snapshot=now,family=k,count=len(v),done=sum(x['done'] for x in v),
        active=sum(x['state']=='RUNNING' for x in v),remaining_million_M_steps=sum(x['left'] for x in v)/1e6)
        for k,v in sorted(by.items())])
    assert sum(map(len,by.values()))==926
    rates=[]
    for g in sorted(observed):
        if not observed[g]:continue
        vals=observed[g]
        rates.append(dict(lane=g[0],model=g[1],threads=g[2],category=g[3],implementation=g[4],
               n=len(vals),median_steps_per_second=statistics.median(vals),max_rate=max(vals),min_rate=min(vals)))
    table(P/'rate_by_solver.csv',rates)
if __name__=='__main__':update()
