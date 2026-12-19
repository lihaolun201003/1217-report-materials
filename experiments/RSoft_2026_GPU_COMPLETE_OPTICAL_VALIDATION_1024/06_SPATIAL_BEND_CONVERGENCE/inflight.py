"""Observe axial progress with a bounded read of the last two *complete* text rows.
No running monitor field powers are exported. The solver still owns these files.
"""
from aggregate import *
import json,sqlite3,statistics,time,datetime
def axial(f):
    if not f.exists():return None
    try:
        with f.open('rb') as stream:
            n=stream.seek(0,2)
            if n<512:return None
            stream.seek(max(0,n-8192));chunks=stream.read(8192).splitlines()
    except OSError:return None
    # Skip the last line under all circumstances in case the last buffered write is partial.
    for line in reversed(chunks[1:-1]):
        words=line.split()
        if len(words)<4:continue
        try:z=float(words[0])
        except ValueError:continue
        if z>=0 and math.isfinite(z):return z
    return None
def quantile(a,p):
    if not a:return None
    v=sorted(a);i=(len(v)-1)*p;k=math.floor(i);return v[k]+(v[math.ceil(i)]-v[k])*(i-k)
def update():
    now=time.time()
    tick=datetime.datetime.now().astimezone().isoformat(timespec='seconds')
    if not (P/'dispatcher_costs.csv').is_file():return
    db=sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').resolve().as_uri()+'?mode=ro',uri=True,timeout=15)
    states=db.execute("SELECT id,state,priority,start,end,pid FROM jobs WHERE id GLOB 'bpm_*'").fetchall()
    db.close()
    by={r[0]:r for r in states}
    bins={};live=[];samples=[]
    prior={v['id']:v for v in readq(P/'throughput_samples.csv')}
    for q in read(P/'dispatcher_costs.csv'):
        if q['lane']!='cpu' or not q.get('m_equivalent_steps'):continue
        k=q['id'];ticks=val(q,'m_equivalent_steps');j=by.get(k)
        state='RESERVE' if q['stage']=='RESERVE' and not j else (j[1] if j else 'UNREGISTERED')
        cls=q['model'];thread=int(q['requested_threads'])
        chunk=bins.setdefault((cls,thread),dict(finished=[],active=[],terminal=Counter(),budget=Counter()))
        chunk['terminal'][state]+=1
        ratio=0.
        if state=='RUNNING':
            elapsed=max(0,now-j[3]);z=axial(R/q['cwd']/'out.mon')
            length=val(q,'z_length_um');zstep=val(q,'dz_um')
            valid=z is not None and z>0 and z<=length+zstep+.15
            ratio=max(0,min(1,z/length)) if valid else 0
            enough=valid and elapsed>6 and ratio>.001
            # Until a profile is complete, the stationary-rate estimate has no physical interpretation.
            per_sec=ticks*ratio/elapsed if enough else None
            if per_sec:chunk['active'].append(per_sec)
            live.append(dict(id=k,observed_at=tick,pid=j[5],category=q['category'],tier=q['tier'],elapsed_s=round(elapsed,2),
               scheduled_priority=j[2],observed_z_um=z if valid else None,target_z_um=length,
               fraction_of_length=ratio if valid else None,axial_um_per_s=z/elapsed if enough else None,
               m_equivalent_steps_per_s=per_sec,extrapolated_remaining_s=elapsed*(1/ratio-1) if enough else None,
               reference_id=q.get('refid'),status=state,claim='progress only'))
        elif state=='COMPLETED' and j[4] and j[3]:
            elapsed=j[4]-j[3]
            cached=prior.get(k)
            if cached and val(cached,'end_epoch')==j[4] and val(cached,'m_equivalent_steps')==ticks:
                if flag(cached['controlled_profile']):chunk['finished'].append(val(cached,'effective_m_steps_per_s'))
                samples.append(cached)
                continue
            task=R/q['cwd']/'task.json'
            if not task.exists():continue
            try:m=load(task)
            except (ValueError,OSError):continue
            raw=m.get('prefs',{});known=raw.get('kind') in ('home','combined') and raw.get('threads')==thread
            if elapsed<=0:continue
            rate=ticks/elapsed
            if known:chunk['finished'].append(rate)
            samples.append(dict(id=k,model=cls,tier=q['tier'],category=q['category'],requested_threads=thread,
                controlled_profile=known,configured_threads=raw.get('threads') if known else None,
                os_threads=m.get('threads_peak'),active_workers_max=m.get('active_workers_max'),active_workers_hist=json.dumps(m.get('active_workers_hist')),
                peak_rss_mib=m.get('max_rss_mib'),elapsed_s=elapsed,cpu_seconds=m.get('cpu_seconds'),m_equivalent_steps=ticks,
                effective_m_steps_per_s=rate,begin_epoch=j[3],end_epoch=j[4],task_json=task.relative_to(R).as_posix()))
            ratio=1.
        chunk['budget'][state]+=ticks*(1-ratio)
    if live:table(P/'inflight_progress.csv',live)
    else:table(P/'inflight_progress.csv',[],['id','observed_at','status','fraction_of_length','extrapolated_remaining_s'])
    table(P/'throughput_samples.csv',samples)
    forecasts=[]
    for (model,nt),block in sorted(bins.items()):
        finished=block['finished'];active=block['active'];n=block['terminal'];budget=block['budget']
        pending=sum(budget[s] for s in ('RUNNING','NOT_STARTED','UNREGISTERED'))
        sample=finished if len(finished)>=3 else []
        med=quantile(sample,.5)
        forecasts.append(dict(model=model,requested_threads=nt,completed=n['COMPLETED'],running=n['RUNNING'],
           not_started=n['NOT_STARTED'],reserve=n['RESERVE'],unregistered=n['UNREGISTERED'],failed=n['FAILED'],
           pending_m_equivalent_steps=pending,reserve_m_equivalent_steps=budget['RESERVE'],
           profiled_measurements=len(finished),active_positions=len(active),active_m_rate_median=quantile(active,.5),
           completed_m_rate_median=med,completed_m_rate_q25=quantile(sample,.25),completed_m_rate_q75=quantile(sample,.75),
           pending_serial_worker_hours=pending/med/3600 if med else None,
           reserve_serial_worker_hours=budget['RESERVE']/med/3600 if med else None,
           snapshot=tick))
    table(P/'throughput_by_model.csv',forecasts)
if __name__=='__main__':update()
