"""Wall time and footprint of independent split-step processes. No dispatch, no solver calls."""
from aggregate import *
import json,statistics,sqlite3
D=B/'cuda_grid';ROOT=R/'17_AUTOMATION'
def calc(q,prefix):
    item=q.get('definition',q);cfg=item['cfg'];ds=cfg['ds']
    n=round(2*cfg['half']/cfg['dx'])
    assert abs(n*cfg['dx']-2*cfg['half'])<1.e-7
    segments=[cfg['lead'],*[s[0] for s in item['seq']],cfg['lead']]
    assert abs(sum(segments)-item['nominal_z_um'])<1.e-6
    steps=0
    for length in segments:
        whole=int(length/ds);steps+=whole+int(length-ds*whole>=1.e-10)
    return dict(prefix=prefix,label=item['label'],n=n,steps=steps,arms=2)
def describe(tag,definition,d,done):
    if tag in ('route','grid'):return [calc(definition,'')]
    if tag in ('pack','step'):return [calc(a,t+'_') for t,a in definition['arms'].items()]
    if tag=='ruler':return [dict(label=r['label'],n=int(r['n']),steps=int(r['steps']),arms=1) for r in definition['cases']]
    if tag=='check':
        assert done
        u=load(d/'device.json')
        return [dict(prefix='',label=definition['label'],n=u['n'],steps=u['steps'],arms=u['measured_arms'])]
    raise ValueError(tag)
def telemetry(job,start,end,other,rows):
    hits=[];partners=[];elapsed=end-start
    for k,(s,e,isfw) in other.items():
        if k==job or e<start or s>end:continue
        a=max(start,s);b=min(end,e)
        if b>a:hits.extend([(a,1,int(isfw)),(b,-1,-int(isfw))]);partners.append(k)
    concurrent=fullwave=peak=0;time=fw=0.;prev=start
    for t,u,v in sorted(hits):
        if concurrent:time+=t-prev
        if fullwave:fw+=t-prev
        concurrent+=u;fullwave+=v;peak=max(peak,concurrent);prev=t
    assert 0<=fw<=time+1.e-8<=elapsed+1.e-7 and fullwave==concurrent==0
    samples=[q for q in rows if start<=float(q['epoch'])<=end and job in q['running'].split('|')]
    q=dict(partners='|'.join(sorted(partners)),overlap_s=time,fullwave_overlap_s=fw,fullwave_wall_fraction=fw/elapsed,
           total_gpu_process_peak=peak+1,card_samples=len(samples))
    if samples:
        for key,what,op in [('gpu_pct','card_median_gpu_pct',statistics.median),('used_MiB','card_max_memory_MiB',max),
                   ('W','card_median_watts',statistics.median),('temp_C','card_max_temp_C',max),('sm_MHz','card_median_sm_MHz',statistics.median),
                   ('memory_busy_pct','card_median_memory_busy',statistics.median)]:
            values=[float(z[key]) for z in samples if z.get(key,'').replace('.','',1).isdigit()]
            if values:q[what]=op(values)
    return q
def update(done):
    with sqlite3.connect((ROOT/'jobs.sqlite').as_uri()+'?mode=ro',uri=True,timeout=15) as conn:
        details=conn.execute("select id,spec,state,start,end from jobs where lane='gpu' and (id glob 'bfit_cuda_*' or start is not null)").fetchall()
    ours=sorted((k,json.loads(s),state) for k,s,state,start,end in details if k.startswith('bfit_cuda_'))
    if any(k not in done for k,s,t in ours if k.startswith('bfit_cuda_check_')):return
    stamp=dict(code=sha(Path(__file__)),jobs={k:[s['ram'],s['vram'],st,k in done] for k,s,st in ours})
    proof=D/'workload.json'
    if proof.exists() and load(proof)['source']==stamp:return
    partners={k:(float(a),float(b) if b else time.time(),Path(json.loads(s)['cmd'][0]).name.lower()=='fullwave.exe')
               for k,s,t,a,b in details if a is not None and t in ('COMPLETED','RUNNING','FAILED')}
    sensor=[t for t in readq(ROOT/'gpu_bus.csv') if t.get('running') and t.get('epoch')]
    rows=[];rates=defaultdict(list);timers=[];work={};overhead=[]
    for k,s,t in ours:
        tag=k.split('_')[2];d=R/s['cwd'];conf=load(d/'input.json')
        plans=describe(tag,conf,d,k in done);work[k]=plans
        assert s['group']=='cudaBPM' and int(s['limit'])==1 and s['precision_requested']=='complex128'
        loops=sum(y['steps'] for y in plans);dual=sum(y['steps']*y['arms'] for y in plans)
        cells=sum(y['steps']*y['arms']*y['n']**2 for y in plans)*1.e-9
        x=dict(id=k,family=tag,state=t,labels='|'.join(y['label'] for y in plans),processes=1,calculations=len(plans),
           dimensions='|'.join(map(str,sorted({y['n'] for y in plans}))),ram_mib=s['ram'],vram_mib=s['vram'],
           group=s['group'],group_limit=s['limit'],requested_gpu_limit=s['gpu_limit'],threads=s['threads'],precision=s['precision_requested'],
           propagation_steps=loops,summed_steps=dual,fft_gcell=cells,input_sha=sha(d/'input.json'))
        rows.append(x)
        if k not in done:continue
        path,m=done[k];assert path==d and m['inputs']['input.json']==x['input_sha']
        assert m['outputs']['receipt.json']==sha(d/'receipt.json')
        rec=load(d/'receipt.json')
        if tag=='ruler':
            assert rec['steps']==loops and rec['dtype']=='complex128' and not rec['tf32']
            assert sha(d/'observations.csv')==m['outputs']['observations.csv']
            event=.001*sum(float(r['gpu_ms']) for r in read(d/'observations.csv'))
            reserved=rec['peak_pool_mib'];live=rec['peak_mib']
        else:
            event=reserved=live=0.
            for w in plans:
                file=w['prefix']+'device.json';v=load(d/file);assert sha(d/file)==m['outputs'][file]
                assert v['dtype']=='complex128' and not v['tf32']
                assert (v['n'],v['steps'],v['measured_arms'])==(w['n'],w['steps'],w['arms'])
                reserved=max(reserved,v['peak_reserved_MiB']);live=max(live,v['peak_allocated_MiB'])
                seconds=v['gpu_event_s'];event+=seconds
                rate=seconds/w['steps'];rates[w['n']].append(rate)
                timers.append(dict(id=k,tag=tag,label=w['label'],n=w['n'],paired_steps=w['steps'],seconds=seconds,
                         us_per_pair_step=rate*1.e6,setup_s=v['setup_s'],device_sha=m['outputs'][file]))
            overhead.append(m['elapsed']-event)
        x.update(effective_gpu_limit=m.get('effective_gpu_limit',m['gpu_limit']),event_s=event,elapsed_s=m['elapsed'],
                 overhead_s=m['elapsed']-event,max_rss_mib=m.get('max_rss_mib'),tensor_pool_mib=reserved,
                 tensor_live_mib=live,receipt_sha=m['outputs']['receipt.json'],**telemetry(k,m['start'],m['end'],partners,sensor))
    for x in rows:
        if x['family']=='ruler':continue
        plans=work[x['id']]
        if not all(rates[w['n']] for w in plans):continue
        x['same_n_point_count']=min(len(rates[w['n']]) for w in plans)
        for q,op in (('low',min),('typical',statistics.median),('high',max)):
            prediction=op(overhead)+sum(op(rates[t['n']])*t['steps'] for t in plans)
            x['empirical_'+q+'_s']=prediction
    tiers=[]
    for family in sorted({q['family'] for q in rows}):
        group=[q for q in rows if q['family']==family];one=group[0]
        observed=[v for v in group if 'elapsed_s' in v]
        waiting=[v for v in group if v['state']=='NOT_STARTED']
        q={k:one[k] for k in ('family','group','ram_mib','vram_mib','group_limit','requested_gpu_limit','threads','precision')}
        q.update(processes=len(group),read=len(observed),not_started=len(waiting),
                 measured_s=sum(r['elapsed_s'] for r in observed),terms_forecast=sum('empirical_typical_s' in r for r in waiting))
        for label in ('low','typical','high'):
            q['pending_'+label+'_h']=sum(r['empirical_'+label+'_s']/3600. for r in waiting if 'empirical_'+label+'_s' in r) if q['terms_forecast']==len(waiting) else None
        for field in ('max_rss_mib','tensor_live_mib','tensor_pool_mib','effective_gpu_limit','total_gpu_process_peak','elapsed_s'):
            values=[v[field] for v in observed if v.get(field) is not None]
            if values:q['max_'+field.removeprefix('max_')]=max(values)
        if observed:q['concurrent_fullwave_s']=sum(v['fullwave_overlap_s'] for v in observed)
        tiers.append(q)
    files=[('resource_tiers',tiers),('workload',rows),('event_samples',timers)]
    for key,t in files:table(D/(key+'.csv'),t)
    save(proof,dict(source=stamp,tables={n:sha(D/(n+'.csv')) for n,t in files},planned_processes=len(ours),
            reserved_region='One process within the cudaBPM group. Separate RAM and VRAM checks by main scheduler.',
            measurement='Tensor pools exclude CUDA runtime and driver. GPU bus telemetry and temperatures describe the entire device.',
            time_basis='Same FFT dimension. Event time per paired step plus one process overhead. Uses low, median and high recorded values for sensitivity only. Pending sums exclude active processes. Unmeasured profile storage or a different concurrent workload can exceed these ranges.',
            unit='FFT Gcell counts n^2 x actual steps x field count / 1e9. One forward and one backward transform per update. This is neither FDTD Gcell nor a performance equivalence.'))
if __name__=='__main__':
    from reduce import done
    update(done())
