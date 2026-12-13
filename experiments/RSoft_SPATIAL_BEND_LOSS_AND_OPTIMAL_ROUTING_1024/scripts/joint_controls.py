"""Resume five independent native queues with a single shared resource limit.
Same frozen cases, designs, references and meshes. Only dispatch order changes.
Serial legacy runs must have ended before --run. This can also be run from scratch."""
from study_jobs import *
from collections import Counter
import contextlib
Q=S/'queues'
LABEL='joint_controls'
V=Q/LABEL
TAGS=['adaptive_controls','boundary_panel','site_alternatives','controlled_D','peak_checks']
def recreate():
    import real_alternatives as sites,controlled_D as d,peak,adaptive_controls as extra,boundary_panel as bc
    return dict(adaptive_controls=extra.tasks(extra.choose()),boundary_panel=bc.planned(),
           site_alternatives=sites.tasks(jread(sites.ALT/'site_geometry.json')),
           controlled_D=d.jobs(jread(d.SW/'controlled_D.json')),peak_checks=peak.choose(jread(peak.P/'geometries.json')))
def key(a):return a['tier'],a['name']
def weight(a):
    x=a['settings']
    return x['length_um']/x['dz']*(x['pad']*.25/x['dx']/24.)**2
def identity(d):return uid(d)
def batches():
    V.mkdir(exist_ok=True,parents=True)
    jobs=recreate();assert list(jobs)==TAGS
    stamps={};ids=set()
    for k,cases in jobs.items():
        d=Q/k
        d.mkdir(exist_ok=True,parents=True)
        fp=d/'plan.json'
        if not fp.exists():jwrite(fp,cases,None)
        m=jread(fp)
        assert identity(m)==identity(cases),k
        stamps[k]=dict(sha256=sha(fp),n=len(m),normalized=identity(cases))
        for a in cases:
            assert key(a) not in ids
            ids.add(key(a))
    assert len(ids)==139
    for t in ['beam_mode','extension','early_routeF','early_controls','early_extra','history_checks']:
        p=Q/t/'plan.json'
        if p.exists():assert not set(map(key,jread(p)))&ids
    # The extension panel may still be waiting for its exclusive lock.
    for name in ['sweep','adaptive','sweepF','route','routeF','polarization','symmetries','reference_check','extra','sensitivity']:
        assert not set(map(key,sequence_batch(name)))&ids,name
    # Long calculations first. Priorities are independent of optical values.
    plan=sorted([a for v in jobs.values() for a in v],key=lambda a:(not a['ref'],-weight(a),key(a)))
    proof=dict(groups=stamps,joint=identity(plan),label=LABEL,sort='reference then decreasing grid points and longitudinal steps')
    handoff=V/'handoff.json'
    if handoff.exists():assert jread(handoff)==proof
    else:jwrite(handoff,proof)
    return jobs,plan
def main(execute_now):
    V.mkdir(exist_ok=True,parents=True)
    with (V/'dispatch.lock').open('a+b') as f:
        if not f.tell():f.write(b'X');f.flush()
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        jobs,plan=batches()
        print(utc(),{k:len(v) for k,v in jobs.items()},identity(plan),flush=True)
        if not execute_now:return
        for p in psutil.process_iter(['name','cmdline']):
            if not (p.info['name'] or '').lower().startswith('python'):continue
            if any(z in ('scripts/'+s+'.py' for s in TAGS+['peak','real_alternatives']) for z in p.info['cmdline'] or []):
                raise RuntimeError('Separate control process still running')
        run(plan,LABEL,15)
        res=jread(V/'checkpoint.json')
        if res['completed']!=len(plan):return
        assert not res['failed']
        for t,parts in jobs.items():
            where=[complete(a) for a in parts]
            assert all(where),t
            jwrite(Q/t/'checkpoint.json',dict(utc=utc(),total=len(parts),completed=len(parts),active=[],failed=[],
                  verified_by=LABEL,sha256=sha(V/'handoff.json')))
            print(t,len(where),'verified',flush=True)
if __name__=='__main__':main('--run' in sys.argv)
