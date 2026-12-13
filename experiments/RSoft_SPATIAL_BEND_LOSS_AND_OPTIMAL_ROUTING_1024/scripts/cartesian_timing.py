"""High-memory Cartesian diagnostics. Truncated runs are NOT component losses.
Same .125 x .125 x 1 um lattice. Control for thread count and boundary stride.
"""
from common import *
from beam import launch,EXE,BASIS
import psutil
P=ROOT/'02_native_rsoft_models/lab/700_bend.ind'
Q=S/'queues'/'lab_timing'
OUT=ROOT/'evidence/resources'
def run():
    Q.mkdir(parents=True,exist_ok=True)
    raw=P.read_bytes();rows=[]
    # Same straight input of the actual 700 um geometry, before the first bend.
    plans=[(1,24.,24.),(2,24.,24.),(1,24.125,24.),(1,24.,24.125)]
    for t,x,y in plans:
        args=['monitor_step_size=1','domain_max=16',f'boundary_min={-x}',f'boundary_max={700+x}',f'boundary_min_y={-y}',f'boundary_max_y={y}']
        name=f't{t}_x{x:g}_y{y:g}'
        cfg=dict(timing_only=True,threads=t,pad_x=x,pad_y=y,stop_um=16.)
        home=S/'lab_timing'/name/uid([cfg,args,sha(raw)])[:16]
        out=next((p.parent for p in home.glob('attempt-*/execution.json') if jread(p)['success']),None)
        if out is None:
            while True:
                if (Q/'stop').exists():return
                if hasattr(psutil.process_iter,'cache_clear'):psutil.process_iter.cache_clear()
                active=sum((q.info['name'] or '').lower() in ('bsimw32.exe','femsim.exe','fullwave.exe') for q in psutil.process_iter(['name']))
                cpu=psutil.cpu_percent(interval=.6);mem=psutil.virtual_memory().available/2**30
                with (Q/'resource.csv').open('a',newline='') as g:csv.writer(g).writerow([utc(),cpu,mem,active,name])
                if cpu<86. and mem>1.86 and active<=13 and not (Q/'pause').exists() and shutil.disk_usage(S).free>30*2**30:break
                time.sleep(14)
            out=home/f'attempt-{time.time_ns()}'
            print(utc(),'start',name,flush=True)
            m=launch(out,raw,args,threads=t,affinity=[2,4] if t==2 else [2,3],data=cfg,timeout=720)
            assert m['success'],m
        m=jread(out/'execution.json')
        a=np.loadtxt(out/'out.mon',skiprows=5)
        assert a.shape==(17,5) and np.max(abs(a[:,0]-np.arange(17)))<.001
        assert np.min(a[:,1])>.9999
        if not rows:ref=a
        delta=np.max(abs(ref[:,1:]-a[:,1:]))
        assert delta<1.e-5
        r=dict(key=name,**cfg,elapsed_s=m['elapsed_s'],monitor_difference=delta,rss_mib=m['rss_max']/2**20,
             log=(out/'log.txt').read_text().splitlines()[0],design_sha=sha(raw),monitor_sha=sha(out/'out.mon'),
             output_sha=sha(out/'out.fld'),folder=out.relative_to(S).as_posix())
        print(utc(),name,m['elapsed_s'],delta,r['log'],flush=True)
        rows.append(r);cwrite(OUT/'cartesian_timing.csv',rows)
    assert len(rows)==4
if __name__=='__main__':run()

