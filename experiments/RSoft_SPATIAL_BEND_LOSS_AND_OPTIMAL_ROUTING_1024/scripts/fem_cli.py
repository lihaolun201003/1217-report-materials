"""Isolation of FemSIM Windows CLI startup/finalization. No global changes.
Same design, launcher comparison, hidden background runs, wait=0, one thread."""
from fem_precision import *
import re
def launch_control(hide=False,plan=None,design=None):
    control=plan is None
    label='fem_cli' if control else ('fem_sites' if plan['name'].startswith('site_') else 'fem_ok')
    name=('cli_hide' if hide else 'cli_win') if control else plan['name']
    q=S/'queues'/label
    q.mkdir(exist_ok=True,parents=True)
    if control:
        ctrl=next((S/'fem_precision'/'double_tight').glob('*/attempt-*/execution.json')).parent
        plan=jread(ctrl.parent/'plan.json')
        design=(ctrl/'design.ind').read_bytes()
    else:
        assert isinstance(design,bytes)
    tolerance=90 if control else 1800
    threshold=1.88 if control else max(1.90,1.22+plan['settings']['reserve_GiB'])
    opt=['design.ind','prefix=out','wait=0']
    if hide:opt=['-hide']+opt
    plan.update(name=name,args=opt)
    base=S/label/name/uid(plan)[:16]
    for f in base.glob('attempt-*/execution.json'):
        if jread(f)['success'] or control:return f.parent,jread(f)
    base.mkdir(parents=True,exist_ok=True)
    jwrite(base/'plan.json',plan)
    while True:
        if hasattr(psutil.process_iter,'cache_clear'):psutil.process_iter.cache_clear()
        names=[p.info['name'].lower() for p in psutil.process_iter(['name'])]
        count=sum(names.count(k) for k in ['femsim.exe','bsimw32.exe','fullwave.exe'])
        cpu=psutil.cpu_percent(interval=.5)
        free=psutil.virtual_memory().available/2**30
        with (q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,free,count,name])
        if (q/'stop').exists():raise SystemExit('stop')
        if count<15 and 'femsim.exe' not in names and free>threshold and cpu<87 and not (q/'pause').exists():break
        time.sleep(12)
    d=base/f'attempt-{time.time_ns()}'
    d.mkdir()
    (d/'design.ind').write_bytes(design)
    assert sha(d/'design.ind')==plan['design_sha256']
    si=subprocess.STARTUPINFO()
    si.dwFlags|=subprocess.STARTF_USESHOWWINDOW
    si.wShowWindow=subprocess.SW_HIDE
    env={**os.environ,'OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1','OMP_THREAD_LIMIT':'1','PATH':str(FEM.parent)+os.pathsep+os.environ['PATH']}
    meta=dict(start_utc=utc(),exe=FEM.name,solver_sha256=sha(FEM),args=opt,design_sha256=sha(d/'design.ind'),timeout_s=tolerance,data=plan['settings'],thread_limit=1)
    t=time.monotonic()
    samples=[]
    with (d/'stdout.log').open('wb') as out,(d/'stderr.log').open('wb') as err:
        p=subprocess.Popen([str(FEM)]+opt,cwd=d,env=env,startupinfo=si,creationflags=subprocess.CREATE_NO_WINDOW,stdout=out,stderr=err)
        meta['pid']=p.pid
        jwrite(d/'running.json',meta)
        proc=psutil.Process(p.pid)
        while p.poll() is None:
            if time.monotonic()-t>tolerance:
                p.kill();meta['timeout']=True;break
            try:samples.append([time.monotonic()-t,proc.cpu_percent(),proc.memory_info().rss,proc.num_threads(),psutil.virtual_memory().available])
            except psutil.NoSuchProcess:break
            try:p.wait(timeout=.7)
            except subprocess.TimeoutExpired:pass
        rc=p.wait()
    jwrite(d/'resources.json',samples)
    missing=[a for a in plan['expected'] if not (d/a).is_file() or not (d/a).stat().st_size]
    txt='\n'.join(k.read_text(errors='replace') for k in [d/'log.txt',d/'stderr.log',d/'stdout.log'] if k.is_file())
    errs=[u for u in txt.splitlines() if re.search('error:|fatal|license checkout failed|license error|not authorized|invalid symbol',u,re.I)]
    meta.update(end_utc=utc(),elapsed_s=time.monotonic()-t,rc=rc,outputs=file_digest(d),missing=missing,errors=errs,rss_max=max((x[2] for x in samples),default=None),success=rc==0 and not missing and not errs)
    jwrite(d/'execution.json',meta)
    print(utc(),name,rc,missing,flush=True)
    if not missing:
        old=next((S/'fem_precision'/name).glob('*/attempt-*/out.nef'),None) if not control else ctrl/'out.nef'
        print('validated',check(d)['verified_fields'],'peak',meta['rss_max'],'identical_nef',sha(d/'out.nef')==sha(old) if old else 'new',flush=True)
    return d,meta
if __name__=='__main__':
    for hide in (True,False):launch_control(hide)

