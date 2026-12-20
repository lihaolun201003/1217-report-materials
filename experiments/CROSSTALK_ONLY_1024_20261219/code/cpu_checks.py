"""Small discriminating native CPU controls. No recursive search or writes to source data."""
from native import BIN,ENV,CREATE,now,resources,edit
from paths_xt import *
import concurrent.futures as cf,psutil,subprocess as sp,traceback,threading,argparse,time
P8=EXP/'09_MULTIPLE_CROSSINGS'
RUN=NATIVE/'cpu';RUN.mkdir(exist_ok=True)
LABELS=['G4_581_bF','G4_581_aX','741_O2_pre','741_Z1778_pre','178_mesh','same_X','same_Y','367_window']
def transpose(data):
    a,b,c,d,raw=data.replace(b'\r\n',b'\n').split(b'\n',4)
    require(c.startswith(b'281 -35 35 ') and d.startswith(b'673 -84 84'),'odd-Y field shape')
    v=np.fromstring(raw,sep=' ').reshape(281,673)
    require(np.max(abs(v+v[:,::-1]))<1e-7,'odd input')
    out=io.BytesIO();out.write(b'\n'.join([a,b,c.replace(b'281 -35 35',b'673 -84 84'),b'281 -35 35',b'']))
    np.savetxt(out,v.T,fmt='%.12e')
    return out.getvalue()
def plan(label,live):
    book={};suffix='on' if live else 'off'
    d=RUN/(label+'_'+suffix);d.mkdir(exist_ok=True)
    def get(f,h=None):return tracked(f,book,h)
    files={};base=['-hide','design.ind','prefix=out','wait=0','num_threads=1']
    exe='bsimw32.exe';required=['out.mon','out.fld']
    if label.startswith('G4_'):
        p=P8/'jobs'/(('sb_f' if label.endswith('bF') else 'sa_x')+str(int(live)))
        m=json.loads(get(p/'experiment.json'))
        require(m['pair']==live and m['event']==581 and m['physical'] and not m['tangent'] and m['alignment']==1,'event')
        files={name:get(p/name,h) for name,h in m['inputs'].items()};args=base+[f"monitor_step_size={m['dz']}"]
        require(args==m['arguments'],'fixed BeamPROP command')
    elif label.startswith('741_'):
        tag=label.split('_')[1]
        ref=REAL/'arc741'/f'{tag}_C_prefix'
        p=ref/('run_pair' if live else 'run_blank')
        m=json.loads(get(ref/'case.json'));entry=json.loads(get(ref/'join/entry.json'))
        files={n:get(p/n) for n in ['design.ind','basis0.dat','basis1.dat','basis2.dat']}
        files['incident.fld']=get(p/'incident.fld',entry['sha'])
        # The previously exported middle slice is geometry-only. Confirm identical structure.
        aux=REAL/'arc741'/f'{tag}_C_fund'/('idx_pair' if live else 'idx_blank')
        past=json.loads(get(aux/'task.json'))
        require(past['rc']==0,'prior middle slice')
        tmpl=get(aux/'design.ind',past['inputs']['design.ind'])
        require(tmpl[tmpl.index(b'sim_tool'):]==files['design.ind'][files['design.ind'].index(b'sim_tool'):],'paired 741 geometry')
        m['entry']=entry;m['middle_slice']=rel(aux/'out.ipf')
        args=base+[f"monitor_step_size={m['dz']}"]
    elif label.startswith('same_') or label=='178_mesh':
        loc='run_pair178_-4.36515_50_M_Y_6750' if label=='178_mesh' else 'run_axial_50_0_M_Y_10000'
        p=COUPLE/'bpm'/(loc+'_'+suffix)
        m=json.loads(get(p/'meta.json'))
        files={n:get(p/n) for n in ['basis0.dat','basis1.dat','basis2.dat']}
        files['design.ind']=get(p/'design.ind',m['design_sha'])
        files['incident.dat']=get(p/'incident.dat',m['source_sha'])
        if label=='same_X':
            files['incident.dat']=transpose(files['incident.dat']);m.update(input='X',rotate=True)
        if label=='178_mesh':
            # Use the same stored Y launch. Regrid to 0.20 um and 0.5 um in z. Keep x=0 on a node.
            text=files['design.ind'].decode('ascii').replace('\r\n','\n')
            for k,v in [('grid_size',.2),('grid_size_y',.2),('step_size',.5),('boundary_min',-28.6)]:text=edit(text,k,v)
            files['design.ind']=text.replace('\n','\r\n').encode('ascii');m.update(h=.2,dz=.5,tier='T020',extra_left_um=.1)
        m.update(design_sha=sha(files['design.ind']),source_sha=sha(files['incident.dat']))
        args=base+[f"monitor_step_size={m['dz']}"]
    elif label=='367_window':
        require(live,'single cross section')
        p=J/'co367MW';m=json.loads(get(p/'meta.json'));exe='femsim.exe'
        files['design.ind']=get(p/'design.ind',m['design_sha256']);args=base
        required=['out.nef']+[f'out_{c}.m{i:02d}' for c in ('ex','ey','ez','hx','hy','hz','sz') for i in range(12)]
    else:raise ValueError(label)
    files['meta.json']=json.dumps(m,ensure_ascii=False,indent=2).encode('utf8')
    for f,data in files.items():
        if (d/f).exists():require(sha((d/f).read_bytes())==sha(data),'input changed '+str(d/f))
        else:atomic(d/f,data)
    return d,dict(label=label,live=live,reference=rel(p),inputs={f:sha(b) for f,b in files.items()},prev=book,argv=[str(BIN/exe)]+args,
        solver='BeamPROP' if exe.startswith('b') else 'FemSIM',requires=required)
def execute(info):
    d,j=info;t=d/'task.json'
    if t.is_file():
        old=obj(t);require(old['inputs']==j['inputs'] and old['rc']==0 and old['state']=='COMPLETED','previous attempt kept '+str(d))
        return
    start=time.monotonic();fem=j['solver']=='FemSIM'
    while True:
        r=resources()
        if r['ram']>(2700 if fem else 760) and r['commit']>(3400 if fem else 680):break
        if time.monotonic()-start>(5400 if fem else 1500):
            raise RuntimeError('memory admission pending '+str(d))
        time.sleep(19)
    start=time.monotonic();j.update(start=now(),state='RUNNING',free=r)
    env=ENV.copy()
    if fem:
        # FemSIM's sparse factorizer may explicitly request an internal OpenMP team.
        # A global hard cap caused warning 96 with no factorization progress.
        for key in ('OMP_THREAD_LIMIT','KMP_BLOCKTIME','OMP_WAIT_POLICY','KMP_ALL_THREADS','KMP_DEVICE_THREAD_LIMIT'):
            env.pop(key,None)
        j['internal_team']='solver default; command num_threads=1'
    with (d/'console.log').open('wb') as out:
        proc=psutil.Popen(j['argv'],cwd=d,stdin=sp.DEVNULL,stdout=out,stderr=sp.STDOUT,env=env,creationflags=CREATE)
        j.update(pid=proc.pid);save(t,j)
        peak=0;prev=-1.;last=start
        while proc.poll() is None:
            try:proc.wait(timeout=21)
            except (psutil.TimeoutExpired,sp.TimeoutExpired):pass
            if proc.poll() is not None:break
            try:
                peak=max(peak,proc.memory_info().rss/2**20);u=proc.cpu_times().user
                if u!=prev:prev=u;last=time.monotonic()
                if time.monotonic()-last>500 or time.monotonic()-start>7200:proc.terminate();break
            except psutil.NoSuchProcess:pass
        rc=proc.wait()
    miss=[s for s in j['requires'] if not (d/s).is_file() or not (d/s).stat().st_size]
    body=(d/'log.txt').read_text(errors='replace') if (d/'log.txt').is_file() else ''
    good=not miss and rc==0 and '2026 Build' in body and j['solver'].lower() in body.lower()
    j.update(outputs={s:sha((d/s).read_bytes()) for s in j['requires']+['log.txt'] if (d/s).is_file()},state='COMPLETED' if good else 'FAILED',
      rc=rc,elapsed=time.monotonic()-start,end=now(),missing=miss,peak_mib=peak)
    save(t,j);print(d.name,j['state'],round(j['elapsed'],1),flush=True)
    require(good,'incomplete native output '+str(d))
def main(selected,run):
    jobs=[]
    for label in LABELS:
        if selected and label not in selected:continue
        for live in ([True] if label=='367_window' else [False,True]):
            jobs.append(plan(label,live))
    print('prepared',len(jobs),flush=True)
    if run:
        errors=[]
        with cf.ThreadPoolExecutor(max_workers=3) as pool:
            out={pool.submit(execute,z):z[0].name for z in jobs}
            for future in cf.as_completed(out):
                try:future.result()
                except Exception as exc:errors.append((out[future],repr(exc)));traceback.print_exc()
        require(not errors,str(errors))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('labels',nargs='*');parser.add_argument('--run',action='store_true')
    args=parser.parse_args();main(args.labels,args.run)
