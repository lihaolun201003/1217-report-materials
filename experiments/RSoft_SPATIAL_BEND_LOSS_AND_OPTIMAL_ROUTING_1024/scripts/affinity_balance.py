"""Optional load balancing for the Windows single-worker BeamPROP sweeps.

Restrict changes to child processes of these study scripts with a matching
local working folder, design hash, solver name and running.json. Keep one
physical performance core for the wide Cartesian check. No global settings.
No license settings, solver parameters, thread counts or job states change.
"""
from pathlib import Path
import csv,os,sys,json,hashlib,time,datetime as dt
import ctypes as c,struct,psutil
def topology():
 f=c.windll.kernel32.GetLogicalProcessorInformationEx
 n=c.c_uint()
 f(c.c_int(0),None,c.byref(n))
 a=c.create_string_buffer(n.value)
 assert f(c.c_int(0),a,c.byref(n))
 raw=a.raw;x=0;result=[]
 while x<n.value:
  r,lenr,flags,e=struct.unpack_from('<IIBB',raw,x)
  assert r==0 and lenr>=48 and struct.unpack_from('<H',raw,x+30)[0]==1
  mask,group=struct.unpack_from('<QH',raw,x+32)
  assert group==0
  result.append((e,[i for i in range(64) if mask&(1<<i)]))
  x+=lenr
 return result
ROOT=Path(__file__).resolve().parents[1]
S=Path(os.environ.get('SP3D', Path.home()/'sp3d_1212')).resolve()
Q=S/'queues'/'affinity_balance'
def utc():return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
def stamp(tag,entry):
    with (Q/tag).open('a',encoding='utf-8',newline='') as f:
        csv.writer(f).writerow([utc(),*entry])
def ours(p):
    if not p or p.name().lower()!='python.exe' or not Path(p.cwd()).samefile(ROOT):return False
    args=p.cmdline()[1:4]
    return any(x.startswith('scripts/') and x.endswith('.py') and (ROOT/x).parent==ROOT/'scripts' and (ROOT/x).is_file() for x in args)
def native(p):
    d=Path(p.cwd()).resolve()
    if not d.is_relative_to(S) or not (d/'running.json').is_file() or not ours(p.parent()):return
    m=json.loads((d/'running.json').read_text())
    if p.pid!=m['pid'] or m['thread_limit']!=1 or m['exe'].lower()!=p.name().lower():return
    if hashlib.sha256((d/'design.ind').read_bytes()).hexdigest()!=m['design_sha256']:return
    return d.relative_to(S)
def scan(active):
    if hasattr(psutil.process_iter,'cache_clear'):psutil.process_iter.cache_clear()
    jobs={}
    for p in psutil.process_iter(['name']):
        if (p.info['name'] or '').lower()!='bsimw32.exe':continue
        try:
            token=p.pid,p.create_time()
            if token in active:jobs[token]=active[token];continue
            d=native(p)
            if d and time.time()-p.create_time()>6.:
                jobs[token]=[p,d,p.cpu_affinity(),None]
        except (psutil.Error,FileNotFoundError,KeyError,json.JSONDecodeError):continue
    return jobs
def apply(rec,aff,note):
    p,d,old,tag=rec
    try:
        if not p.is_running():return
        actual=p.cpu_affinity()
        if actual==aff:return
        if native(p)!=d:return
        p.cpu_affinity(aff)
        stamp('changes.csv',[p.pid,d.as_posix(),actual,p.cpu_affinity(),note])
    except (psutil.Error,FileNotFoundError):return
def main():
    Q.mkdir(exist_ok=True,parents=True)
    if (Q/'stop').exists():return
    topo=topology()
    cpus=set(psutil.Process().cpu_affinity())
    fast=[q for k,q in topo if k==max(k for k,q in topo) and set(q)<=cpus]
    single=[q[0] for k,q in topo if k<max(k for k,q in topo) and set(q)<=cpus and len(q)==1]
    if len(fast)<4 or len(single)<10:raise ValueError('optional profile for hybrid CPU only')
    # Eligible tasks can run on each physical core, plus a fallback core
    # from the last efficiency cluster. Stable assignments minimize migration.
    slots=fast[1:]+[[x,single[-1-i%3]] for i,x in enumerate(single[:-3])]
    active={};last=time.monotonic();clock={}
    print(utc(),len(slots),'independent CPU sets and one reserved pair',flush=True)
    try:
        while not (Q/'stop').exists():
            jobs=scan(active)
            left={z:v for z,v in active.items() if z not in jobs}
            for z,(p,d,b,u) in left.items():clock.pop(z,None)
            active=jobs
            if jobs:last=time.monotonic()
            if time.monotonic()-last>300:break
            free=set(range(len(slots)))-{x[-1] for x in jobs.values()}
            for z,v in jobs.items():
                p,d,orig,slot=v
                if slot is None:
                    if d.parts[0] in ['lab','lab_checks']:slot=-1
                    elif not free:continue
                    else:
                        # Prefer already-eligible CPUs within the same class.
                        slot=min(free,key=lambda i:(i>=len(fast)-1,not set(slots[i])&set(orig),i))
                        free.remove(slot)
                    v[-1]=slot
                    apply(v,fast[0] if slot==-1 else sorted(slots[slot]),'dedicated Cartesian' if slot==-1 else 'avoid collision')
                try:
                    now=time.monotonic();ct=p.cpu_times();cpu=ct.user+ct.system
                    if z not in clock:clock[z]=(now,cpu)
                    begin,used=clock[z]
                    if now-begin<42.:continue
                    mon=S/d/'out.mon';station=None
                    if mon.is_file() and mon.stat().st_size>520:
                        with mon.open('rb') as f:
                            f.seek(-380,2)
                            try:station=float(f.read().splitlines()[-2].split()[0])
                            except (IndexError,ValueError):pass
                    stamp('work.csv',[p.pid,d.as_posix(),slot,round((cpu-used)/(now-begin),3),station,p.memory_info().rss])
                    clock[z]=(now,cpu)
                except (psutil.Error,OSError):pass
            stamp('resource.csv',[psutil.cpu_percent(),psutil.virtual_memory().available,len(jobs),len(free)])
            time.sleep(12)
    finally:
        for v in active.values():apply(v,v[2],'restore')
if __name__=='__main__':
    if '--run' in sys.argv:main()
    else:print(topology(),len(scan({})))

