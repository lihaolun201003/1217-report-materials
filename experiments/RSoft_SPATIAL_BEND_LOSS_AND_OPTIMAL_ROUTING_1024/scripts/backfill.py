"""Execute disjoint standalone B checks while the main queue is upstream.
Read exactly the same planned serialized inputs, with a 130+ job guard band.
The primary worker revalidates payload hashes and records cache hits in order.
"""
from native_queue import *
from collections import Counter
Q=S/'queues'/'advance_isolated'
P=S/'queues'/'beam_mode'
def worker(k,a):
    slot_for_worker[threading.get_ident()]=[2,6,9,13][k]
    return execute(a)
def main():
    assert not LEGACY
    Q.mkdir(parents=True,exist_ok=True)
    tasks=jread(P/'plan.json')
    candidates=[a for a in tasks if a['tier']=='isolated']
    assert len(candidates)==94 and candidates==tasks[-94:]
    assert len(set(jobcode(x) for x in candidates))==94
    # Read inputs from the authoritative main queue. This helper may stop
    # early. Handoff means the remaining tasks stay in the primary queue.
    jwrite(Q/'plan.json',candidates,None)
    remain=[a for a in candidates if not complete(a)]
    done=94-len(remain)
    running={};failures=[]
    start=time.monotonic();last=start-50.;cap=1
    psutil.cpu_percent()
    with cf.ThreadPoolExecutor(max_workers=4) as pool,(Q/'resource.csv').open('a',newline='') as log:
        while remain or running:
            if hasattr(psutil.process_iter,'cache_clear'):psutil.process_iter.cache_clear()
            active=sum(w.info['name'].lower() in ('bsimw32.exe','fullwave.exe','femsim.exe') for w in psutil.process_iter(['name']))
            state=jread(P/'checkpoint.json')
            if state['pending']<=222 or state['failed'] or (P/'stop').exists() or (Q/'stop').exists() or failures:
                if remain:jwrite(Q/'handoff.json',dict(utc=utc(),remaining=len(remain),primary_pending=state['pending']))
                remain.clear()
            tm=time.monotonic();cpu=psutil.cpu_percent();mem=psutil.virtual_memory().available/2**30
            disk=shutil.disk_usage(S).free/2**30
            if tm-last>44 and cpu<86 and mem>1.72:cap=min(4,cap+1);last=tm
            if mem<1.42 or cpu>92.:cap=max(1,cap-1)
            limit=Q/'limit.txt';n=int(limit.read_text(encoding='utf-8-sig')) if limit.exists() else 3
            current=min(cap,n)
            if (Q/'pause').exists() or cpu>=88 or mem<1.6 or disk<20 or tm-start<8:current=0
            if remain and len(running)<current and active<15:
                a=remain.pop(0)
                assert not any(v['name']==a['name'] and v['tier']==a['tier'] for v in state['active'])
                assert jobcode(a)==folder(a).name or jobcode(a).startswith(folder(a).name)
                k=min(set(range(4))-{v[0] for v in running.values()})
                running[pool.submit(worker,k,a)]=(k,a)
                print(utc(),'start',a['name'],a['settings']['length_um'],flush=True)
            csv.writer(log).writerow([utc(),cpu,mem,disk,active,current,done,len(remain),len(failures)]);log.flush()
            jwrite(Q/'checkpoint.json',dict(utc=utc(),completed=done,active=[v['name'] for k,v in running.values()],
                failed=failures,total=94,pending=len(remain)))
            if not running:
                if remain:time.sleep(12)
                continue
            for f in cf.wait(running,timeout=10,return_when=cf.FIRST_COMPLETED)[0]:
                k,a=running.pop(f);status=f.result()
                if status in ('cache','success'):
                    assert complete(a);done+=1
                else:failures.append([a['name'],status])
                print(utc(),a['name'],status,done,flush=True)
    jwrite(Q/'checkpoint.json',dict(utc=utc(),completed=done,active=[],failed=failures,total=94,
            pending_in_primary_queue=94-done))
if __name__=='__main__':main()
