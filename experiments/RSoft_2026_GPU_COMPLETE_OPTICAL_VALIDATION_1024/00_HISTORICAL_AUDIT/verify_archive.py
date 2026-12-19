"""Read every indexed historical file using a single low-priority, rate-limited process.
Does not write to any historical directory. Receipts count logical entries, including hard links.
Run again to resume absent/incomplete groups. --fresh rechecks completed groups.
"""
from audit_common import *
import time, argparse
R=D/'readback'
R.mkdir(exist_ok=True)
def registered():
    yield 'P1-4', F/'archive/phase_file_sha256.csv', lambda r:(PHASES[int(r['phase'])],r['path'],int(r['bytes']),r['sha256'],r['phase'])
    yield 'P5', P/'archive/native_file_index.csv', lambda r:(P,r['path'],int(r['bytes']),r['sha256'],r['stage'])
    yield 'crossing', C/'evidence/native_file_inventory.csv', lambda r:(CR[r['root_id']],r['relative_path'],int(r['bytes']),r['sha256'],r['root_id'])
    yield 'sp3d-native',S/'evidence/native_files.csv.gz',lambda r:(RAW,r['path'],int(r['bytes']),r['sha256'],'native')
    yield 'sp3d-prior',S/'00_baseline_audit/file_index.csv',lambda r:(EX.parent,r['file'],int(r['bytes']),r['sha256'],r['file'].split('/')[1])
    yield 'sp3d-release',S/'SHA256SUMS.txt',lambda r:(S,r['path'],None,r['sha256'],'spatial')
    yield 'sp3d-supplemental',S/'evidence/supplemental_inventory.csv',lambda r:(RAW,r['path'],int(r['bytes']),r['sha256'],'supplemental')
    yield 'sp3d-auxiliary',S/'evidence/auxiliary_files.csv.gz',lambda r:(RAW,r['path'],int(r['bytes']),r['sha256'],'auxiliary')
def rawrows(source):
    if source.name=='SHA256SUMS.txt':
        with source.open(encoding='utf-8-sig') as f:
            for line in f:
                a,b=line.rstrip().split('  ',1)
                yield {'sha256':a,'path':b}
    else:yield from rows(source)
class Throttle:
    def __init__(self,rate):
        self.rate=rate*1024**2
        self.tick=time.perf_counter()
        self.debt=0
    def limit(self,n):
        self.debt+=n
        if self.debt>=8*1024**2:
            now=time.perf_counter()
            residual=self.debt/self.rate-(now-self.tick)
            if residual>0:time.sleep(residual)
            self.tick=time.perf_counter()
            self.debt=0
def verify(base,key,length,digest,t):
    rel=Path(key)
    if rel.is_absolute() or '..' in rel.parts or ':' in key or not rel.parts or not re.fullmatch('[a-f0-9]{64}',digest):
        return 'unsafe_or_malformed',None,None
    if os.name=='nt' and len(str(base/rel))>=248 and base.drive and not str(base).startswith('\\\\'):
        base=Path('\\\\?\\'+str(base))
    path=base/rel
    try:
        if not path.resolve(strict=True).is_relative_to(base.resolve(strict=True)):
            return 'external_reference',None,None
        before=path.stat()
        h=hashlib.sha256()
        with path.open('rb') as f:
            for b in iter(lambda:f.read(1024**2),b''):
                h.update(b)
                t.limit(len(b))
        after=path.stat()
        if (before.st_ino,before.st_size,before.st_mtime_ns)!=(after.st_ino,after.st_size,after.st_mtime_ns):status='changed_during_read'
        elif length is not None and length!=after.st_size:status='size_mismatch'
        elif h.hexdigest()!=digest:status='digest_mismatch'
        else:status='ok'
        return status,after.st_size,h.hexdigest()
    except FileNotFoundError:return 'missing',None,None
    except OSError as exc:return 'os_error_'+str(exc.errno),None,None
def run(label,source,parse,throttle,fresh):
    meta=R/(label+'.json');target=R/(label+'.csv.gz')
    valid=sha(source)
    if not fresh and meta.is_file() and target.is_file():
        prior=jread(meta)
        if prior.get('index_sha256')==valid and prior.get('result_sha256')==sha(target) and prior['status'].get('ok',0)==prior['entries']:
            print(label,'using previous readback',prior['finished_utc'],flush=True)
            return prior
    start=utc();counts=Counter();subgroup=defaultdict(Counter);expected=0;observed=0;fail=[];begin=time.perf_counter()
    tmp=R/(label+'.partial')
    with gzip.open(tmp,'wt',compresslevel=3,encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['index_line','source_id','relative_path','bytes','observed_sha256','state'])
        for line,raw in enumerate(rawrows(source),2):
            base,key,length,digest,group=parse(raw)
            result,n,actual=verify(base,key,length,digest,throttle)
            counts[result]+=1;subgroup[group][result]+=1
            expected+=length if length is not None else n or 0
            observed+=n or 0
            w.writerow([line,group,key,n,actual,result])
            if result!='ok':fail.append(dict(group=group,index_row=line,path=key,expected_sha256=digest,actual_sha256=actual,status=result))
            if line%4096==0:
                print(utc(),label,line,dict(counts),observed,flush=True)
        f.flush()
    os.replace(tmp,target)
    if sha(source)!=valid:raise RuntimeError(('index changed during read',source))
    summary=dict(label=label,started_utc=start,finished_utc=utc(),elapsed_s=round(time.perf_counter()-begin,3),index=str(source),
                 index_sha256=valid,result_sha256=sha(target),entries=sum(counts.values()),expected_logical_bytes=expected,observed_logical_bytes=observed,
                 status=counts,groups=subgroup)
    cwrite('readback/'+label+'_exceptions.csv',fail,['group','index_row','path','expected_sha256','actual_sha256','status'])
    jwrite('readback/'+label+'.json',summary)
    print(utc(),label,dict(counts),observed,'bytes',flush=True)
    return summary
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--fresh',action='store_true')
    ap.add_argument('--mib-s',type=float,default=180)
    a=ap.parse_args()
    if os.name=='nt':
        import ctypes
        k=ctypes.windll.kernel32
        k.SetPriorityClass(k.GetCurrentProcess(),0x4000)
    limiter=Throttle(a.mib_s)
    result=[]
    for label,path,decoder in registered():
        result.append(run(label,path,decoder,limiter,a.fresh))
        jwrite('ARCHIVE_CHECK.json',dict(updated_utc=utc(),expected_groups=len(list(registered())),completed_groups=len(result),
                 entries=sum(d['entries'] for d in result),observed_logical_bytes=sum(d['observed_logical_bytes'] for d in result),
                 matching=sum(d['status'].get('ok',0) for d in result),receipts=result))

