"""Traceability and queue helpers for 09_MULTIPLE_CROSSINGS. Paths are relative to this project."""
import sys,os
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'00_HISTORICAL_AUDIT'))
from audit_common import *
from audit_common import sha,uid,cread,utc,rows,jread
import shutil
PC=S/'03_real_geometry_simulations/planar_crossing'
J=P/'J_real_geometry_crossing'
EVENTS=PC/'actual_positions/directed.csv.gz'
JOBS=ROOT/'jobs'
def store(path,data):
    path=Path(path).resolve()
    assert path.is_relative_to(ROOT)
    if isinstance(data,str):data=data.encode('utf-8')
    tmp=path.with_suffix(path.suffix+'.part'+str(os.getpid()))
    path.parent.mkdir(exist_ok=True,parents=True)
    tmp.write_bytes(data)
    tmp.replace(path)
def put(path,data):
    path=Path(path).resolve()
    if isinstance(data,str):data=data.encode()
    if path.exists():
        if path.read_bytes()!=data:raise ValueError('changing frozen input '+str(path))
    else:store(path,data)
def jdump(obj):return json.dumps(obj,sort_keys=True,allow_nan=False,ensure_ascii=False,indent=2,default=str)+'\n'
def save(path,obj):store(ROOT/path,jdump(obj))
def table(path,data,fields=None):
    path=ROOT/path
    if not fields:data=list(data);fields=list(dict.fromkeys(k for r in data for k in r))
    tmp=io.StringIO()
    w=csv.DictWriter(tmp,fields,lineterminator='\n')
    w.writeheader()
    for r in data:w.writerow({k:flat(v) for k,v in r.items()})
    b=tmp.getvalue().encode('utf-8-sig')
    store(path,gzip.compress(b,mtime=0) if path.suffix=='.gz' else b)
def rooted(p):
    p=Path(p).resolve()
    return p.relative_to(ROOT).as_posix() if p.is_relative_to(ROOT) else str(p)
def emit(name,jobs):
    ids=[j['id'] for j in jobs]
    assert len(ids)==len(set(ids)),ids
    for j in jobs:
        assert j['id'].startswith('p8_') and (ROOT.parent/j['cwd']).is_dir() and (ROOT.parent/j['cwd']).resolve().is_relative_to(ROOT)
    put(ROOT/(name+'.queue.jsonl'),''.join(json.dumps(j,separators=(',',':'))+'\n' for j in jobs))
    print('jobs registered',name,len(jobs),Counter(j['lane'] for j in jobs))
def native(name,deck,bases,meta,args,priority,ram=120,deps=None,index=False):
    wd=JOBS/name
    wd.mkdir(exist_ok=True,parents=True)
    if isinstance(deck,str):deck=deck.encode('ascii')
    args=list(args)
    assert args[:5]==['-hide','design.ind','prefix=out','wait=0','num_threads=1']
    inputs={'design.ind':sha(deck)}
    put(wd/'design.ind',deck)
    for f,src in bases.items():
        b=Path(src).read_bytes() if not isinstance(src,bytes) else src
        inputs[f]=sha(b)
        dest=ROOT/'shared'/inputs[f]
        put(dest,b)
        if not (wd/f).exists():
            try:os.link(dest,wd/f)
            except OSError:put(wd/f,b)
        assert sha(wd/f)==inputs[f]
    ident=uid(dict(inputs=inputs,args=args))
    put(wd/'experiment.json',jdump(dict(**meta,inputs=inputs,arguments=args,command_digest=ident,engine='BeamPROP 2026')))
    return dict(id='p8_'+name,lane='cpu',cmd=['bsimw32.exe',*args],cwd=wd.relative_to(ROOT.parent).as_posix(),
     expects=['out.ipf'] if index else ['out.mon','out.fld'],priority=priority,ram=ram,threads=1,timeout=14400,deps=deps or [])
def after(name,cmd,expected,priority,deps,lane='post',ram=125):
    wd=JOBS/name;wd.mkdir(exist_ok=True,parents=True)
    return dict(id='p8_'+name,lane=lane,cmd=['python','-B','../../'+cmd[0],*cmd[1:]],cwd=wd.relative_to(ROOT.parent).as_posix(),
                expects=expected,priority=priority,ram=ram,threads=1,timeout=14400,deps=deps)
def orig_bases():
    loc=RAW/cread(PC/'curved/event_581.csv')[0]['raw']
    return {f.name:f for f in sorted(loc.glob('basis?.dat'))}

