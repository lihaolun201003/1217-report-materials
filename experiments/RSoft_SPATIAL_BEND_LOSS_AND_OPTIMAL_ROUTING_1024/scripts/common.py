"""Shared paths, deterministic data I/O and content identities."""
import os, sys, json, csv, time, hashlib, shutil, datetime, math, subprocess
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
EX=ROOT.parent
S=Path(os.environ.get('SP3D', Path.home()/'sp3d_1212'))
Z=EX/'ZERO_CROSSING_1024'
I=EX/'INCLINED_TURNS_1024'/'direct_8204'
V=EX/'RSoft_OPTICAL_VALIDATION_PHASE5'
RF=EX/'RSoft_FINAL'
RC=EX/'RSoft_CROSSING_ANGLE_CONVERGENCE'
BASIS=EX/'RSoft_OPTICAL_VALIDATION_PHASE3'/'00_baseline_audit'/'reference_fields'
BASE='c37f8409'
def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def sha(p):
    if isinstance(p,bytes): return hashlib.sha256(p).hexdigest()
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
    return h.hexdigest()
def uid(data):
    return sha(json.dumps(data,sort_keys=True,separators=(',',':'),allow_nan=False).encode())
def replace_ready(tmp,dst):
    """Windows can hold a shared read handle briefly during a progress query."""
    for n in range(96):
        try:
            os.replace(tmp,dst)
            return
        except PermissionError as exc:
            if n>=95 or getattr(exc,'winerror',None) not in (5,32,33):raise
            time.sleep(min(0.45,.015*1.65**n))
def jread(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def jwrite(p,data,indent=2):
    p=Path(p)
    p.parent.mkdir(exist_ok=True,parents=True)
    tmp=p.with_suffix('.part'+str(os.getpid()))
    tmp.write_text(json.dumps(data,ensure_ascii=False,indent=indent,allow_nan=False,default=lambda a: a.tolist())+'\n',encoding='utf-8',newline='\n')
    replace_ready(tmp,p)
def cwrite(p,rows,cols=None):
    rows=list(rows)
    if cols is None:cols=list(dict.fromkeys(k for row in rows for k in row))
    p=Path(p)
    p.parent.mkdir(exist_ok=True,parents=True)
    def flat(v):
        if isinstance(v,(dict,list,tuple,np.ndarray)): return json.dumps(v,ensure_ascii=False,separators=(',',':'),allow_nan=False,default=lambda a:a.tolist())
        if isinstance(v,float) and not math.isfinite(v):return None
        return v
    tmp=p.with_suffix('.part'+str(os.getpid()))
    with tmp.open('w',encoding='utf-8-sig',newline='') as f:
        t=csv.DictWriter(f,cols,lineterminator='\n')
        t.writeheader()
        for row in rows:t.writerow({k:flat(v) for k,v in row.items()})
    replace_ready(tmp,p)
def cread(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def mean(x):return float(np.mean(x))
def file_digest(d):
    return {p.name:sha(p) for p in sorted(d.iterdir()) if p.is_file() and not p.name.startswith('basis') and p.suffix not in ('.json','.part')}
