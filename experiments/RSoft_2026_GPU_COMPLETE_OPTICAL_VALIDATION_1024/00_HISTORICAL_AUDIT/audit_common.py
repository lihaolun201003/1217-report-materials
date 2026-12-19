"""Shared read-only inputs and isolated writable audit paths. No optical runs."""
from pathlib import Path
from collections import Counter, defaultdict
import os, io, csv, gzip, json, hashlib, datetime, sys, re, math, statistics
csv.field_size_limit(128*1024*1024)
D = Path(__file__).resolve().parent
WORK = D.parents[1]
HOME = Path.home()
EX = Path(os.environ.get('HISTORY_EXPERIMENTS',HOME/'HISTORICAL_ROOT/1217-report-materials/experiments'))
S = EX/'RSoft_SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024'
RAW = Path(os.environ.get('HISTORY_RAW',HOME/'sp3d_1212'))
C = EX/'RSoft_CROSSING_ANGLE_CONVERGENCE'
F = WORK/'experiments/RSoft_FINAL'
PHASES = {1: WORK/'仿真/RSoft_OPTICAL_VALIDATION_1024', **{i: WORK/f'experiments/RSoft_OPTICAL_VALIDATION_PHASE{i}' for i in range(2,5)}, 5: WORK/'1217-report-materials/experiments/RSoft_OPTICAL_VALIDATION_PHASE5'}
P = PHASES[5]
CPATH = lambda num: HOME/f'rsoft-crossing-p{num}/experiments'/C.name
CR = {'p0': HOME/'rsoft-crossing-p0-native','p1':CPATH(1)/'03_fullwave_angle_sweep/_p1_generated','p2':CPATH(2)/'02_beamprop_angle_sweep/native_local','p3':CPATH(3)/'05_grid_shift_rotation/_p3_native','p3-prepared':CPATH(3)/'05_grid_shift_rotation/prepared','p4-prepared':CPATH(4)/'07_solver_comparison/prepared'}
def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def jread(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def jwrite(fn,obj):
    if Path(fn).is_absolute() or '..' in Path(fn).parts: raise ValueError(fn)
    target = D/fn
    target.parent.mkdir(exist_ok=True,parents=True)
    tmp=target.with_suffix('.tmp'+str(os.getpid()))
    tmp.write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2,default=str)+'\n',encoding='utf-8')
    os.replace(tmp,target)
def rows(p):
    with (gzip.open if str(p).endswith('.gz') else open)(p,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)
def cread(p):
    return list(rows(p))
def flat(v):
    return json.dumps(v,ensure_ascii=False,separators=(',',':'),allow_nan=False) if isinstance(v,(dict,tuple,list)) else v
def cwrite(fn,data,fields=None):
    if Path(fn).is_absolute() or '..' in Path(fn).parts: raise ValueError(fn)
    target = D/fn
    target.parent.mkdir(exist_ok=True,parents=True)
    if fields is None:
        data=list(data)
        fields=list(dict.fromkeys(k for r in data for k in r))
    tmp=target.with_suffix('.tmp'+str(os.getpid()))
    with (gzip.open if fn.endswith('.gz') else open)(tmp,'wt',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fields,lineterminator='\n')
        w.writeheader()
        for row in data:w.writerow({k:flat(v) for k,v in row.items()})
    os.replace(tmp,target)
def sha(x):
    if isinstance(x,bytes): return hashlib.sha256(x).hexdigest()
    h=hashlib.sha256()
    with Path(x).open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
    return h.hexdigest()
def uid(v):
    return sha(json.dumps(v,sort_keys=True,separators=(',',':'),allow_nan=False).encode('utf-8'))
def asbool(v): return str(v).strip().lower() in ('1','true','yes')
def write_text(fn,text):
    if Path(fn).is_absolute() or '..' in Path(fn).parts: raise ValueError(fn)
    target=D/fn
    target.parent.mkdir(exist_ok=True,parents=True)
    target.write_text(text.rstrip()+'\n',encoding='utf-8',newline='\n')

