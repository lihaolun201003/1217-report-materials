"""Read-only inputs. New native jobs, caches and QA live outside the release."""
import os,sys,hashlib,json,re,io
from pathlib import Path
sys.dont_write_bytecode=True
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
CODE=Path(__file__).resolve().parent
ROOT=CODE.parent
PROJ=Path(os.environ.get('XT_PROJECT',str(ROOT.parent))).resolve()
EXP=PROJ/'RSoft_2026_GPU_COMPLETE_OPTICAL_VALIDATION_1024'
P0=EXP/'02_POWER_NORMALIZATION'
CROSS=EXP/'03_DIRECTIONAL_CROSSTALK'
COUPLE=EXP/'04_INTERLAYER_COUPLING'
REAL=EXP/'05_REAL_3D_PROXIMITY'
ANGLE=EXP/'08_CROSSING_ANGLE_RESEARCH'
BOARD=EXP/'11_BOARD_EVALUATION'
J=BOARD/'jobs'
MODES=Path(os.environ.get('XT_MODES',PROJ/'仿真/RSoft_OPTICAL_VALIDATION_1024/01_mode_analysis/g0.25_p24/c97c680e237423a7/attempt-1796043080820355800'))
OLD=Path(os.environ.get("XT_SP3D",Path.home()/'.codex/worktrees/sp3d/1217-report-materials/experiments/RSoft_SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024'))
WORK=Path(os.environ.get("XT_SCRATCH",Path.home()/'Documents/ChatGPT/Graduation Project 2/xt_work')).resolve()
NATIVE=WORK/'native'
CACHE=WORK/'cache'
DBDIR=ROOT/'database'
FIG=ROOT/'figures'
DB=DBDIR/'XT_1024.sqlite'
SUMMARY=ROOT/'串扰结果汇总.csv'
REPORT=ROOT/'1024通道三维光波导串扰研究报告.pdf'
for path in [NATIVE,CACHE,DBDIR,FIG]:
    path.mkdir(exist_ok=True,parents=True)
FOCUS=['G4','Z2177','Z1778','O2']
def sha(b):return hashlib.sha256(b).hexdigest()
def rel(p):
    p=Path(p).resolve()
    for name,base in [('EXP',EXP),('RELEASE',ROOT),('WORK',WORK),('PROJ',PROJ),('SP3D',OLD),('MODES',MODES)]:
        if p.is_relative_to(base):return name+'/'+p.relative_to(base).as_posix()
    return str(p)
def resolve(p):
    key,sep,name=p.partition('/')
    base={'EXP':EXP,'RELEASE':ROOT,'WORK':WORK,'PROJ':PROJ,'SP3D':OLD,'MODES':MODES}.get(key)
    return base/name if base else Path(p)
def obj(p):return json.loads(Path(p).read_text('utf-8-sig'))
def atomic(p,data):
    p=Path(p);tmp=p.with_name(p.name+f'.{os.getpid()}.tmp')
    tmp.write_bytes(data);tmp.replace(p)
def save(p,v):
    def cast(x):
        if isinstance(x,(Path,)):return str(x)
        if hasattr(x,'tolist'):return x.tolist()
        raise TypeError(type(x))
    atomic(p,json.dumps(v,ensure_ascii=False,indent=1,allow_nan=False,default=cast).encode())
def db(x):
    return float(10*np.log10(x)) if x is not None and x>0 and np.isfinite(x) else None
def lin(x):return np.power(10.,np.asarray(x)/10.)
def dba(x):
    x=np.asarray(x,dtype=float)
    return 10*np.log10(x,where=x>0,out=np.full_like(x,np.nan))
def complex2(z):
    z=np.array(z)
    return np.stack([z.real,z.imag],axis=-1).tolist()
def un(z):
    z=np.asarray(z);return z[...,0]+1j*z[...,1]
def require(cond,why):
    if not cond:raise ValueError(why)
def tracked(file,book,expected=None):
    file=Path(file);data=file.read_bytes();h=sha(data)
    if expected:require(h==expected,f'input changed {file}')
    book[rel(file)]={'sha256':h,'bytes':len(data),'mtime_ns':file.stat().st_mtime_ns}
    return data
def quick_check(book):
    for name,x in book.items():
        p=resolve(name)
        if not p.is_file():return False
        st=p.stat()
        if st.st_size!=x['bytes']:return False
        if st.st_mtime_ns!=x['mtime_ns'] and sha(p.read_bytes())!=x['sha256']:return False
    return True

