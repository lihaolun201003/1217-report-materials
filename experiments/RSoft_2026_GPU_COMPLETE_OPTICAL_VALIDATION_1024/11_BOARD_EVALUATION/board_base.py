"""Shared paths and validated scientific I/O. Does not mutate any frozen source."""
from __future__ import annotations
import csv,gzip,hashlib,json,math,os,sys
from pathlib import Path
sys.dont_write_bytecode=True
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
HERE=Path(__file__).resolve().parent
NEW=HERE.parent
PROJ=NEW.parent
EXP=Path(os.environ.get('BOARD_SOURCE_EXPERIMENTS',Path.home()/'HISTORICAL_ROOT/1217-report-materials/experiments')).resolve()
V=EXP/'RSoft_SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024'
MILP=V/'11_loss_aware_milp'
DB=V/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
OLDXT=V/'10_crosstalk_validation'
RAWOLD=Path(os.environ.get('BOARD_SOURCE_RAW',Path.home()/'sp3d_1212')).resolve()
SCRIPTS=V/'scripts'
os.environ['SP3D']=str(HERE/'scratch')  # import-time path redirection for any historical modules
sys.path.insert(0,str(SCRIPTS))
from common import sha,uid,jread,cwrite,jwrite,cread
BOARDS={
    'G4':PROJ/'OpticalWaveguideRouter2D/experiments/COLD_START_20_HEIGHT_1024/10_best_valid/routes_l3d.json',
    'variable_radius':PROJ/'1217-report-materials/experiments/variable_bend_radius_1024/routes_l3d.json',
    'Z8204':PROJ/'experiments/zero_crossing_1024/result/routes_l3d.json',
    'Z2188':PROJ/'experiments/direct_8204/study/A/result/control/routes_ramp.json',
    'Z2177':PROJ/'experiments/direct_8204/study/A/target/routes_ramp.json',
    'Z1778':PROJ/'experiments/optimize_1024/result/routes_ramp.json',
    **{k:MILP/k/'routes_ramp.json' for k in ('O1','O2','O3','O6')},
    'R4':MILP/'robust32/R4/routes_ramp.json'
}
ALIAS=MILP/'O0/routes_ramp.json'
PRIORITY={
    'Z1778':[(178,391),(323,197),(312,324),(530,666),(741,713),(396,393)],
    'Z2177':[(367,196),(196,367),(637,452)],
    'O2':[(178,391),(323,197),(741,713),(387,396),(396,387)]
}
JOB=HERE/'jobs'
def source_name(f):
    f=Path(f).resolve()
    for tag,root in [('V3',V),('EXP',EXP),('PROJ',PROJ),('RAW',RAWOLD)]:
        if f.is_relative_to(root):return tag+'/'+f.relative_to(root).as_posix()
    raise ValueError(f)
def manifest(paths):
    return [dict(path=source_name(f),bytes=Path(f).stat().st_size,sha256=sha(f)) for f in dict.fromkeys(paths)]
def read_rules():
    f=PROJ/'experiments/zero_crossing_1024/result/process_rules.json'
    r=jread(f)
    assert (r['min_bend_radius_mm'],r['min_layer_pitch_mm'],r['min_3d_clearance_mm'],r['same_layer_2d_clearance_mm'])==(15,.05,.05,.08)
    assert len(r['plane_heights_mm'])==20
    return f,r
def load(tag):
    ff=BOARDS[tag]
    if tag in ('O1','O2','O3','O6','R4'):
        validation=jread(ff.parent/'validation.json')
        assert sha(ff)==validation['board_sha256']
    if tag=='Z1778': assert sha(ff)==sha(ALIAS)
    c=jread(ff)
    assert c.get('units','mm')=='mm'
    routes=sorted(c['routes'],key=lambda r:r['route_id'])
    assert [r['route_id'] for r in routes]==list(range(1,1025))
    return routes
def archive_id(tag,r):
    if tag not in ('G4','variable_radius'):return uid(r)
    # Geometrically equivalent V3 archived log retained fields only.
    parts=[dict(kind='flat',z_mm=q['z_mm'],primitives=q['primitives']) if q['kind']=='flat' else q for q in r['parts']]
    return uid(dict(route_id=r['route_id'],parts=parts))
def db(x):
    return 10*math.log10(x) if math.isfinite(x) and x>0 else None
def feed(group,jobs):
    """Write a batch atomically. A submitted job specification is immutable."""
    rows=[]
    for rec in jobs:
        stem,script,params,expects,resources=rec
        cwd=JOB/stem
        cwd.mkdir(parents=True,exist_ok=True)
        sub=dict(id='board_'+stem,lane='num',cmd=['python','-B','../../'+script,*params],
                 cwd=cwd.relative_to(NEW).as_posix(),expects=expects,priority=30,ram=425,
                 threads=1,timeout=14400,deps=[])
        sub.update(resources)
        rows.append(json.dumps(sub,ensure_ascii=False,allow_nan=False))
    path=HERE/(group+'.queue.jsonl')
    s='\n'.join(rows)+'\n'
    if path.exists():
        assert s==path.read_text(encoding='utf-8'),path
    else:
        tmp=path.with_suffix('.part')
        tmp.write_text(s,encoding='utf-8',newline='\n')
        os.replace(tmp,path)
    return len(jobs)
