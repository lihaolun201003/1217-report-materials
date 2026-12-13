"""RSoft_7um_1310nm_OpticalDB_v3.0
Exact finite-support optical catalogue. No extrapolation of local losses.
Python 3.10+, standard library only. All lengths specified explicitly.
"""
import csv,hashlib,json,math
from pathlib import Path
from functools import lru_cache
from numbers import Real,Integral

VERSION='RSoft_7um_1310nm_OpticalDB_v3.0'
DATA=Path(__file__).parent
PARAMETERS={'wavelength_nm':1310.,'core_width_um':7.,'core_height_um':7.,
            'core_index':1.5065,'cladding_index':1.5,'frame':'parallel_transport',
            'launch':'fundamental','profile':'step_index','polarization':'scalar'}
SCOPES=('fund','guided')

def identity(obj):
    raw=json.dumps(obj,sort_keys=True,allow_nan=False,separators=(',',':')).encode()
    return hashlib.sha256(raw).hexdigest()

def _number(x):
    try:return isinstance(x,Real) and not isinstance(x,bool) and math.isfinite(x)
    except (OverflowError,TypeError,ValueError):return False
def verify_release():
    """Check the self-contained optical data files against the release record."""
    with (DATA/'release.json').open(encoding='utf-8-sig') as f:m=json.load(f)
    if m['name']!=VERSION or m['parameters']!=PARAMETERS or m['alpha_db_cm']!=.05 or identity(m['sha256'])!=m['release_id']:
        raise ValueError('inconsistent release header')
    if set(m['sha256'])!={'library.csv','frozen_crossings.csv','optical_model.py'}:
        raise ValueError('incomplete release records')
    for name,digest in m['sha256'].items():
        h=hashlib.sha256()
        with (DATA/name).open('rb') as f:
            for block in iter(lambda:f.read(1048576),b''):h.update(block)
        if h.hexdigest()!=digest:raise ValueError('mismatched release file '+name)
    _catalog.cache_clear();_frozen.cache_clear()
    if len(_catalog()[0])!=m['records'] or len(_frozen())!=m['directed_route_aggregates']:
        raise ValueError('inconsistent count')
    return m['release_id']
def planar_key(sequence):
    """Maximal contiguous planar arcs (L_mm,kappa_per_mm), after like-curvature merges."""
    merged=[]
    for l,k in sequence:
        if not _number(l) or not _number(k) or l<=0 or k==0:raise ValueError('invalid arc')
        if merged and abs(k-merged[-1][1])<1e-13:merged[-1][0]+=l
        else:merged.append([l,k])
    if not merged:raise ValueError('empty planar group')
    return tuple((round(l,9),round(k*math.copysign(1,merged[0][1]),12)) for l,k in merged)

def _unsupported(reason,scope):
    return dict(version=VERSION,scope=scope,status='out_of_domain',value_db=None,
                lower_db=None,upper_db=None,reason=reason)
def _legal(conditions):
    for k,v in conditions.items():
        if k not in PARAMETERS:return False
        if isinstance(PARAMETERS[k],str):
            if not isinstance(v,str) or v!=PARAMETERS[k]:return False
        elif not _number(v) or v!=PARAMETERS[k]:return False
    return True
def _rows(name):
    with (DATA/name).open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
@lru_cache(maxsize=1)
def _catalog():
    by={};arcs={}
    for row in _rows('library.csv'):
        i=row['id']
        if i in by:raise ValueError('duplicate '+i)
        by[i]=row
        if row['kind']=='planar_block':
            k=tuple(tuple(p) for p in json.loads(row['sequence_mm']))
            if k in arcs:raise ValueError('duplicate planar sequence')
            arcs[k]=i
    return by,arcs
@lru_cache(maxsize=1)
def _frozen():
    result={}
    for x in _rows('frozen_crossings.csv'):
        key=x['board'],int(x['route_id'])
        if key in result or not 1<=key[1]<=1024:
            raise ValueError('invalid frozen crossing index')
        result[key]=x
    return result
def _query(row,scope):
    if not isinstance(scope,str) or scope not in SCOPES:return _unsupported('only fundamental or three scalar spatial modes',scope)
    if not row or not row.get(scope+'_db'):return _unsupported('no matching geometry with a finite budget',scope)
    values=[float(row[scope+k]) for k in ['_db','_lo_db','_hi_db']]
    if not (all(map(math.isfinite,values)) and values[1]<=values[0]<=values[2]):raise ValueError('invalid catalogue')
    return dict(version=VERSION,id=row['id'],scope=scope,value_db=values[0],lower_db=values[1],
                upper_db=values[2],kind=row['kind'],status=row[scope+'_status'],method=row['method'],
                applies_to=row['support'],source=row.get('source',''))
def lookup(i,scope='fund',**conditions):
    if not _legal(conditions):return _unsupported('unsupported boundary or material',scope)
    if not isinstance(i,str):return _unsupported('expected a component identifier',scope)
    return _query(_catalog()[0].get(i),scope)
def spatial_loss(part_or_id,scope='fund',**conditions):
    """A full routing part including every internal line, arc, pose and height."""
    if isinstance(part_or_id,dict):
        if part_or_id.get('kind') not in ('through_ramp','long_ramp','skew_turn'):
            return _unsupported('expected one complete spatial part',scope)
        try:i=identity(part_or_id)[:20]
        except (TypeError,ValueError,OverflowError):return _unsupported('malformed or nonfinite part',scope)
    elif isinstance(part_or_id,str):i=part_or_id
    else:return _unsupported('expected a part dictionary or identifier',scope)
    row=_catalog()[0].get(i)
    if row is None or row['kind'] not in ('through_ramp','long_ramp','skew_turn'):
        return _unsupported('not an exact spatial catalogue entry',scope)
    if isinstance(part_or_id,dict) and row['geometry_sha256']!=identity(part_or_id):
        return _unsupported('full geometry hash differs',scope)
    return lookup(i,scope,**conditions)
def vertical_loss(height_um,radius_mm=15.,scope='fund',**conditions):
    if (not _number(height_um) or not _number(radius_mm) or abs(radius_mm-15.)>1.e-8 or
            abs(height_um-round(height_um))>1.e-5):
        return _unsupported('outside complete R15 double-arc calibration',scope)
    return lookup('V'+str(abs(round(height_um))),scope,**conditions)
def planar_loss(sequence_mm,scope='fund',**conditions):
    try:k=planar_key(sequence_mm)
    except (ValueError,TypeError,OverflowError):return _unsupported('malformed planar sequence',scope)
    return lookup(_catalog()[1].get(k),scope,**conditions)
def frozen_crossing_loss(board,route_id,scope='fund',*,route_hash=None,**conditions):
    """Only the directed crossings of this exact frozen route on this frozen board."""
    if not _legal(conditions):return _unsupported('unsupported boundary or material',scope)
    if not isinstance(board,str) or not isinstance(route_id,Integral) or isinstance(route_id,bool):
        return _unsupported('expected a board name and integer route number',scope)
    row=_frozen().get((board,route_id))
    if route_hash is not None and (not row or row['route_hash']!=route_hash):
        return _unsupported('geometry does not match frozen route',scope)
    return _query(row,scope)
def propagation_loss(length_mm,alpha_db_per_cm=.05):
    if not all(_number(v) and v>=0 for v in (length_mm,alpha_db_per_cm)):raise ValueError('invalid propagation input')
    q=length_mm*.1*alpha_db_per_cm
    if not math.isfinite(q):raise ValueError('nonfinite propagation output')
    return q
def crosstalk(*args,**kwargs):
    return dict(version=VERSION,absolute_power=None,status='unresolved',reason='see separate pair masks and stress scenarios')


def query(record):
    """One JSON-compatible request. op selects a named function, never arbitrary code."""
    if not isinstance(record,dict):
        return _unsupported('expected an object',None)
    params=dict(record)
    op=params.pop('op',None)
    functions={'lookup':lookup,'spatial':spatial_loss,'vertical':vertical_loss,
               'planar':planar_loss,'frozen_crossings':frozen_crossing_loss}
    if op=='crosstalk':return crosstalk()
    if op=='propagation':
        try:q=propagation_loss(**params)
        except (TypeError,ValueError,OverflowError):
            return _unsupported('invalid length or attenuation coefficient',None)
        return dict(version=VERSION,status='propagation_assumption',value_db=q)
    if not isinstance(op,str) or op not in functions:
        return _unsupported('unknown operation',None)
    try:return functions[op](**params)
    except (TypeError,OverflowError):
        return _unsupported('invalid query arguments',None)

def _strict(pairs):
    d={}
    for k,v in pairs:
        if k in d:raise ValueError('duplicate JSON key')
        d[k]=v
    return d

def _finite(token):
    x=float(token)
    if not math.isfinite(x):raise ValueError('non-finite number')
    return x

def main():
    """Validate release before reading JSON Lines. Nonzero exit for any unavailable result."""
    import argparse,sys,contextlib
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--verify',action='store_true',help='verify the local release and print its identifier')
    ap.add_argument('file',nargs='?',default='-',help='path to UTF-8 JSONL requests, default stdin')
    args=ap.parse_args()
    release=verify_release()
    if args.verify:
        print(release)
        return 0
    errors=0
    cm=contextlib.nullcontext(sys.stdin) if args.file=='-' else open(args.file,encoding='utf-8-sig')
    with cm as stream:
        for line_no,line in enumerate(stream,1):
            if not line.strip():continue
            try:
                item=json.loads(line.lstrip('\ufeff'),object_pairs_hook=_strict,
                                parse_float=_finite,parse_constant=_finite)
            except (ValueError,OverflowError,RecursionError):
                r=_unsupported('invalid JSON or non-finite number',None)
            else:
                try:r=query(item)
                except RecursionError:r=_unsupported('excess nesting',None)
            if r.get('value_db') is None:errors+=1
            print(json.dumps(dict(line=line_no,release=release,**r),ensure_ascii=True,allow_nan=False))
    return 2 if errors else 0

if __name__=='__main__':raise SystemExit(main())

