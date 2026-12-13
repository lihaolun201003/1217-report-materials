"""G3 interchange test, without changing any legacy validation rules.

Use the 20-plane profile, archived native validator, and a geometry-only,
lossless interchange sequence for parts that cannot be encoded as native G3.
No template change, curve fitting, height snapping or reassignment of ports.
"""
from spatial import *
import gzip,copy
SNAP=EX/'LOSS_AWARE_NATIVE_3D_ROUTING_1024'/'01_optical_model'/'source_snapshot'/'router'
sys.path.insert(0,str(SNAP))
from four_side_1024.fanout1024.coldstart20 import paths20 as PH
# Ensure that importing the unmodified bootstrap cannot create historical folders.
PH.ALL_STAGE_DIRS=tuple(S/'native_compat'/d.name for d in PH.ALL_STAGE_DIRS)
PH.ENV_PATHS={k:S/'native_compat'/k for k in PH.ENV_PATHS}
from four_side_1024.fanout1024.coldstart20 import bootstrap as BST
from four_side_1024.fanout1024.native3d import validate_native3d as VAL,route_model as RM,common as NC
from four_side_1024.fsd25d import path3d as P
planes=VAL._model_planes(); model=VAL._build_model(planes); endpoints=VAL.C.endpoints()
assert len(planes)==20 and len(endpoints)==2048
import argparse
OUT=ROOT/'12_robustness'/'G3'
MILP=ROOT/'11_loss_aware_milp'
def pack(p,d):
    p.parent.mkdir(parents=True,exist_ok=True)
    buf=json.dumps(d,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()
    with p.open('wb') as f:
        with gzip.GzipFile(filename='',fileobj=f,mode='wb',compresslevel=7,mtime=0) as fh:fh.write(buf)
    with gzip.open(p,'rt',encoding='utf-8') as f: t=json.load(f)
    assert d==t
    return t

def complete(r):
    """Only calculate missing metadata. Never replace a curve or a flat."""
    a=copy.deepcopy(r)
    parts=a['parts']; n=sum(t['kind']=='transition' for t in parts)
    assert all(t['kind'] in ('flat','transition') for t in parts)
    a.update(n_transitions=n,needs_transition=bool(n),direct=not n,native_3d=n>2)
    a=RM.tag_parts(a)
    for t in a['parts']:
        if t['kind']=='flat':
            t.update(layer_id=1 if t['tag']=='lead' else NC.plane_of_z(t['z_mm']),
                     length_mm=NC.chain_length(t['primitives']))
        else:
            g=P.make_transition(t['start'],t['direction'],t['z0'],t['z1'],t['radius_mm'])
            assert math.dist(g['end'],t['end'])<1e-7
            for k,v in g.items():t.setdefault(k,v)
    a=NC.rebuild_route_metadata(a)
    assert abs(a['start_z_mm']-r['start_z_mm'])<1e-8 and abs(a['end_z_mm']-r['end_z_mm'])<1e-8
    # Pair a return excursion only if its endpoints really agree.
    used=set(); excursions=[]
    for k in range(3,len(parts)-3,2):
        if k in used or k+2>=len(parts)-2:continue
        t,m,u=parts[k:k+3]
        if not(t['kind']==u['kind']=='transition' and m['kind']=='flat'):continue
        if max(abs(t['z0']-u['z1']),abs(t['z1']-u['z0']),abs(m['z_mm']-t['z1']))<1e-8:
            excursions.append(dict(up_part_index=k,middle_part_index=k+1,down_part_index=k+2,from_z=t['z0'],to_z=t['z1']))
            used.update([k,k+2])
    a['excursions']=excursions
    if n:a.update(lead_source_mm=part_length(parts[0]),lead_target_mm=part_length(parts[-1]))
    assert abs(sum(map(part_length,parts))-a['length_mm'])<1e-7
    return a

def check(rr):
    checks=[VAL.check_structure(rr,model,endpoints),VAL.check_native_metadata(rr,model,{}),
            VAL.check_radius(rr),VAL.check_glass(rr)]
    bad=defaultdict(set)
    for ck in checks:
        for x in ck['violations']:
            bad[int(x['route_id'])].add(x['kind'])
    for r in rr:
        for msg in RM.structure_errors(r)+RM.route_metadata_errors(r):
            bad[r['route_id']].add('router.'+msg.split(':')[0])
    return bad,{c['name']:c['details']['violation_kinds'] for c in checks}

def interchange(r):
    out=dict(route_id=r['route_id'],source=r['source_endpoint'],target=r['target_endpoint'],
             digest=uid(r),parts=[])
    for j,t in enumerate(r['parts']):
        curves=[]
        for prim in unpack(t):
            a=dict(start=prim['start'],end=prim['end'],type='L')
            if 'center' in prim:
                c=prim['center']
                n=prim.get('axis')
                if n is None:n=unit(np.cross(np.subtract(a['start'],c),np.subtract(a['end'],c))).tolist()
                a.update(type='A',center=c,normal=n,R=prim['radius_mm'],radians=prim['sweep_rad'])
            curves.append(a)
        out['parts'].append(dict(origin=t['kind'],curves=curves))
    return out

def decoded(r):
    for part in r['parts']:
        for t in part['curves']:
            u=dict(start=t['start'],end=t['end'],kind='line3')
            if t['type']=='A':
                u.update(kind='arc3',center=t['center'],axis=t['normal'],radius_mm=t['R'],sweep_rad=t['radians'])
            else: assert t['type']=='L'
            yield u

def board(tag,export=True):
    src=BOARDS[tag] if tag in BOARDS else MILP/('robust32/R4' if tag=='R4' else tag)/'routes_ramp.json'
    rr=routes(src)
    if tag=='Z8204':
        test,_=check(rr)
        assert not test,sorted(test.items())[:2]
    bad=defaultdict(set); eligible=[]; rmetrics={}
    for r in rr:
        rid=r['route_id']; p=r['parts']
        ext=[u['kind'] for u in p if u['kind'] not in ('flat','transition')]
        rv=[v['radius'] for u in p for v in u.get('primitives',[]) if v['kind']=='arc' and abs(v['radius']-15)>1e-6]
        for k in ext:bad[rid].add('unsupported.'+k)
        if len(p)%2==0 or any((j%2==0)!=(u['kind']=='flat') for j,u in enumerate(p)):bad[rid].add('nonalternating')
        if not bad.get(rid):
            eligible.append(complete(r))
        if rv:bad[rid].add('non_R15_xy')
        rmetrics[rid]=dict(board=tag,route_id=rid,source_route_sha=uid(r),extended=len(ext),
                           non_R15_xy=len(rv),n_lifts=sum(u['kind']!='flat' for u in p))
    bad2,checks=check(eligible)
    for rid,msgs in bad2.items():bad[rid].update(msgs)
    convertible=[r for r in eligible if not bad.get(r['route_id'])]
    native=pack(OUT/(tag+'_native_subset.json.gz'),dict(
        scope='archived G3 route checks only, not a full-board certification',
        board=tag,units='mm',routes=convertible))
    test,_=check(native['routes'])
    assert not test
    for r in native['routes']:
        orig=rr[r['route_id']-1]
        assert [x for t in orig['parts'] for x in unpack(t)]==[x for t in r['parts'] for x in unpack(t)]
    full=dict(schema='SP3D.line_arc.v1',board=tag,unit='mm',source_sha=sha(src),routes=[interchange(r) for r in rr])
    recovered=pack(OUT/(tag+'_line_arc.json.gz'),full) if export else full
    for original,r in zip(rr,recovered['routes']):
        rid=r['route_id'];a=measure(decoded(r))
        stats=a['stats']
        delta=abs(stats['length_mm']-sum(map(part_length,original['parts'])))
        assert r['digest']==uid(original) and delta<1e-7
        assert min((t['radius_mm'] for t in a['analytic'] if t['radius_mm']),default=15)>=15-1e-7
        rmetrics[rid].update(advanced_ok=True,replay_length_error_mm=delta,total_line_arc=stats['n_lines']+stats['n_arcs'],
                             compatible=not bad.get(rid),reasons=sorted(bad.get(rid,[])))
    cwrite(OUT/(tag+'_routes.csv'),rmetrics.values())
    cnt=Counter(m for ms in bad.values() for m in ms)
    summary=dict(board=tag,source=src.relative_to(EX).as_posix(),source_sha=sha(src),
        native_parser_attempted=len(eligible),partial_compatible=len(convertible),unrepresentable=1024-len(convertible),
        full_G3_certified=False,original_structure_recheck=(tag=='Z8204'),extended_route_count=sum(x['extended']>0 for x in rmetrics.values()),
        non_R15_xy_route_count=sum(x['non_R15_xy']>0 for x in rmetrics.values()),
        reason_route_counts=dict(sorted(cnt.items())),legacy_checks=checks,advanced_line_arc=len(rr),
        max_replay_length_error_mm=max(v['replay_length_error_mm'] for v in rmetrics.values()),
        profile_sha=sha(SNAP/'four_side_1024/fanout1024/coldstart20/model20.py'),
        validator_sha=sha(SNAP/'four_side_1024/fanout1024/native3d/validate_native3d.py'))
    print(tag,len(eligible),len(convertible),cnt,flush=True)
    jwrite(OUT/(tag+'_summary.json'),summary)
    return summary

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('boards',nargs='*',default=['Z8204','Z1778','Z2177','Z2188','Z2015','Z2993'])
    for tag in parser.parse_args().boards:board(tag)
    cwrite(OUT/'compatibility.csv',[{k:v for k,v in jread(p).items() if k not in ['legacy_checks','source']} for p in sorted(OUT.glob('*_summary.json'))])

