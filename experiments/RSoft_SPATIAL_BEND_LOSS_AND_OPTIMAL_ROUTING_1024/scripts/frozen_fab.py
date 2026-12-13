"""Aggregate only process observations on disk. No propagation, sampling or imputation.
With --extract, read the local independent-field cache. Without it, use the published
block observations. Report missing whole routes and suppress incomplete board statistics.
"""
from engineer import *
from board import require_accepted,budget
from opt_compare import CORE,CHECK,M

EXTRA=['R0','R1','R2','R3']
TAGS=['Z1778',*CORE,*CHECK,*EXTRA,'P1779','Q1779']
def extract():
    from process_stress import scenarios,location,valid
    out=[];missing=[]
    for label in ['priority','library','check']:
        for j,v in scenarios(label):
            if not valid(j):
                missing.append(dict(**v,status='excluded_incomplete_at_stop'))
                continue
            p=location(j)/'result.json';q=jread(p)
            c=S/'field'/j['id']/v['base']/'result.json'
            b=jread(c)
            assert abs(q['sample']['length_um']-2*j['options']['lead']-1000*v['length_mm'])<1.e-5
            row=dict(**v,change_in_propagation_db=(v['length_mm']-v['nominal_mm'])*.005,
                     trial_sha256=sha(p),matched_sha256=sha(c),beta0=q['sample']['neff'][0],beta1=q['sample']['neff'][1])
            for scope in T:
                k=scope+'_db'
                assert math.isfinite(q[k]) and math.isfinite(b[k])
                row.update({k:q[k],'nominal_'+k:b[k],'change_'+k:q[k]-b[k]})
            out.append(row)
    by={(r['id'],r['base'],r['scenario']):r for r in out}
    assert len(out)==len(by) and len(out)+len(missing)==1100
    checks=[]
    for r in out:
        if r['base']!='F':continue
        case=r['scenario'].replace('_refined','')
        compare='F' if case!=r['scenario'] else 'M'
        base=by[r['id'],compare,case]
        checks.append(dict(id=r['id'],scenario=r['scenario'],comparison='subdivision' if compare=='F' else 'grid',
             delta_length_um=(r['length_mm']-base['length_mm'])*1e3,
             delta_response_fund_db=r['change_fund_db']-base['change_fund_db'],
             delta_response_guided_db=r['change_guided_db']-base['change_guided_db']))
    cwrite(OUTDIR/'change_in_blocks.csv',out)
    cwrite(OUTDIR/'excluded.csv',missing)
    cwrite(OUTDIR/'process_checks.csv',checks)
    print(len(out),'complete blocks',len(missing),'excluded',len(checks),'checks')

def read_available():
    nominal={};changed={}
    for r in cread(NR/'planar_blocks.csv'):
        if r['tier']=='M':
            k=r['group_id'];assert k not in nominal
            nominal[k]=tuple(float(r[s+'_db']) for s in T)
    assert len(nominal)==13414
    def check(r):
        k=r['id'];name=r['scenario']
        assert (name,k) not in changed
        w=tuple(float(r[s+'_db']) for s in T)
        for j,s in enumerate(T):assert abs(w[j]-nominal[k][j]-float(r['change_'+s+'_db']))<1.e-10
        assert np.isfinite(w).all()
        changed[name,k]=w
    with gzip.open(OUTDIR/'planar_response.csv.gz','rt',encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            assert not r['scenario'].startswith('pitch')
            check(r)
    domain={r['group_id'] for r in cread(G/'planar_domains.csv') if int(r['LIB'] or 0)>0}
    full={(s,k) for s in TEST if not s.startswith('pitch') for k in domain}
    assert len(domain)==10238 and full>=changed.keys()
    absent=full-changed.keys()
    cwrite(DEST/'block_coverage.csv',[dict(scenario=s,expected_planar=len(domain),
         invariant_horizontal=s.startswith('pitch'),excluded_planar=sum((s,k) in absent for k in domain),
         expected_nonplanar=98,excluded_nonplanar=sum(r['scenario']==s and r['base']=='M' for r in cread(OUTDIR/'excluded.csv'))) for s in TEST])
    for r in cread(OUTDIR/'change_in_blocks.csv'):
        if r['base']!='M':continue
        k=r['id'];v=tuple(float(r['nominal_'+s+'_db']) for s in T)
        assert v==nominal.setdefault(k,v)
        check(r)
    missing=absent|{(r['scenario'],r['id']) for r in cread(OUTDIR/'excluded.csv') if r['base']=='M'}
    assert len(changed)+len(missing)==10238*8+980 and changed.keys().isdisjoint(missing)
    return nominal,changed,missing

def run():
    gate=require_accepted()
    p,design=geometry()
    nominal,changed,missing=read_available()
    lib,items=selected(TAGS)
    assert [v['route_hash'] for v in items['Z1778']]==[v['route_hash'] for v in items['O0']]
    unique={r['route_hash'] for group in items.values() for r in group}
    base={(k,sc):budget(lib[k],sc)['total_db'] for k in unique for sc in T}
    summaries=[];coverage=[];affine=[];factor=[]
    @lru_cache(None)
    def scored(key,name):
        q=lib[key]
        pl,vs,sp=groups(q)
        misses=tuple(sorted(k for k in pl+vs+sp if (name,k) in missing))
        if misses:return None,misses
        return compute(q,name,p,design,nominal,changed),()
    for tag,items0 in {**items,'LIB':list(lib.values())}.items():
        for name in [*AFFINE,'width_minus']:
            z=[deformed(q,name,p,design) for q in items0]
            affine.append(dict(tag=tag,setting=name if name in AFFINE else 'nominal',n=len(z),
              mean_length_mm=mean([r['length_mm'] for r in z]),mean_change_propagation_db=mean([r['change_propagation_db'] for r in z]),
              min_radius_mm=min(v['min_radius_mm'] for v in z if v['min_radius_mm'] is not None),
              max_slope=max(v['slope_max'] for v in z),n_routes_below_15mm=sum(r['below_15mm'] for r in z)))
        if tag=='LIB':continue
        payload=[]
        for name in TEST:
            by=[];miss=[];no=Counter()
            for q in items0:
                key=q['route_hash']
                result,gaps=scored(key,name)
                if gaps:
                    miss.append(q['route_id']);no.update(gaps)
                    continue
                for val in result:
                    x=base[key,val['scope']]
                    by.append(dict(board=tag,**val,nominal_v3_db=x,v3_plus_delta_db=x+val['change_M_db']))
            assert len(by)==2*(1024-len(miss))
            coverage.append(dict(board=tag,scenario=name,complete_routes=len(by)//2,omitted_routes=len(miss),
                   excluded_route_ids=miss,missing_ids=dict(no),full_board_reported=not miss))
            if not miss:
                summaries.extend(summary(by))
            payload+=by
        if tag in CORE+EXTRA:
            path=DEST/(tag+'_trial.csv.gz')
            compressed(path,list(payload[0]),(list(r.values()) for r in payload))
        print(tag,[r['complete_routes'] for r in coverage if r['board']==tag],flush=True)
    for tag in TAGS:
        for scope in T:
            obs={r['scenario']:r for r in summaries if (r['board'],r['scope'])==(tag,scope)}
            for feature in ('width','contrast','lambda','pitch','xy'):
                l,h=[obs.get(feature+'_'+k) for k in ('minus','plus')]
                if not l or not h:continue
                factor.append(dict(board=tag,scope=scope,variable=feature,minus_db=l['mean_change_db'],plus_db=h['mean_change_db'],
                   half_range_db=.5*(h['mean_change_db']-l['mean_change_db']),even_change_db=.5*(h['mean_change_db']+l['mean_change_db']),
                   largest_abs_route_change_db=max(l['worst_abs_change_db'],h['worst_abs_change_db'])))
    cwrite(DEST/'process_board_summary.csv',summaries)
    cwrite(DEST/'sensitivity_by_factor.csv',factor)
    cwrite(DEST/'process_coverage.csv',coverage)
    cwrite(DEST/'affine_geometry.csv',affine)
    sources=[*FILES,OUTDIR/'change_in_blocks.csv',OUTDIR/'excluded.csv',OUTDIR/'planar_response.csv.gz',NR/'planar_blocks.csv',
             ROOT/'01_geometry_extraction/route_recipes.csv.gz',*[M/t/'validation.json' for t in TAGS[1:]]]
    jwrite(DEST/'identity.json',dict(release=gate['release'],boards=TAGS,grid='independent scalar M',
           reported_full_board_scenarios=len(summaries)//2,requested_full_board_scenarios=len(coverage),
           method='Signed paired M changes, fixed route identities. Full-board values require 1024 matched routes. Hypothetical one-factor tests only.',
           inputs={a.relative_to(ROOT).as_posix():sha(a) for a in sources}))
if __name__=='__main__':
    if '--extract' in sys.argv:extract()
    run()
