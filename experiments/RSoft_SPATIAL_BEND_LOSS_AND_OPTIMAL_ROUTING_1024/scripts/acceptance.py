"""Offline release acceptance. No dispatch, field propagation or MILP solving.
Default checks evidence, selection arithmetic, hashes and scope. --full also
replays all numerical and integer checks using a temporary scratch location.
No generated file is placed in the release unless --record is requested.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip,hashlib,math,os,sys,io,time,tempfile,contextlib,json,argparse
sys.dont_write_bytecode=True
for field in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[field]='1'
ROOT=Path(__file__).resolve().parents[1];EX=ROOT.parent
MILP=ROOT/'11_loss_aware_milp'
AUD=ROOT/'evidence/audit'
FROZEN='2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624'
RID='e9629879503dfdd9ee49d91f2e7c95dfa7af3d15cdacd8f13f3315b8c0c18379'
DB=ROOT/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))
def rows(path):
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)
def digest(path):
    q=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):q.update(b)
    return q.hexdigest()
def same(base,pairs):
    for key,val in pairs.items():
        assert (base/key).resolve().is_relative_to(base.resolve()) and digest(base/key)==val,key
def scope():
    e=ROOT/'evidence';stop=read(e/'dispatch_audit.json')
    assert stop['sealed'] and stop['post_stop_launches']==0 and stop['finished_after_stop']==stop['native_at_stop']==15
    same(e,stop['sha256'])
    pending=list(rows(e/'frozen_jobs.csv'))
    assert len(pending)==1577 and Counter(v['state'] for v in pending)==stop['plan_states']
    assert sum(v['state']=='cancelled_unstarted' and v['reason']==stop['reason'] for v in pending)==947
    assert all(v['rc']=='0' for v in rows(e/'inflight_at_stop.csv'))
    native=list(rows(ROOT/'native_simulation_ledger.csv'))
    assert len(native)==2583 and max(v['start_utc'] for v in native)==stop['last_recorded_start']<=stop['freeze_utc']
    assert {v['attempt_dir'] for v in native if v['end_utc']>stop['freeze_utc']}=={v['attempt_dir'] for v in rows(e/'inflight_at_stop.csv')}
    for name in ('native','auxiliary'):
        info=read(e/(name+'_inventory.json'))
        assert info['final_snapshot'] and not info.get('changed_during_read')
        if name=='native':assert info['full_hash_readback'] and info['unsealed']==info['hash_issues']==0
    cert=read(ROOT/'optimality_certificate.json')
    assert len(cert['groups'])==74
    b=read(MILP/'basis.json')
    g=read(ROOT/'09_board_evaluation/optical_gate.json')
    db=read(DB/'release.json')
    assert g['verified_channels_Z1778']==1024 and g['utc']==b['gate_utc']<b['after_gate_utc']
    assert g['release']==db['release_id']==b['release']==cert['release']==RID
    assert db['baseline_sha256']==cert['verified_baseline_sha256']==digest(MILP/'O0/routes_ramp.json')==FROZEN
    assert digest(EX/'ZERO_CROSSING_1024/result/routes_ramp.json')==FROZEN
    same(DB,db['sha256']);same(ROOT,db['sources']);same(ROOT,g['sha256'])
    for q in [cert,*cert['groups'].values()]:same(EX,q['files'])
    m=read(AUD/'native_index.json')
    assert m['paired']['n']==619 and m['supplement']['n']==10 and not m['supplement']['input_to_release']
    assert len(list(rows(ROOT/'per_route_loss.csv')))==24576
    assert len(list(rows(ROOT/'model_validation.csv')))==72
    assert len(list(rows(ROOT/'crosstalk_coverage.csv')))==27
    assert all(v['direct_native_resolved']=='0' and not v['direct_native_worst_db'] for v in rows(ROOT/'crosstalk_coverage.csv'))
    assert all(r['output_state']!='待核对' and r['sha256']==digest(ROOT/r['evidence']) for r in rows(ROOT/'EXPERIMENT_STATUS.csv'))
    assert len(list(rows(ROOT/'13_figures/index.csv')))==49
    for v in rows(ROOT/'13_figures/index.csv'):
        for k in ('vector','image','source'):assert digest(ROOT/v[k])==v[k+'_sha256']
    redraw=read(AUD/'figure_replay.json')
    same(ROOT,redraw['inputs'])
    assert redraw['summary']['figures']==redraw['summary']['equal_decoded_source']==49
    assert all(redraw['auxiliary_csv_equal'].values())
    for t in rows(e/'relative_opt_logs.csv'):
        assert t['published_sha256']==digest(ROOT/t['published']) and int(t['replaced_paths'])>0
    supplement=list(rows(e/'supplemental_inventory.csv'))
    assert len(supplement)==6 and sum(int(r['bytes']) for r in supplement)==7905515
    report=read(AUD/'report.json')
    assert (report['body'],report['vector_figures'],report['pages'])==(36,49,88)
    assert digest(ROOT/'15_final_report/RESEARCH_BRIEF.pdf')==report['pdf_sha256']
    browser=read(ROOT/'15_final_report/viewer_checks.json')
    assert browser['viewer_sha256']==digest(ROOT/'15_final_report/route-viewer.html')
    assert len(browser['results'])==4 and all(x['pairs']==172 and x['release']==RID and x['pass'] for x in browser['results'])
    return dict(baseline_sha256=FROZEN,release=RID,planned_leaves=1577,cancelled=947,in_flight_completed=15,
        post_stop_native_starts=0,attempts=2583,paired_frozen=619,paired_additional=10,native_xt_covered_directed=0,
        historical_loss_rows=24576,figures=49,report_pages=88,viewer_boards=86)
def budget():
    import numpy as np
    cert=read(ROOT/'optimality_certificate.json')
    values=list(rows(MILP/'candidate_costs.csv'));assert len(values)==9427
    amounts={};guard=0
    for r in rows(MILP/'library_budgets.csv.gz'):
        j=int(r['index']);s=r['scope'];v=values[j]
        assert (j,s) not in amounts and s in ('fund','guided')
        assert r['route_hash']==v['route_hash'] and r['route_id']==v['route_id'] and r['unknown_terms']==v['unknown']=='0'
        total=math.fsum(float(r[k+'_db']) for k in 'propagation planar_bend vertical_transition skew_turn through_ramp long_ramp crossing'.split())
        assert abs(total-float(r['total_db']))<1e-10 and float(r['total_db'])==float(v[s+'_db'])
        assert abs(.005*float(r['length_mm'])-float(r['propagation_db']))<1e-10
        assert float(r['lo_db'])<=total+1e-11 and total<=float(r['hi_db'])+1e-11
        assert int(r['crossing_events'])==0 and float(r['crossing_db'])==0.
        amounts[j,s]=float(r['total_db'])
        guard+=int(s=='fund' and int(v['guarded_blocks'])>0)
    assert len(amounts)==18854 and guard==276
    stats={(r['board'],r['scope']):r for r in rows(MILP/'all_statistics.csv')}
    ext=MILP/'robust32'
    for r in rows(ext/'comparison.csv'):
        if r['board']=='R4':stats['R4',r['scope']]=r
    assert len(stats)==148
    by=defaultdict(list)
    for p in [MILP/'selection_map.csv.gz',ext/'R4/per_route_loss.csv']:
        for r in rows(p):
            if r.get('scope','fund')!='fund':continue
            j=int(r['index']);q=values[j];v=by[r['board']]
            assert q['route_id']==r['route_id'] and q['variant']==r['variant'] and q['route_hash']==r['route_hash']
            assert len(v)+1==int(q['route_id']);v.append(j)
    assert set(by)==set(cert['groups'])
    maximum=0.
    for tag,pick in by.items():
        path=ext/'R4' if tag=='R4' else MILP/tag
        sol=read(path/'solution.json')
        assert len(pick)==1024 and sol['selected_indices']==[int(values[j]['variant']) for j in pick]
        result=cert['groups'][tag]['result']
        assert result['gap']==0 and result['lower']==result['upper']==result['integer_lower']/result['integer_denominator']
        assert result['integer_lower']==result['integer_upper'] and result['arithmetic_replay'] and result['geometry_pass']
        assert int(result['guarded_routes'])==sum(int(values[j]['guarded_blocks'])>0 for j in pick)
        for s in ['fund','guided']:
            r=stats[tag,s]
            y=np.array([amounts[j,s] for j in pick])
            assert r['unknown_terms']==r['crossings']=='0' and float(r['db_coverage'])==1
            assert int(r['lifts'])==sum(int(values[j]['lifts']) for j in pick)==sol['statistics']['lifts']
            assert int(r['worst_route_id'])==int(np.argmax(y))+1
            for k,x in zip('mean min median p95 p99 max std range'.split(),[y.mean(),y.min(),np.median(y),np.quantile(y,.95),np.quantile(y,.99),y.max(),np.std(y),np.ptp(y)]):
                maximum=max(maximum,abs(float(r[k+'_db'])-x))
    assert maximum<1.e-11
    base={r['scope']:r for r in rows(ROOT/'board_comparison.csv') if r['board']=='Z1778'}
    for sc,r in base.items():
        assert all(v==stats['O0',sc][k] for k,v in r.items() if k!='board')
    for r in rows(ROOT/'per_route_loss.csv'):
        if r['board']=='Z1778':
            j=by['O0'][int(r['route_id'])-1]
            assert r['route_hash']==values[j]['route_hash'] and amounts[j,r['scope']]==float(r['total_db'])
    return dict(choices=len(values),guarded=guard,solutions=len(stats)//2,selected_path_occurrences=len(by)*1024,
        checked_budgets=len(by)*2048,max_statistical_difference_db=maximum)
def comparisons(b,cert):
    """Rebuild the Pareto sets and robust gains from the selected route integers.
    Use any valid relaxation certificate, independently of opt_three's choice
    of source for each cap. Never count a missing cost as zero."""
    groups=cert['groups']
    pick={}
    triples={}
    for tag in groups:
        path=MILP/('robust32/R4' if tag=='R4' else tag)
        sel=read(path/'solution.json')['selected_indices']
        pick[tag]=ids=[b.by[i][k] for i,k in enumerate(sel)]
        triples[tag]=(sum(b.lift[j] for j in ids),sum(b.mean[j] for j in ids),max(b.mean[j] for j in ids))
    lo=max(min(b.mean[j] for j in route) for route in b.by)
    assert triples['O3'][2]==triples['O2'][2]==lo
    assert triples['O3']==triples['O4']==triples['O5']
    front=list(rows(ROOT/'pareto_front.csv'))
    assert len(front)==38 and [int(r['lifts']) for r in front]==list(range(1778,1816))
    assert [front[0]['board'],front[-1]['board']]==['O1','O3']
    sums=[]
    for r in front:
        t=r['board']
        h,c,p=triples[t];z=groups[t]['verification']
        assert z['objective']=='mean_cost_ndb' and z['peak_ndb_constraint'] is None
        assert z['cap'] is None or z['cap']==h
        assert int(r['lifts'])==h and int(r['integer_lower'])==int(r['integer_upper'])==z['lower']==c
        assert r['board_sha256']==groups[t]['result']['board_sha256']
        assert round(float(r['max_db'])*10**9)==p
        sums.append(c)
    assert all(x>y for x,y in zip(sums,sums[1:]))
    hi=max(triples[r['board']][2] for r in front)
    levels={v for v in b.mean if lo<=v<=hi}
    assert len(levels)==3 and {b.which[j]+1 for j,v in enumerate(b.mean) if v in levels}=={610}
    grid=MILP/'three_objectives'
    cells=list(rows(grid/'cap_grid.csv'))
    targets={(h,p) for h in range(1778,1816) for p in levels}
    assert len(cells)==len(targets)
    used=set()
    # Lower bound by maximizing over all eligible certified relaxations.
    proofs={t:s['verification'] for t,s in groups.items() if t.startswith(('P','H','Q')) or t in ('O1','O2','O3')}
    for r in cells:
        h,p=int(r['lift_cap']),int(r['peak_ceiling_ndb'])
        targets.remove((h,p))
        t=r['source'];used.add(t)
        eligible={a:z for a,z in proofs.items() if (z['cap'] is None or z['cap']>=h)
                  and (z['peak_ndb_constraint'] is None or z['peak_ndb_constraint']>=p)}
        assert t in eligible and r['proof_sha256']==eligible[t]['proof_sha256']
        lower=max(z['lower'] for z in eligible.values())
        upper=min(c for a,c,w in triples.values() if a<=h and w<=p)
        assert lower==upper==int(r['mean_lower_ndb_sum'])==int(r['mean_upper_ndb_sum'])
        assert r['gap']=='0' and int(r['mean_denominator'])==1024*10**9
        a,c,w=triples[t]
        assert a==int(r['lifts'])<=h and c==upper and w==int(r['peak_ndb'])<=p
        assert r['geometry_sha256']==groups[t]['result']['board_sha256']
    assert not targets and len(used)==59
    candidates=set(triples.values())
    efficient={x for x in candidates if all(any(a>b for a,b in zip(y,x)) for y in candidates-{x})}
    table=list(rows(grid/'pareto.csv'))
    assert len(table)==len(efficient)==53
    for r in table:
        row=(int(r['lifts']),int(r['mean_lower_sum_ndb']),int(r['peak_ndb']))
        assert triples[r['board']]==row and row[1]==int(r['mean_upper_sum_ndb'])
        efficient.remove(row)
    assert not efficient
    fields={}
    for kind,skip in [('profile',3),('process',2)]:
        table=list(rows(MILP/'ceilings'/(kind+'_costs.csv.gz')))
        assert len(table)==b.n
        assert all(int(v['index'])==i and v['route_hash']==b.data[i]['route_hash'] for i,v in enumerate(table))
        for k in list(table[0])[skip:]:
            assert k not in fields
            fields[k]=[int(z[k]) if z[k] else None for z in table]
    assert len(fields)==32 and fields['v3']==b.mean
    complete=set(range(b.n))-b.avoid
    output=list(rows(MILP/'robust32/scenarios.csv'))
    assert [r['scenario'] for r in output]==list(fields)
    for r in output:
        v=fields[r['scenario']]
        ref=[v[j] for j in pick['O0']]
        peak=max(ref)
        complete.intersection_update(j for j,value in enumerate(v) if value is not None and value<=peak)
        for tag in ('O0','R3','R4'):
            values=[v[j] for j in pick[tag]]
            assert max(values)<=peak and min(values)>0
            delta=sum(ref)-sum(values)
            assert int(round(float(r[tag+'_mean_gain_db'])*1024*10**9))==delta
            assert int(round(float(r[tag+'_max_db'])*10**9))==max(values)
            assert int(r[tag+'_better'])==sum(x<y for x,y in zip(values,ref))
            assert int(r[tag+'_worse'])==sum(x>y for x,y in zip(values,ref))
    assert len(complete)==8318 and set(pick['R3']+pick['R4'])<=complete
    assert set(range(b.n))-complete==set(read(MILP/'R3/solution.json')['spec']['dropped'])
    gains={t:min(sum(v[j] for j in pick['O0'])-sum(v[j] for j in pick[t]) for v in fields.values()) for t in ('R3','R4')}
    assert 0<gains['R3']<gains['R4']==-groups['R4']['result']['integer_lower']
    return dict(lift_front=len(front),peak_choices=sorted(levels),cap_combinations=len(cells),
                certified_front_sources=len(used),nondominated_triples=53,common_options=len(complete),
                robust_profiles=len(fields),minimum_gain_sum_ndb=gains)

def lifting(b):
    hist=read(EX/'ZERO_CROSSING_1024/result/proof.json')
    r,=hist['rounds'];scale=r['scale'];assert scale>0 and isinstance(scale,int) and r['states']==1
    terms=[a*scale for a in b.lift];pay=0
    for clique,price in r['tree']['positive_prices']:
        a=[b.by[i][j] for i,j in clique]
        assert type(price)==int and price>0 and len(a)==len(set(a))
        for z,t in enumerate(a):
            for u in a[z+1:]:assert b.which[t]==b.which[u] or tuple(sorted([t,u])) in b.edges
            terms[t]+=price
        pay+=price
    raw=sum(min(terms[j] for j in v) for v in b.by)-pay
    assert raw==1778*scale and hist['lower_bound']==hist['upper_bound']==1778
    return len(r['tree']['positive_prices'])
def proof():
    import opt_replay as a
    b=a.Checker()
    cert=read(ROOT/'optimality_certificate.json');nc=lifting(b)
    count=alternatives=0
    for k,q in cert['groups'].items():
        if k=='R4':continue
        r=b.verify(k,write=False)
        assert r['lower']==r['upper']==q['verification']['lower']==q['verification']['upper']
        if k!='O0':assert r==q['verification']
        f=MILP/k/'alternate_bound.json.gz'
        if f.is_file() and (f.parent/'bound.json.gz').exists():
            test=b.verify(k,proof=a.read(f),write=False)
            assert test['lower']==r['lower']==test['upper']
            alternatives+=1
        count+=1
    assert count==73
    from robust_verify import verify
    dp=MILP/'robust32/R4'
    primary=verify(dp/'minimax_bound.json.gz')
    other=verify(dp/'strict_bound.json.gz')
    assert primary['lower']==other['upper']==-2615580019
    return dict(lower_cliques_for_lifts=nc,lift_lower=1778,verified=count+1,alternate_sum_proofs=alternatives,comparisons=comparisons(b,cert),
                r4_tree_states=[primary['states'],other['states']],nonzero_gaps=0)

def numeric(tmp):
    import raw_audit,independent
    raw_audit.AUD=tmp
    raw_audit.main(False)
    independent.A=tmp
    result=independent.evaluate()
    assert read(tmp/'native_index.json')==read(AUD/'native_index.json')
    assert result['native']['paired_records']==619 and len(result['crosstalk'])==27
    for k in ['all_pairs_join.csv','supplement_pairs_join.csv']:
        assert digest(tmp/k)==digest(AUD/k)
    return dict(masks=27,records=result['boards']['historical_rows'],verified_catalogue_entries=result['boards']['library_covered'],
                reference_fields=result['portable']['portable_complex_fields'],flagged_attempts=read(tmp/'native_index.json')['flagged'])
def geometry(tmp):
    import geometry_replay,distance_audit
    geometry_replay.AUD=tmp
    geometry_replay.inspect()
    rev=distance_audit.run(False)
    assert rev['selected_boards']['solution_count']==74
    # The O6 conditional stress sign is independently tested on all ordered
    # source/receiver pairs. Save the new receipt outside the checked package.
    import opt_risk
    from common import jwrite
    def capture(name,data):
        assert name==MILP/'O6/pair_replay.json'
        jwrite(tmp/name.name,data)
    opt_risk.jwrite=capture
    opt_risk.verify()
    pair=read(tmp/'pair_replay.json')
    assert not pair['physical_crosstalk_verified']
    assert pair['peak_power']<=pair['conditional_limit'] and pair['all_directed_screen']==1047552
    return dict(boards=74,confirmed_forbidden_edges=rev['forbidden_pairs']['confirmed'],
             co_selected_pairs=rev['selected_boards']['distinct_co_selected_option_pairs'],o6_screen=pair['all_directed_screen'])
def main():
    if not __debug__:raise RuntimeError('Do not disable checks with -O')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true');p.add_argument('--record',action='store_true')
    p.add_argument('--only',choices=['proof','numeric','geometry'])
    opt=p.parse_args()
    if opt.record and (not opt.full or opt.only):p.error('--record requires the complete --full run')
    tasks={'scope':scope,'budgets':budget,'numeric':numeric,'geometry':geometry,'proof':proof}
    result={}
    with tempfile.TemporaryDirectory(prefix='board-review-') as dirname:
        root=Path(dirname)
        os.environ['SP3D']=dirname
        (root/'tmp').mkdir()
        for k,fn in tasks.items():
            if opt.only and k!=opt.only:continue
            if not opt.only and not opt.full and k not in ('scope','budgets'):continue
            print('checking',k,flush=True)
            result[k]=fn(root) if k in ('numeric','geometry') else fn()
            print('passed',k,result[k],flush=True)
    if opt.record:
        receipt=dict(verified=result,scope_note='Immutable optical release, archive references and finite models only. Optical engines were not invoked.',
           inputs={n:digest(ROOT/n) for n in ['optimality_certificate.json','EXPERIMENT_STATUS.csv','scripts/acceptance.py',
             'evidence/audit/native_index.json','evidence/audit/distance_validation.json','evidence/audit/report.json',
             'evidence/audit/independent_budget.json','evidence/dispatch_audit.json','15_final_report/viewer_checks.json',
             'evidence/audit/figure_replay.json','evidence/relative_opt_logs.csv','evidence/supplemental_inventory.csv','scripts/export_design.py']})
        (AUD/'acceptance.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf8',newline='\n')
if __name__=='__main__':main()

