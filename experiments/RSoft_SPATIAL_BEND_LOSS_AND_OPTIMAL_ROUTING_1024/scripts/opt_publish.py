"""Summaries and a replayable certificate for all finite-library decisions."""
from opt_compare import *
import opt_replay
from opt_ceiling import TAGS as EXTRA
from opt_catalogue import BUDGET,CHOICE
TRI=opt_replay.PEAK
ALL_GROUPS=ALL+EXTRA+TRI
TARGET=['archived_lift_min','mean_at_1778','max_at_1778_then_mean','mean','max_then_mean','mean_plus_0.10_max',
        'conditional_weighted_score','mean_upper_pressure']
def metrics(tag,dual,receipt):
    s=dual['statistics'];q=dual['solver']
    label=tag if tag[0] in 'PRHQ' else 'O'+tag[1:]
    target='minimum_mean_at_lift_and_peak_caps' if tag in TRI else 'mean_with_replayed_scenario_caps' if tag in EXTRA else 'mean_under_lift_cap' if tag[0]=='P' else TARGET[int(tag[1:])]
    term='lifts' if tag=='O0' else 'score' if label in ('O5','O6') else 'dB'
    if tag=='O0':lower=upper=1778;denom=1
    elif label in ('O2','O4'):
        lower=receipt['bottleneck_ndb'];upper=s['max_ndb'];denom=Q
        assert upper==lower and receipt['peak_ndb_constraint']==upper
    else:lower,upper,denom=receipt['lower'],receipt['upper'],receipt['denominator_ndb']*Q
    assert lower==upper and q.get('success',True)
    eligibility=receipt['admissible_count'] if tag in EXTRA else 9151 if tag[0]=='E' else 9427
    data=dict(board=tag,objective=target,unit=term,lower=lower/denom,upper=upper/denom,gap=0,
          integer_lower=lower,integer_upper=upper,integer_denominator=denom,catalogue_size=eligibility,
          lift_cap=dual['spec'].get('cap'),guarded_routes=s['guarded_routes'],
          threshold_constrained=dual['spec'].get('threshold') is not None,
          arithmetic_replay=True,geometry_pass=True,board_sha256=sha(M/tag/'routes_ramp.json') if (M/tag/'routes_ramp.json').exists() else jread(M/tag/'validation.json')['board_sha256'],
          solver_message=q.get('message'),solver_nodes=q.get('nodes'),solver_relative_gap_shifted=q.get('relative_gap_offset_objective'))
    if label in ('O2','O4'):data.update(tiebreak_mean_lower_db=receipt['lower']/N/Q,tiebreak_mean_upper_db=receipt['upper']/N/Q)
    return data
def files_for(tag):
    g=M/tag
    ls=[g/'solution.json',g/'validation.json']
    if tag!='O0':ls.append(g/'verified_bound.json')
    if tag=='O0':ls.extend([Z/'result/proof.json',Z/'result/validation.json'])
    if tag not in ['O0','O5'] and (g/'bound.json.gz').exists():ls.append(g/'bound.json.gz')
    if tag=='O6':
        ls.extend([g/x for x in ['weights.csv','pair_witnesses.csv','pair_replay.json','iterations.csv']])
    if (g/'alternate_bound.json.gz').is_file():ls.extend([g/'alternate_bound.json.gz',g/'verified_alternate.json'])
    return {p.relative_to(EX).as_posix():sha(p) for p in ls}
def publish():
    gate=require_accepted()
    receipts={};details={};cmp=[];pareto=[]
    if not all((M/t/'verified_bound.json').exists() for t in ALL_GROUPS if t!='O0'):
        raise RuntimeError('Run the complete arithmetic replay first')
    summary={(a['board'],a['scope']):a for f in ['board_comparison.csv','sensitivity_boards.csv'] for a in cread(M/f)}
    dif={(a['left'],a['right']):a for a in cread(M/'shared_pressure.csv') if a['scope']=='fund'}
    scenario={(v['board'],v['model']):v for v in cread(M/'continuous_comparison.csv') if v['scope']=='fund'}
    for tag in ALL_GROUPS:
        so=jread(M/tag/'solution.json')
        rec=jread(M/tag/'verified_bound.json') if tag!='O0' else dict(lower=1778,upper=1778)
        assert rec['lower']==rec['upper']
        if tag not in ('O0','O5'):assert rec['proof_sha256']==sha(M/tag/rec['certificate'])
        m=metrics(tag,so,rec)
        receipts[tag]=dict(spec=so['spec'],result=m,verification=rec,files=files_for(tag))
        details[tag]=m
        if tag not in CORE+CHECK:continue
        board=summary[tag,'fund'];guided=summary[tag,'guided']
        assert abs(float(board['mean_db'])-so['statistics']['mean_db'])<1e-10
        score=jread(X/(tag+'_metrics.json'))
        risk={r['model']:r for r in cread(ROOT/'12_robustness/registration'/(tag+'_margin.csv')) if r['group']=='all'}
        g=jread(M/tag/'validation.json')
        row=dict(board=tag,objective=m['objective'],lifts=g['lifts'],crossings=g['same_plane_crossings'],changed=g['changed_routes'],
           mean_db=board['mean_db'],p95_db=board['p95_db'],max_db=board['max_db'],worst_route_id=board['worst_route_id'],
           guided_mean_db=guided['mean_db'],guided_p95_db=guided['p95_db'],guided_max_db=guided['max_db'],
           mean_length_mm=board['mean_length_mm'],mean_pressure_lo_db=board['mean_pressure_lo_db'],
           mean_pressure_hi_db=board['mean_pressure_hi_db'],n_spatial=board['n_spatial'],unknown_terms=board['unknown_terms'],
           shifts_vs_O0_db=float(board['mean_db'])-float(summary['O0','fund']['mean_db']),
           shift_shared_lo_db=dif[tag,'O0']['shared_lo_db'] if tag!='O0' else 0.,
           shift_shared_hi_db=dif[tag,'O0']['shared_hi_db'] if tag!='O0' else 0.,
           h28w_mean_db=scenario[tag,'h28w']['mean_db'],s28w_mean_db=scenario[tag,'s28w']['mean_db'],
           dynamic_F_mean_db=scenario[tag,'dynamic_F']['mean_db'],
           conditional_pair_stress_db=score['stress_worst_pair_db'],conditional_inbound_stress_db=score['stress_max_inbound_db'],
           physical_xt_resolved=False,independent_offset_025_pairs=risk['offset_025']['witnessed_rule_shortfalls'],
           pitch_minus_pairs=risk['pitch_minus']['witnessed_rule_shortfalls'])
        row.update(m);cmp.append(row)
    assert [v['board'] for v in cmp]==CORE+CHECK
    cwrite(ROOT/'milp_comparison.csv',cmp[:8])
    cwrite(M/'exclusion_results.csv',cmp[8:])
    prev=None
    for cap,tag in enumerate(FRONT,1778):
        so=jread(M/tag/'solution.json');s=so['statistics']
        assert cap==s['lifts'] and (prev is None or s['sum_ndb']<prev['sum_ndb'])
        gain=prev['mean_db']-s['mean_db'] if prev else None
        geo=jread(M/tag/'validation.json')
        row=dict(lifts=cap,board=tag,mean_db=s['mean_db'],p95_db=s['p95_db'],max_db=s['max_db'],worst_route_id=s['worst_route_id'],
           change_count=geo['changed_routes'],mean_length_mm=geo['length_mm']/N,mean_upper_pressure_db=s['mean_hi_db'],
           marginal_gain_db=gain,mean_delta_vs_O0_db=dif[tag,'O0']['difference_db'],
           h28w_mean_db=scenario[tag,'h28w']['mean_db'],s28w_mean_db=scenario[tag,'s28w']['mean_db'],
           dynamic_F_mean_db=scenario[tag,'dynamic_F']['mean_db'])
        row.update(details[tag]);pareto.append(row);prev=s
    assert len(pareto)==38 and pareto[-1]['lifts']==1815
    cwrite(ROOT/'pareto_front.csv',pareto)
    evidence=[M/k for k in ['cliques.json.gz','basis.json','candidate_costs.csv','per_route_loss.csv','board_comparison.csv','shared_pressure.csv','history_sources.json','continuous_comparison.csv']]
    evidence+=[ROOT/k for k in ['pareto_front.csv','milp_comparison.csv','09_board_evaluation/optical_gate.json','01_geometry_extraction/route_recipes.csv.gz']]
    evidence.extend([BUDGET,CHOICE,M/'all_statistics.csv',ROOT/'evidence/baseline_check.log',M/'ceilings/certificate.json'])
    for f in jread(M/'ceilings/certificate.json')['files']:evidence.append(M/'ceilings'/f)
    path=M/'three_objectives/summary.json'
    tri=jread(path)
    assert tri['grid']==114 and tri['new_proofs']==len(TRI) and tri['efficient_triples']==53
    evidence.extend([path,*[ROOT/p for p in tri['sources']]])
    # R4 has its own complete cost table and two minimax certificates.
    base32=M/'robust32'
    d=base32/'R4'
    item=jread(d/'solution.json')
    check=jread(d/'verified_minimax.json')
    alt=jread(d/'verified_alternate.json')
    assert check['lower']==check['upper']==alt['lower']==alt['upper']==item['max_delta_ndb']<0
    assert all(t['proof']==sha(d/t['certificate']) and t['gap']==0 and t['solution']==sha(d/'solution.json') for t in (check,alt))
    assert check['denominator']==1024*10**9
    result=dict(board='R4',objective='minimax_difference_vs_O0_32',unit='dB',catalogue_size=8318,lift_cap=1778,
       integer_lower=check['lower'],integer_upper=check['upper'],integer_denominator=check['denominator'],
       lower=check['lower']/check['denominator'],upper=check['upper']/check['denominator'],gap=0,
       guarded_routes=0,threshold_constrained=True,arithmetic_replay=True,geometry_pass=True,
       board_sha256=sha(d/'routes_ramp.json'),solver_message=item['solver']['message'],solver_nodes=item['solver']['nodes'])
    assert jread(d/'validation.json')['board_sha256']==result['board_sha256']
    paths=[v for v in base32.rglob('*') if v.is_file() and v.suffix in ('.csv','.json','.gz')]
    receipts['R4']=dict(spec=item['spec'],result=result,verification=check,alternate=alt,
        files={p.relative_to(EX).as_posix():sha(p) for p in sorted(paths)})
    cert=dict(three_objectives={k:v for k,v in tri.items() if k!='sources'},experiment='SPATIAL_1024/v3.0',release=gate['release'],verified_baseline_sha256=sha(BOARDS['Z1778']),
      finite_library=dict(boards=24,candidates=9427,nets=1024,geometric_witnesses=62871,base_cliques=15438,planar_F_subset=9151),
      lift_objective=dict(finite_lower=1778,finite_upper=1778,general_geometric_lower=1618),
      supplemental='R4 minimizes worst scenario mean difference from O0 in all 32 R3 conditions. R0..R3 use explicit profile ceilings at 1778. R1 attains the lower bound 22490048 ndB for the maximum increase over 22 O0 profile peaks under the O2 v3 peak. R3 additionally excludes incomplete process responses and all guarded planar routes.',
      integer_units='Round each complete route in dB to nearest 1e-9 before adding. No precision claim for the optics.',
      quantization=dict(route_abs_db=0.5e-9,mean_abs_db=0.5e-9,mean_suboptimality_due_to_rounding_db=1e-9),
      procedure='Feasible upper geometry plus integer dual lower bounds over a conflict relaxation. CG cuts, implied cliques and binary partitions. O5 follows from simultaneous attainment of O3 and the maximum of net minima.',
      restrictions='Isolated v3 budget, fundamental. O6 conditions on the geometric engineering stress and radius shocks. O7 uses the local upper stress scenario. No claim for physical crosstalk or continuous geometry.',
      pareto='Every integer lift cap 1778..1814 then unrestricted optimum at 1815. Strictly decreasing integer budget. Higher lift counts are weakly dominated for this cost.',
      files={p.relative_to(EX).as_posix():sha(p) for p in evidence},groups=receipts)
    jwrite(ROOT/'optimality_certificate.json',cert)
    print('certified',len(receipts),'objects',len(cmp),'comparisons',len(pareto),'frontier points')
def verify():
    cert=jread(ROOT/'optimality_certificate.json')
    assert cert['release']==require_accepted()['release']
    for d in [cert,*cert['groups'].values()]:
        for k,h in d['files'].items():assert sha(EX/k)==h,k
    assert list(cert['groups'])==ALL_GROUPS+['R4']
    print('verified certificate hashes',len(cert['groups']))
if __name__=='__main__':
    if '--check' not in sys.argv:publish()
    verify()
