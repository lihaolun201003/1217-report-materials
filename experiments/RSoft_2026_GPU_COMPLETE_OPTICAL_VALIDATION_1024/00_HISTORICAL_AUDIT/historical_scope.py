"""Rebuild all named supplementary matrices. A comparison row is not a separate solver run.
Counts are BEFORE the 2026 campaign. 2026 evidence is maintained in the phase ledgers.
"""
from audit_common import *
FROZEN=cread(D/'frozen_1577_audit.csv')
BY=defaultdict(list)
for row in FROZEN:BY[row['series'],row['name'],row['tier']].append(row)
REPLAY=cread(D/'historical_pair_replay_629.csv')
OBS={(r['id'],r['tier']):r for r in REPLAY}
def keys(series,name,tier):
    return [r['job_key'] for r in BY[series,name,tier] if r['is_reference']=='False']
def schedule(name,tier):return [v['job_key'] for v in FROZEN if v['name']==name and v['tier']==tier and v['is_reference']=='False']
REPORT={}
def out(tag,fn,data,n,have=None):
    data=list(data);assert len(data)==n,(tag,len(data))
    covered=sum(bool(r['available']) for r in data)
    if have is not None:assert covered==have,(tag,covered)
    report=dict(matrix=tag,requested=len(data),old_available=covered,missing=n-covered,file=fn)
    REPORT[tag]=report
    cwrite('scope/'+fn,data)
    print(tag,covered,'/',n)
def status():
    a=[]
    for i,r in enumerate(rows(S/'EXPERIMENT_STATUS.csv'),2):
        p=S/r['evidence']
        z=sha(p) if p.is_file() else ''
        a.append(dict(original_line=i,**r,digest=z,verified=bool(z and z==r['sha256']),reported_shortfall=
                      int(r['denominator'])-int(r['observed']) if r['denominator'].isdigit() and r['observed'].isdigit() else None))
    assert len(a)==61 and all(v['verified'] for v in a)
    cwrite('scope/frozen_status_sha256.csv',a)
def grids():
    ids={v['id']:v for v in rows(S/'01_geometry_extraction/structures.csv')}
    assert len(ids)==184
    places=defaultdict(list)
    for r in rows(S/'01_geometry_extraction/occurrences.csv'):places[r['id']].append([r['board'],int(r['route_id']),r['part']])
    result=[];tiers=Counter()
    for i,rec in ids.items():
        for t in ('C','M','F','U'):
            r=OBS.get((i,t),{})
            key,=keys('beam_mode',i,t)
            if r:tiers[t]+=1
            result.append(dict(id=i,kind=rec['kind'],tier=t,registered_key=key,available=bool(r),
                 before_late_pair=r.get('pair_source')=='all_pairs_join',pair_source=r.get('pair_source'),
                 sample=r.get('sample_dir'),reference=r.get('reference_dir'),monitor_sha256=r.get('monitor_sha256'),
                 fund_db=r.get('fund_replay_db'),guided_db=r.get('guided_replay_db'),occurrences=places[i]))
    assert tiers==dict(C=53,M=184,F=59,U=53)
    out('C_M_F_U','grid_184x4.csv',result,736,349)
    cv=[]
    for r in rows(S/'numerical_convergence.csv'):
        i=r['id'];pairs=[q for q in REPLAY if q['id']==i]
        cv.append(dict(**r,real_structure=i in ids,locations=places[i],late_observations=[q['tier'] for q in pairs if q['pair_source']=='supplement_pairs_join'],
             available=r['status']=='converged_tested_grids',requires_grid_or_review=r['status']!='converged_tested_grids' or asbool(r['flag_cross_solver']),
             context='frozen grid label, independent of inter-method agreement'))
    out('all_convergence_labels','convergence_398.csv',cv,398,111)
    out('priority_grid_labels','priority_49x2.csv',[r for r in cv if asbool(r['priority'])],98,83)
    old_coverage=cread(S/'03_real_geometry_simulations/supplement/reconciliation.csv')
    for r in old_coverage:
        p=RAW/r['path'];r['execution_present']=(p/'execution.json').exists()
        r['execution_sha256']=sha(p/'execution.json') if r['execution_present'] else ''
        r['monitor_sha256']=sha(p/'out.mon') if (p/'out.mon').exists() else ''
        r['whole_replayed_pair']=any(q['sample_dir']==r['path'] or q['reference_dir']==r['path'] for q in REPLAY)
    assert len(old_coverage)==12
    cwrite('scope/late_12.csv',old_coverage)
def sweep():
    p=S/'04_parameter_sweep'
    native={r['id']:r for r in rows(p/'native_sweep.csv')}
    a=[r for r in rows(p/'controlled_contrasts.csv') if r['model']=='FFT_F' and r['scope']=='fund' and r['contrast']=='F-E']
    assert len(set(r['pair'] for r in a))==93
    table=[]
    for r in a:
        q={k:r[k] for k in ('pair','dataset','theta_deg','height_um','R_mm','F_leg_mm','F_ratio')}
        for label,k in [('F','first_id'),('E','second_id')]:
            i=r[k];assert i.endswith(label)
            tier='sweep' if r['dataset']=='initial' else 'adaptive';target,=keys('beam_mode',i,tier)
            q[label+'_id']=i;q[label+'_native_tier']=native.get(i,{}).get('tier')
            q[label+'_old_monitor']=native.get(i,{}).get('monitor_sha256')
            q[label+'_required_M_key']=target;q[label+'_F_check_keys']=keys('beam_mode',i,'sweepF')
        q.update(available=bool(q['F_native_tier'] and q['F_native_tier']==q['E_native_tier']),
            old_independent_FFT_F_delta_db=r['delta_db'],old_any_native_arms=int(r['first_id'] in native)+int(r['second_id'] in native))
        table.append(q)
    assert sum(v['old_any_native_arms'] for v in table)==2
    out('E_F_matched','sweep_93.csv',table,93,0)
def routes():
    spec=jread(S/'06_physical_mechanism/whole/matched/protocol.json')['spec']
    witnesses=[];invalid=[]
    for r in spec['witnesses']:
        plan=[v for v in FROZEN if v['name']==r['device'] and v['tier']==r['tier'] and v['is_reference']=='False']
        v,=plan; assert v['design_sha256']==r['design_sha256']
        old=OBS.get((r['device'],r['tier']),{})
        x=dict(**r,registered_key=v['job_key'],available=bool(old),sample=old.get('sample_dir'),reference=old.get('reference_dir'),
               monitor_sha256=old.get('monitor_sha256'),fund_db=old.get('fund_replay_db'),guided_db=old.get('guided_replay_db'))
        if r['tag']=='E139':x['exclusion']='E139 infeasible as a board route. Keep as a physical counterfactual only.';invalid.append(x)
        else:witnesses.append(x)
    assert len(invalid)==2
    cwrite('scope/excluded_E139.csv',invalid)
    out('matched_route_arms','matched_route_arms_32.csv',witnesses,32,3)
    a=[]
    for grid in ('M','F'):
        for rid in sorted(set(v['route_id'] for v in witnesses if v['grid']==grid)):
            sides=[next(v for v in witnesses if v['tag']==board and v['grid']==grid and v['route_id']==rid) for board in ('Z2177','Z2188')]
            a.append(dict(route_id=rid,grid=grid,key_Z2177=sides[0]['registered_key'],key_Z2188=sides[1]['registered_key'],
                available_Z2177=sides[0]['available'],available_Z2188=sides[1]['available'],available=all(v['available'] for v in sides)))
    out('matched_route_pairs','matched_route_16.csv',a,16,0)
    forecast=[]
    for r in rows(S/'07_loss_model_fitting/propagator/full_route/comparison_coverage.csv'):
        target='L'+r['board']+'_'+r['route_id']
        v=OBS.get((target,r['attempt_tier']),{})
        forecast.append(dict(**r,available=bool(r['monitor']),registered_keys=schedule(target,r['attempt_tier']),
               replay_sample=v.get('sample_dir'),replay_monitor_sha256=v.get('monitor_sha256')))
    out('full_route_predictions','forecast_52.csv',forecast,52,24)
    assert len({(v['board'],v['route_id'],v['grid']) for v in forecast if not v['available']})==14
def orientation():
    matches=cread(S/'05_numerical_convergence/symmetry/square_checks.csv')
    def iter_pairs():
        for p in jread(RAW/'queues/extension/plan.json'):
            t,h=p['name'],p['tier']
            if p['ref']:continue
            if p['kind']=='symmetry':
                op,i=t.split('_');yield 'scalar_square',op,i,'M',t,'M'
            elif p['kind']=='repeat':
                yield 'exact_repeat','repeat',t,'M',t,'repeat'
            elif p['kind']=='polarization':
                yield 'vector_scalar_M','scalar',t,'M',t,h
                if h=='semiX':yield 'axis_difference_M','xy',t,h,t,'semiY'
        for p in jread(RAW/'queues/oriented/plan.json'):
            t,h=p['name'],p['tier']
            if p['ref']:continue
            if h.endswith('U'):
                yield 'vector_scalar_U','scalar',t,'U',t,h
                if h=='semiXU':yield 'axis_difference_U','xy',t,h,t,'semiYU'
            else:
                op,i=t.split('_')
                h0={'semiX':'semiY','semiY':'semiX'}[h] if op=='rot90' else h
                yield 'vector_square',op,i,h0,t,h
    a=[]
    for kind,op,i,h,t,u in iter_pairs():
        for scope in ('fund','guided'):
            x=dict(test=kind,transform=op,id=i,first_tier=h,target_id=t,second_tier=u,scope=scope)
            hits=[r for r in matches if all(r[k]==v for k,v in x.items())]
            assert len(hits)<=1
            a.append(dict(**x,available=bool(hits),first_keys=schedule(i,h),second_keys=schedule(t,u),
                 peak_abs_db=(hits or [{}])[0].get('peak_abs_db'),end_delta_db=(hits or [{}])[0].get('delta_db')))
    out('orientation_polarization','orientation_132.csv',a,132,54)
    v={(r['id'],r['scope']):r for r in rows(S/'05_numerical_convergence/symmetry/vertical_with_late_350.csv')}
    a=[]
    for h in [*range(50,451,50),700]:
        for sc in ('fund','guided','window'):
            i=f'V{h}'
            x=v.get((i,sc),{})
            a.append(dict(id=i,scope=sc,available=bool(x),negative_bend=schedule(f'VerticalNegative_{h}_bend','parity'),
                 negative_straight=schedule(f'VerticalNegative_{h}_straight','parity'),native_attempt=x.get('bend_negative'),
                 monitor_sha=x.get('bend_negative_sha'),delta_db=x.get('end_delta_db')))
    out('reverse_vertical','vertical_30.csv',a,30,15)
    v={(r['name'],r['case']):r for r in rows(D/'receiver_window_replay_9.csv')}
    a=[]
    for name in ('Z1778_235','Z1778_741'):
        for label in ('original','continuous','handoff','pml','ftbc','pml25','pml75','pml100'):
            obs=v.get((name,label),{})
            a.append(dict(id=name,case=label,available=bool(obs),in_old_report=obs.get('old_balance_row'),
                registered_keys=schedule(f'{name}_F_{label}','edges'),monitor_sha=obs.get('monitor_sha256'),
                all_quadratures_pass_5e_6=obs.get('all_quadratures_pass_5e_6')))
    assert sum(asbool(r['in_old_report']) for r in a)==7
    out('receiver_window','receiver_16.csv',a,16,9)
def model():
    groups=cread(S/'07_loss_model_fitting/group_check.csv')
    old=cread(S/'model_validation.csv')
    methods=sorted(set(r['method'] for r in old));assert len(methods)==12
    a=[]
    for g in groups:
        for sc in ('fund','guided'):
            for method in methods:
                hits=[r for r in old if (r['split'],r['scope'],r['method'])==(g['split'],sc,method)]
                assert len(hits)<=1
                v=(hits or [{}])[0]
                a.append(dict(split=g['split'],scope=sc,method=method,available=bool(hits),native_target='BeamPROP_M',
                  n_test_plan=g['holdout_rows'],n_test_old=v.get('n_test',0),test_fully_observed=v.get('n_test')==g['holdout_rows'],
                  n_train_plan=g['training_rows'],n_train_old=v.get('n_train',0),n_cal_plan=g['calibration_rows'],n_cal_old=v.get('n_cal',0),
                  old_mae_db=v.get('mae_db'),old_q95_abs_db=v.get('q95_abs_db'),old_max_abs_db=v.get('max_abs_db')))
    out('model_comparisons','model_120.csv',a,120,72)
    assert sum(r['test_fully_observed'] for r in a)==24
    c=[dict(**r,available=asbool(r['full_board_reported'])) for r in rows(S/'12_robustness/board/process_coverage.csv')]
    out('local_process_boards','local_process_boards_200.csv',c,200,81)
if __name__=='__main__':
    status();grids();sweep();routes();orientation();model()
    cwrite('scope/matrix_summary.csv',REPORT.values())
    jwrite('SCOPE_AUDIT.json',dict(utc=utc(),matrices=REPORT,
        caution='Rows are overlapping tier, observable, paired comparison and board units. Do not sum the denominators or count rows as physical launches.'))

