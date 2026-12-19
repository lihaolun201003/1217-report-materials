"""Matched-observation descriptive benchmarks for two frozen route predictors.
No confidence interval, causal inference, or independent-device accuracy is implied.
"""
from aggregate import *
from statistics import median,fmean
def percentile(vals,q=.95):
    v=sorted(vals);j=q*(len(v)-1);lo=math.floor(j)
    return v[lo]+(j-lo)*(v[math.ceil(j)]-v[lo])
def summary(rows,k):
    values=[v[k] for v in rows]
    err=[abs(v) for v in values]
    by=defaultdict(list)
    for q,v in zip(rows,err):by[q['board'],q['route_id']].append(v)
    means=[fmean(z) for z in by.values()]
    omitted=[fmean([x for j,x in enumerate(means) if j!=i]) for i in range(len(means))] if len(means)>1 else []
    return dict(n=len(rows),unique_board_routes=len(means),bias_db=fmean(values),mae_db=fmean(err),
      rmse_db=math.sqrt(fmean(v*v for v in values)),median_abs_error_db=median(err),p95_abs_error_db=percentile(err),
      max_abs_error_db=max(err),within005=sum(x<=EPS for x in err),fraction_within005=sum(x<=EPS for x in err)/len(err),
      route_balanced_mae_db=fmean(means),leave_one_route_out_mean_abs_min_db=min(omitted,default=None),
      leave_one_route_out_mean_abs_max_db=max(omitted,default=None))
def update():
    obs=readq(B/'continuous_observations.csv')
    predictions=readq(B/'prediction_errors.csv')
    lookup={(z['board'],z['route_id'],z['tier'],z['scope'],z['version'],z['monitor_sha256']):z for z in obs}
    predictions_by=defaultdict(dict)
    for x in predictions:
        tag=(x['board'],x['route_id'],x['grid'],x['scope'],x['version'],x['monitor_sha256'])
        assert x['model'] not in predictions_by[tag]
        predictions_by[tag][x['model']]=x
    details=[]
    for tag,pair in sorted(predictions_by.items()):
        assert set(pair)=={'fixed','variable'}
        v=lookup[tag]
        f=pair['fixed'];g=pair['variable']
        assert f['native_excess_db']==g['native_excess_db']
        assert abs(val(v,'native_excess_db')-val(f,'native_excess_db'))<1e-12
        assert f['added_native_2026']==g['added_native_2026']
        lock=all(z['historical_timing'] in ('subsequent','not_observed') for z in (f,g))
        after=flag(f['added_native_2026'])
        assert not after or lock
        details.append(dict(board=tag[0],route_id=tag[1],tier=tag[2],scope=tag[3],version=tag[4],monitor=tag[5],
             after_both_locks=lock,added_2026=after,measurement_ok=all(flag(z['comparable_metering']) for z in (f,g)),
             observation_db=v['native_excess_db'],fixed_error_db=val(f,'prediction_minus_native_db'),
             variable_error_db=val(g,'prediction_minus_native_db'),fixed_registered=f['registered'],variable_registered=g['registered'],
             fixed_timing=f['historical_timing'],variable_timing=g['historical_timing'],
             v3_budget_error_db=sub(val(v,'nominal_sum_db'),val(v,'native_plus_propagation_db')),
             same_grid_sum_error_db=sub(val(v,'same_grid_sum_db'),val(v,'native_plus_propagation_db')),
             fixed_prediction_sha=f['prediction_sha256'],variable_prediction_sha=g['prediction_sha256'],evidence=v['evidence']))
    if details:table(B/'matched_prediction_observations.csv',details)
    results=[];comparisons=[]
    for sc in SC:
        for label,accept in [('all_completed',lambda q:True),('after_both_locks',lambda q:q['after_both_locks']),
               ('after_both_locks_readout_ok',lambda q:q['after_both_locks'] and q['measurement_ok']),
               ('added_2026',lambda q:q['added_2026']),('added_2026_readout_ok',lambda q:q['added_2026'] and q['measurement_ok']),
               ('legacy_after_both',lambda q:q['after_both_locks'] and not q['added_2026'])]:
            block=[q for q in details if q['scope']==sc and accept(q)]
            if not block:continue
            for key in ['fixed','variable','v3_budget','same_grid_sum']:
                field=key+'_error_db'
                test=[z for z in block if z[field] is not None]
                if not test:continue
                results.append(dict(scope=sc,subset=label,model=key,source_pair_count=len(block),full_coverage=len(test)==len(block),
                   preregistered=key in ('fixed','variable'),**summary(test,field)))
            d=[abs(q['variable_error_db'])-abs(q['fixed_error_db']) for q in block]
            observations=[abs(q['variable_error_db']) for q in block]
            comparisons.append(dict(scope=sc,subset=label,n=len(d),unverified_metering=sum(not q['measurement_ok'] for q in block),
               error_metric='absolute error, variable minus fixed',mean_difference_db=fmean(d),median_difference_db=median(d),
               variable_lower=sum(v<0 for v in d),fixed_lower=sum(v>0 for v in d),equal=sum(v==0 for v in d),
               variable_lower_over005=sum(v<-EPS for v in d),variable_higher_over005=sum(v>EPS for v in d),
               variable_worst_absolute_error_db=max(observations)))
    if results:table(B/'common_lock_summary.csv',results)
    if comparisons:table(B/'common_lock_contrasts.csv',comparisons)
    envelope=[]
    for version in ['2020.03','2026']:
        for scope in SC:
            group=[q for q in obs if q['version']==version and q['scope']==scope and flag(q['installed']) and q['pressure_lo_db']!='']
            if not group:continue
            for q in group:
                assert val(q,'pressure_lo_db')<=val(q,'pressure_hi_db')
                inside=val(q,'pressure_lo_db')<=val(q,'native_plus_propagation_db')<=val(q,'pressure_hi_db')
                assert inside==flag(q['inside_pressure_range'])
            v=[val(q,'native_minus_nominal_db') for q in group]
            extreme=group[max(range(len(v)),key=lambda i:abs(v[i]))]
            envelope.append(dict(version=version,scope=scope,n_traces=len(v),
                n_unique_board_routes=len({(q['board'],q['route_id']) for q in group}),inside=sum(flag(q['inside_pressure_range']) for q in group),
                above=sum(val(q,'native_plus_propagation_db')>val(q,'pressure_hi_db') for q in group),
                below=sum(val(q,'native_plus_propagation_db')<val(q,'pressure_lo_db') for q in group),
                abs_mean_db=fmean(abs(x) for x in v),max_absolute_difference_db=max(abs(x) for x in v),
                largest_error_board=extreme['board'],route_id=extreme['route_id'],tier=extreme['tier'],
                largest_signed_error_db=extreme['native_minus_nominal_db'],unverified_metering=sum(q['measurement_status']!='PARTIALLY_VALIDATED' for q in group)))
    if envelope:table(B/'budget_range_check.csv',envelope)
if __name__=='__main__':update()
