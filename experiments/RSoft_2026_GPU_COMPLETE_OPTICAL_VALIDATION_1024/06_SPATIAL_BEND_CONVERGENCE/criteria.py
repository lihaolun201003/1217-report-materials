"""Stratify the original discretization gate and independent sensitivity tests.
A strict supplementary screen is intentionally separate from the historical classification.
"""
from aggregate import *
def review(entries,singles):
    lookup=defaultdict(list)
    for z in singles:lookup[z['id'],z['scope']].append(z)
    catalogue={z['id'] for z in read(CV/'catalogue/selection.csv')}
    records=[]
    for q in entries:
        name=q['id'];sc=q['scope']
        tests=lookup[name,sc]
        def subset(f):
            found=[v for v in tests if f(v)]
            err=max((abs(val(v,'difference_db')) for v in found),default=None)
            return len(found),err
        tags={
         'transverse':lambda v:v['bucket']=='transverse_only',
         'step':lambda v:v['bucket']=='longitudinal_only',
         'window':lambda v:v['bucket']=='same_grid' and v['treatment'] in ['wide','W20','W36','W48','F26','R','Rwide','Xwin'],
         'boundary':lambda v:v['bucket']=='same_grid' and v['treatment'].lower().startswith(('pml','ftbc','tbc')),
         'lead':lambda v:v['bucket']=='same_grid' and v['treatment'] in ('ports','lead50'),
         'lateral_shift':lambda v:v['bucket']=='same_grid' and v['treatment']=='shift',
         'repeat':lambda v:v['bucket']=='same_grid' and v['treatment']=='repeat',
         'pade':lambda v:v['treatment'].startswith(('adi','direct22')),
         'polarization':lambda v:v['treatment'].startswith('semi'),
         'index_law':lambda v:v['treatment'].startswith('law')}
        details={}
        chain=q['status']=='CONVERGED'
        cm=val(q,'CM_abs_db')
        agreement=q['fft_agreement']=='PARTIALLY_VALIDATED'
        same=int(q['n_same_grid_checks'])>0
        registered=flag(q['plan_complete'])
        for k,f in tags.items():
            n,err=subset(f)
            details.update({k+'_count':n,k+'_max_db':err,k+'_pass':err<=EPS if err is not None else None})
        coarse=cm<=EPS if cm is not None else None
        extra=['transverse','step','window','boundary','lead']
        ismeasured=all(details[k+'_count'] for k in extra)
        passed=all(details[k+'_pass'] for k in extra)
        reasons=[]
        if not chain:reasons.append(q['status'])
        if not registered:reasons.append('registered_grids_missing')
        if not agreement:reasons.append('cross_method_unresolved_or_failed')
        if not same:reasons.append('no_matched_grid_control')
        if not coarse:reasons.append('C_to_M_large_or_missing')
        reasons+=['no_'+k if not details[k+'_count'] else 'failed_'+k for k in extra if not details[k+'_pass']]
        records.append(dict(id=name,scope=sc,priority=flag(q['priority']),in184=name in catalogue,finest=q['tier'],
             source=q['version'],has_2026=bool(q['version_2026_grids']),native_status=q['status'],
             passes_native=chain,registered_plan_complete=registered,passed_plan=chain and registered,
             CM_db=cm,CM_within005=coarse,passes_including_C=chain and bool(coarse),n_same_grid=q['n_same_grid_checks'],
             independent_FFT_difference_db=val(q,'fft_cross_difference_db'),independent_FFT_within005=agreement,
             passed_with_independent=chain and agreement,passed_plan_same_independent=chain and registered and same and agreement,
             checks_measured=ismeasured,checks_passed=passed,
             strict_screen=not reasons,strict_screen_gaps=' '.join(reasons),**details))
    table(P/'strict_grid_review.csv',records)
    summary=[]
    for label,field in [('all199',None),('catalogue184','in184'),('priority49','priority')]:
        for sc in SC:
            data=[q for q in records if q['scope']==sc and (not field or q[field])]
            keys=['passes_native','passed_plan','passes_including_C','passed_with_independent','passed_plan_same_independent',
                  'checks_measured','checks_passed','strict_screen','has_2026']
            summary.append(dict(population=label,scope=sc,n=len(data),**{k:sum(q[k] for q in data) for k in keys},
                  **{k+'_measured':sum(q[k+'_count']>0 for q in data) for k in tags},
                  **{k+'_failed':sum(q[k+'_pass'] is False for q in data) for k in tags}))
    table(P/'strict_grid_summary.csv',summary)
    return summary
if __name__=='__main__':review(read(P/'convergence.csv'),read(P/'single_factor_controls.csv'))
