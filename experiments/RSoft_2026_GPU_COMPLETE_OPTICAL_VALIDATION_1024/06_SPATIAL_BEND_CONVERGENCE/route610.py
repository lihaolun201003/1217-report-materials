"""Paired #610 attribution from de-embedded, same-version native monitor ratios."""
from aggregate import *
def summarize(native_inputs):
    raw={(q['board'],q['tier']):q for q in native_inputs if q['group']=='whole' and int(q['route_id'])==610}
    budgets={(q['board'],q['scope']):q for q in read(B/'frozen_route_budgets.csv') if int(q['route_id'])==610}
    rows=[];effects=[];checks=[]
    for t in ('M','F','U'):
        by={}
        for label in ('O0','O1','O2'):
            actual='Z1778' if t=='U' and label=='O0' else label
            q=raw.get((actual,t))
            if not q:continue
            d=R/q['path'];a=load(d/'case.json')
            frozen=budgets['Z1778' if label=='O0' else label,'fund']
            assert a['details']['route_sha256']==frozen['route_hash']
            assert abs(val(q,'length_mm')-val(frozen,'length_mm'))<1e-8
            assert q['reference']=='bpm_ruler_route_'+t
            window=val(q,'window_db');guide=val(q,'guided_db');fund=val(q,'fund_db')
            data=dict(board=label,tier=t,route_id=610,id=q['id'],reference=q['reference'],reference_sha=q['reference_sha256'],
               monitor=q['monitor_sha256'],propagation_db=val(q,'propagation_db'),length_mm=val(q,'length_mm'),
               excess_db=fund,guided_db=guide,window_db=window,outside_fraction_db=guide-window,odd_fraction_db=fund-guide,
               total_db=fund+val(q,'propagation_db'),guided_total_db=guide+val(q,'propagation_db'),segment_budget_db=val(frozen,'total_db'),
               same_mesh_segment_budget_db=val(frozen,'same_'+t+'_total_db'),
               shape_abs_db=abs(val(q,'normalized_shape_fund_db')),output_range_db=val(q,'monitor_shift_fund_db'),
               peak_odd=val(q,'peak_odd'),end_odd=val(q,'end_oddX')+val(q,'end_oddY'),measurement_state=q['status'],
               evidence=evidence(q),trace=q.get('trace_path'),trace_sha=q.get('trace_sha256'),case=q['path'],geometry=frozen['route_hash'])
            validation=data['shape_abs_db']+data['output_range_db']
            data.update(metering_stress_db=validation,continuous_minus_v3_db=data['total_db']-data['segment_budget_db'],
                        continuous_minus_same_grid_sum_db=sub(data['total_db'],data['same_mesh_segment_budget_db']))
            by[label]=data;rows.append(data)
        for ref,trial in [('O0','O1'),('O0','O2'),('O1','O2')]:
            if trial not in by or ref not in by:continue
            p=by[ref];q=by[trial]
            assert q['reference_sha']==p['reference_sha']
            metrics=['length_mm','propagation_db','excess_db','guided_db','window_db','outside_fraction_db','odd_fraction_db',
                     'total_db','guided_total_db','segment_budget_db','same_mesh_segment_budget_db']
            deltas={'delta_'+k:sub(q[k],p[k]) for k in metrics}
            measured=deltas['delta_total_db'];pre=deltas['delta_segment_budget_db']
            err=measured-sum(deltas['delta_'+v+'_db'] for v in ['propagation','window','outside_fraction','odd_fraction'])
            assert abs(err)<1e-12
            loss_stress=q['metering_stress_db']+p['metering_stress_db']
            effects.append(dict(tier=t,contrast=trial+'-'+ref,reference=p['reference'],reference_sha=p['reference_sha'],
              **deltas,arithmetic_error_db=err,
              paired_readout_stress_db=loss_stress,change_after_stress_lo_db=measured-loss_stress,change_after_stress_hi_db=measured+loss_stress,
              change_minus_budget_prediction_db=measured-pre,
              sign_consistent_with_nominal=measured*pre>0,readout_change_over_005=abs(measured)>EPS+loss_stress,
              same_scope_measurement_pass=all(u['measurement_state']=='PARTIALLY_VALIDATED' for u in [q,p]),
              prior_evidence=p['evidence'],new_evidence=q['evidence']))
    for c in ('O1-O0','O2-O0','O2-O1'):
        pairs={q['tier']:q for q in effects if q['contrast']==c}
        if not pairs:continue
        steps={r+'_minus_'+s+'_db':pairs[r]['delta_total_db']-pairs[s]['delta_total_db'] if s in pairs and r in pairs else None
                  for r,s in [('F','M'),('U','F'),('U','M')]}
        changes=[pairs[t]['delta_total_db'] for t in 'MFU' if t in pairs]
        complete=len(pairs)==3
        stable=(all(abs(steps[k])<=EPS for k in ['F_minus_M_db','U_minus_F_db']) if complete else None)
        checks.append(dict(contrast=c,measured=''.join(pairs),**steps,
          all_negative=all(v<0 for v in changes),all_positive=all(v>0 for v in changes),
          passed_all_readouts=all(q['same_scope_measurement_pass'] for q in pairs.values()),
          full_adjacent_change_screen_pass=stable,measured_loss_change_low_db=min(changes),measured_loss_change_high_db=max(changes)))
    return rows,effects,checks
def update(n):
    if not any(q['group']=='whole' and q['route_id']=='610' for q in n):return
    rows,effects,checks=summarize(n)
    table(B/'direct_610.csv',rows)
    if effects:
        table(B/'direct_610_attribution.csv',effects)
        table(B/'direct_610_grid.csv',checks)
if __name__=='__main__':update(native())
