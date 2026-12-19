"""Replay qualification and crossed #610 suffix contrasts.

The transfer measured on the original monitor is relative to the actual cut
plane, without dividing by a straight control. Only raw matched-plane transfer
is used for replay validation. De-embedded and raw results are reported apart.
"""
from aggregate import *
D=B/'phase610'
def measure(t,new):
    d=D/t
    obs=[v for v in new if v['group']=='transfer610' and v['tier']==t]
    if not obs:return [],[],[]
    plan=load(d/'protocol.json')
    assert plan['source']==sha(d/'source.csv') and plan['panel']==sha(d/'panel.csv')
    sources={r['tier']:r for r in read(d/'source.csv')}
    reg={q['id']:q for q in read(d/'panel.csv')}
    eff={q['board']:q for q in read(B/'direct_610_efficiency.csv') if q['tier']==t}
    mixed={q['id']:q for q in obs}
    results=[];quality=[];comparisons=[]
    for q in obs:
        v=reg[q['id']];label=v['terminal'];h=v['incident'];source=sources[h]
        assert q['incident_sha256']==v['incident_sha'] and q['input_sha256']==v['design_sha']
        quality.append(dict(id=q['id'],grid=t,history=h,terminal=label,incident_sha=q['incident_sha256'],
           target_oddX=val(source,'oddX')/val(source,'guided'),target_oddY=val(source,'oddY')/val(source,'guided'),
           input_oddX=val(q,'input_x_odd'),input_oddY=val(q,'input_y_odd'),
           x_error_deg=q['x_phase_error_deg'],y_error_deg=q['mixed_phase_error_deg'],
           x_power_error=q['target_x_power_error'],y_power_error=q['target_y_power_error'],
           omitted_window=source['omitted_window'],status=q['status'],evidence=evidence(q)))
        if label=='A':continue
        ruler=mixed[q['reference']]
        assert ruler['incident_sha256']==q['incident_sha256']
        matched=h==label
        station_error_um=val(source,'z_um')+val(q,'z_end_um')-val(source,'final_z_um') if matched else None
        for scope in ('fund','guided','window'):
            raw=-10.*math.log10(val(q,'end_'+scope)/val(q,'input_'+scope))
            direct=-10.*math.log10(val(source,'final_'+scope)/val(source,scope))
            err=raw-direct if matched else None
            valid=q['status']==ruler['status']=='PARTIALLY_VALIDATED'
            aligned=abs(station_error_um)<.12 if matched else None
            replay=valid and aligned and abs(err)<=plan['diagonal_replay_db'] if matched else None
            results.append(dict(grid=t,scope=scope,history=h,terminal=label,job=q['id'],reference=q['reference'],
                 raw_transfer_db=raw,deembedded_transfer_db=val(q,scope+'_db'),straight_drift_db=raw-val(q,scope+'_db'),
                 original_source_transfer_db=direct,diagonal=matched,endpoint_mismatch_um=station_error_um,
                 replay_error_db=err,replay_pass=replay,launch_and_meter_pass=valid,incident_sha=q['incident_sha256'],
                 original_monitor_sha=source['monitor_sha256'],native_monitor_sha=q['monitor_sha256'],evidence=evidence(q)))
    for k in ('fund','guided','window'):
        scores={(v['history'],v['terminal']):v for v in results if v['scope']==k}
        for a,b in [('O0','O2'),('O1','O2'),('O0','O1')]:
            if any(key not in scores for key in [(a,a),(a,b),(b,a),(b,b)]):continue
            q,r,s,w=[scores[key] for key in [(a,a),(a,b),(b,a),(b,b)]]
            check=all(v['launch_and_meter_pass'] for v in (q,r,s,w)) and q['replay_pass'] and w['replay_pass']
            record=dict(grid=t,scope=k,contrast=b+'-'+a,
                transfer_AA_db=q['raw_transfer_db'],transfer_AB_db=r['raw_transfer_db'],
                transfer_BA_db=s['raw_transfer_db'],transfer_BB_db=w['raw_transfer_db'],
                direct_tail_delta_db=w['original_source_transfer_db']-q['original_source_transfer_db'],
                reconstructed_tail_delta_db=w['raw_transfer_db']-q['raw_transfer_db'],
                first_replay_error_db=q['replay_error_db'],second_replay_error_db=w['replay_error_db'],
                checked=check,source_aa=q['job'],source_ab=r['job'],source_ba=s['job'],source_bb=w['job'])
            if k!='window':
                net=val(eff[b],k+'_excess_db')-val(eff[a],k+'_excess_db')
                record.update(full_direct_excess_delta_db=net,upstream_and_straight_delta_db=net-record['direct_tail_delta_db'],
                  propagation_delta_db=val(eff[b],'propagation_db')-val(eff[a],'propagation_db'),
                  full_direct_total_delta_db=val(eff[b],k+'_total_db')-val(eff[a],k+'_total_db'))
            if check:
                for mode,field in (('raw','raw_transfer_db'),('deembedded','deembedded_transfer_db')):
                    aa,ab,ba,bb=[v[field] for v in (q,r,s,w)]
                    history=.5*((ba-aa)+(bb-ab));geometry=.5*((ab-aa)+(bb-ba))
                    assert abs(history+geometry-(bb-aa))<1.e-11
                    record.update({mode+'_geometry_db':geometry,mode+'_history_db':history,
                       mode+'_interaction_db':(bb-ab)-(ba-aa),mode+'_history_under_A_db':ba-aa,
                       mode+'_history_under_B_db':bb-ab,mode+'_geometry_under_A_db':ab-aa,mode+'_geometry_under_B_db':bb-ba})
            comparisons.append(record)
    return quality,results,comparisons
def update(new):
    q=[];r=[];c=[]
    for t in ('M','F','U'):
        a,b,g=measure(t,new)
        q.extend(a);r.extend(b);c.extend(g)
    for name,data in [('quality',q),('measured',r),('contrasts',c)]:
        if data:table(D/(name+'.csv'),data)
if __name__=='__main__':update(native())
