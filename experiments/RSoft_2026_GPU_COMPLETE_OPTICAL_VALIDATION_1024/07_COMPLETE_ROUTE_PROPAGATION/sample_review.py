"""Observed sample acceptance and nonduplicating O2 expansion accounting.
No partial monitor is scored. Failed or outlying samples remain explicit.
"""
from pathlib import Path
import sys,math,statistics
from collections import defaultdict,Counter
B=Path(__file__).resolve().parent;R=B.parent;P=R/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(P))
from aggregate import table,read,readq,load,save,sha,val,EPS,flag,SC,native,evidence,qual,pwr
def gate(v,sc,valid_ref):
    if not v:return 'PENDING',None
    power=pwr(v);meter=qual(v,sc)
    if not valid_ref:return 'UNRESOLVED',meter
    if power>5e-4 or meter>EPS or abs(val(v,'input_fund')-1)>.0001:return 'UNCONVERGED',meter
    if val(v,sc+'_db')<=meter:return 'UNRESOLVED',meter
    return 'READOUT_OK',meter
def review(records,new,states):
    lock=load(B/'O2_selection_lock.json')
    assert sha(B/'O2_selection.csv')==lock['sha256'] and sha(B/'frozen_route_budgets.csv')==lock['nominal']
    frozen=read(B/'O2_selection.csv')
    assert len(records)==len(frozen)==1024 and len(set(q['route_id'] for q in records))==1024
    assert all(all(q[k]==v for k,v in z.items()) for q,z in zip(records,frozen))
    assert all(q['route_hash']==q['route_hash_near'] for q in records)
    data={v['id']:v for v in new}
    ref=data.get('bpm_ruler_route_M')
    valid_ref=bool(ref and ref['status']=='PARTIALLY_VALIDATED' and pwr(ref)<=5e-4 and abs(val(ref,'input_fund')-1)<=.0001)
    ref_code=ref['monitor_sha256'] if ref else None
    failure={v['id']:v for v in readq(P/'postprocess_errors.csv')}
    selections=[];out=[];pending=[];reason_sets=defaultdict(list)
    names={q['design_sha256']:q['task_id'] for q in records}
    assert len(names)==len({q['task_id'] for q in records})==973
    assert all(names[q['design_sha256']]==q['task_id'] for q in records)
    groups=Counter(q['task_id'] for q in records)
    for q in records:
        key=q['task_id'];s=states.get(key,'RESERVE');a=data.get(key)
        done=bool(a)
        direct=key=='bpm_whole_O2_'+q['route_id']+'_M'
        if a:
            assert a['tier']=='M' and a['reference']=='bpm_ruler_route_M' and a['reference_sha256']==ref_code
            assert a['input_sha256']==q['design_sha256'] and abs(val(a,'length_mm')-val(q,'length_mm'))<1e-8
            assert all(abs(val(a,k)-z)<1e-10 for k,z in [('dz_um',1.),('dx_um',.25),('pad_um',24.)])
        item=dict(route_id=q['route_id'],task_id=key,selection=q['stage']=='selection',rank=q['rank'],
             labels=q['reason'],native_state=s,readout_received=done,reference_checked=valid_ref,own_deck=direct,
             deck_route_count=groups[key],geometry=q['route_hash'],deck=q['design_sha256'],length_mm=q['length_mm'],
             nominal_fund_db=q['v3_fund_loss_db'],nominal_guided_db=q['v3_guided_loss_db'],
             monitor_sha256=a['monitor_sha256'] if a else None,evidence=evidence(a))
        for sc in SC:
            result,err=gate(a,sc,valid_ref)
            if not a and (s in ('FAILED','BLOCKED') or key in failure):result=s if s in ('FAILED','BLOCKED') else 'READOUT_ERROR'
            item[sc+'_gate']=result
            item[sc+'_metering_db']=err
            if a:
                total=val(a,sc+'_db')+.005*val(q,'length_mm')
                item[sc+'_with_propagation_db']=total
                item[sc+'_minus_nominal_db']=total-val(q,'v3_'+sc+'_loss_db')
        item['passes_both_readouts']=all(item[sc+'_gate']=='READOUT_OK' for sc in SC)
        item['discretization_confirmed']=False
        item['hold_for_readout']=s=='COMPLETED' and not (done or key in failure)
        out.append(item)
        if item['selection']:
            selections.append(item)
            if item['hold_for_readout']:pending.append(key)
            for label in q['reason'].split():reason_sets[label].append(item)
    assert len(selections)==22
    def counts(block):
        results=[]
        for scope in SC:
            ok=[x for x in block if x[scope+'_gate']=='READOUT_OK']
            error=[x[scope+'_minus_nominal_db'] for x in ok]
            results.append(dict(scope=scope,n_routes=len(block),n_own_deck=sum(x['own_deck'] for x in block),
                n_unique_decks=len({x['task_id'] for x in block}),n_received=sum(x['readout_received'] for x in block),
                n_passed=len(ok),n_passed_unique=len({x['task_id'] for x in ok}),
                n_unresolved=sum(x[scope+'_gate']=='UNRESOLVED' for x in block),
                n_failed_readout=sum(x[scope+'_gate'] in ('FAILED','BLOCKED','READOUT_ERROR','UNCONVERGED') for x in block),
                max_sampled_total_db=max((x[scope+'_with_propagation_db'] for x in ok),default=None),
                mean_abs_error_vs_budget_db=statistics.fmean(map(abs,error)) if error else None))
        return results
    panel=[]
    for typ,block in [('all_routes',out),('primary_sample',selections),*sorted(reason_sets.items())]:
        panel.extend(dict(stratum=typ,**z) for z in counts(block))
    table(B/'O2_sample_reception.csv',selections)
    table(B/'O2_readout_mask.csv',out)
    table(B/'O2_strata_audit.csv',panel)
    result=dict(primary_count=len(selections),primary_readouts=sum(q['readout_received'] for q in selections),
        primary_both_pass=sum(q['passes_both_readouts'] for q in selections),awaiting_finished_readout=pending,
        reference_usable=valid_ref,reference_monitor_sha256=ref_code,selection_ledger=lock['sha256'],
        all_routes=counts(out),sample=counts(selections),alias_count=1024-len(names),
        roster_passes=True,grid_claim=False,full_m_readout_ready=all(q['passes_both_readouts'] for q in out),
        note='A single M-grid readout is not a convergence result. Do not extrapolate the nonrandom sample mean to 1024 routes.')
    save(B/'O2_sample_gate.json',result)
    return result
if __name__=='__main__':
    from O2_progress import state_map
    review(read(B/'O2_route_inventory.csv'),native(),state_map())
