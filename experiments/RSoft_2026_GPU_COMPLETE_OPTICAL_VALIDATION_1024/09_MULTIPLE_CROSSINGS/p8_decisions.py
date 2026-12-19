"""Keep the observable gates separate. Compare neighbouring sampled shifts without interpolation."""
from p8_common import *
from bisect import bisect_left
from itertools import groupby
MAX_IL=.005
def entries(name):
    path=ROOT/name
    if path.exists():yield from rows(path)
def spacing():
    # Samples at different resolutions are on slightly different physical grids.
    # A matching bracket is an observed envelope, never an interpolated solution.
    levels=defaultdict(lambda:defaultdict(list))
    for r in entries('fft_spacing_samples.csv.gz'):
        if r['parity']=='even' and r['tier']in ('M','F','U','W','FW','UW'):
            levels[r['group']][r['tier']].append((float(r['shift_um']),float(r['fund_interaction_db']),
               float(r['guided_interaction_db']),float(r['physical_separation_um']),r['events'],r['board']))
    summary=[];all_samples=[];runlist=[]
    for label,pool in levels.items():
        need=['M','F','U','W']+(['FW','UW']if label in ('G','V')else [])
        pending=[k for k in need if k not in pool]
        keys=[k for k in need if k in pool]
        if len(keys)<2:continue
        by={k:sorted(pool[k])for k in keys}
        axes={k:[t[0]for t in by[k]]for k in keys}
        envelope=min(min(-v[0],v[-1]) for v in axes.values())
        d=by[keys[0]][0][3];events=by[keys[0]][0][4];board=by[keys[0]][0][5]
        assert all(abs(t[3]-d)<1.e-8 and t[4]==events and t[5]==board for t in (by[k][0]for k in keys))
        for n,scope in [(1,'fund'),(2,'guided')]:
            records=[];limit=2*int(envelope//2)
            for target in range(-limit,limit+1,2):
                matched={}
                for k,axis in axes.items():
                    i=bisect_left(axis,target)
                    if i<len(axis)and abs(axis[i]-target)<1.e-8:indices=[i]
                    elif i>0 and abs(axis[i-1]-target)<1.e-8:indices=[i-1]
                    else:
                        assert i>=1 and i<len(axis)
                        indices=[i-1,i]
                    matched[k]=[(by[k][j][0],by[k][j][n])for j in indices]
                values=[v[1]for a in matched.values()for v in a]
                delta=max(abs(v[0]-target)for a in matched.values()for v in a)
                assert delta<2.2 and (target!=0 or delta<1e-8)
                lo=min(values);hi=max(values)
                tag='positive_excess' if lo>MAX_IL else 'negative_excess' if hi<-MAX_IL else 'within_band' if lo>=-MAX_IL and hi<=MAX_IL else 'straddling'
                records.append(dict(group=label,board=board,events=events,scope=scope,target_shift_um=target,target_separation_um=d+target,
                    available=keys,pending=pending,max_sampling_offset_um=delta,sampled_min_db=lo,sampled_max_db=hi,observed_envelope=tag,
                    exact_nominal=target==0,observed_shift_um_and_delta_db=matched))
            all_samples.extend(records)
            blocks=[]
            for tag,items in groupby(records,key=lambda v:v['observed_envelope']):
                items=list(items)
                blocks.append(dict(group=label,board=board,events=events,scope=scope,observed_envelope=tag,available=keys,pending=pending,
                    first_target_um=items[0]['target_separation_um'],last_target_um=items[-1]['target_separation_um'],
                    target_samples=len(items),grid_step_um=2.,first_shift_um=items[0]['target_shift_um'],last_shift_um=items[-1]['target_shift_um'],
                    low_db=min(x['sampled_min_db']for x in items),high_db=max(x['sampled_max_db']for x in items)))
            runlist.extend(blocks)
            counts=Counter(v['observed_envelope']for v in records)
            outside=sum(counts[x]for x in ('positive_excess','negative_excess'))
            center=next(r for r in records if r['target_shift_um']==0)
            summary.append(dict(group=label,board=board,events=events,scope=scope,available=keys,pending=pending,
                reference_um=d,min_target_um=d-limit,max_target_um=d+limit,common_targets=len(records),positive=counts['positive_excess'],
                negative=counts['negative_excess'],outside_005=outside,in_band=counts['within_band'],straddling=counts['straddling'],
                max_observed_offset_um=max(v['max_sampling_offset_um']for v in records),runs=len(blocks),
                nominal_min_db=center['sampled_min_db'],nominal_max_db=center['sampled_max_db'],nominal_envelope=center['observed_envelope'],
                longest_in_band_sample_span_um=max([v['last_target_um']-v['first_target_um']for v in blocks if v['observed_envelope']=='within_band'],default=None),
                scope_limit='Two neighbouring actual samples per mesh or one exact hit. No resampling, confidence bound, monotone cutoff or continuum claim.'))
    if summary:
        table('spacing_brackets.csv.gz',all_samples)
        table('spacing_runs.csv',runlist)
        table('spacing_support.csv',summary)
    return summary
def number(q,k):
    if q.get(k) in (None,''):return None
    x=float(q[k])
    return x if math.isfinite(x) else None
def stable_scope(x,scope,native=False):
    fields=[scope+'_max_port_span_db',scope+'_interaction_span_db','max_projection_disagreement_'+scope+'_db'] if native else [scope+'_span_db',scope+'_qr_disagreement_db']
    gate=asbool(x['launch_ok'])
    if native:gate=gate and float(x['primary_over_window_max'])<1e-4
    else:gate=gate and float(x['input_guided'])>.997 and max(float(x[k])for k in ('primary_max_excess_power','primary_ref_max_excess_power'))<1.e-4
    limits=[number(x,k)for k in fields]
    status='UNRESOLVED' if not gate or None in limits else 'PARTIALLY_VALIDATED' if max(map(abs,limits))<=MAX_IL else 'UNCONVERGED'
    return status,gate,dict(zip(fields,limits))
def local():
    a=[];measured={}
    for v in entries('single_2026.csv'):
        for k in ('fund','guided'):
            if v['launch_mode']!='0' and k=='fund':continue
            status,gate,values=stable_scope(v,k)
            tag='same_mode'if v['launch_mode']=='0'else'three_mode_sum_with_odd_input'
            item=dict(label=v['label'],variant=v['variant'],board=v['board'],event=v['event'],incident=v['source'],neighbor=v['neighbor'],
              tangent=v['tangent'],height_um=v['height_um'],launch_mode=v['launch_mode'],scope=k,signal=tag,
              relative_IL_db=number(v,k+'_db'),monitor_plane_span_db=number(v,k+'_span_db'),projection_difference_db=number(v,k+'_qr_disagreement_db'),
              incident_and_balance=gate,status=status,evidence=v['evidence'])
            a.append(item);measured[item['label'],item['variant'],k]=item
    comparisons=[]
    for (label,variant,scope),r in measured.items():
        alt={'f':'m','x':'f','sf':'s','sx':'sf','z10':'y10','z25':'y25','z50':'y50','t':'m','w':'m','p':'w','p5':'p','q':'m','l':'m','o':'m','y50w':'y50'}.get(variant)
        if not alt or (label,alt,scope) not in measured:continue
        other=measured[label,alt,scope]
        eligible=all(v['status']=='PARTIALLY_VALIDATED'for v in (r,other))
        delta=r['relative_IL_db']-other['relative_IL_db'] if None not in (r['relative_IL_db'],other['relative_IL_db'])else None
        status='UNRESOLVED'if delta is None or any(v['status']=='UNRESOLVED'for v in (r,other))else 'PARTIALLY_VALIDATED'if eligible and abs(delta)<=MAX_IL else 'UNCONVERGED'
        comparisons.append(dict(label=label,event=r['event'],incident=r['incident'],board=r['board'],scope=scope,before=alt,after=variant,
           before_status=other['status'],after_status=r['status'],signed_change_db=delta,local_checks_pass=eligible,
           status=status,source_a=other['evidence'],source_b=r['evidence']))
    if a:table('single_through_decisions.csv',a)
    if comparisons:table('single_through_controls.csv',comparisons)
    return a,comparisons
def four_way():
    records=defaultdict(dict);reduced=[]
    for r in entries('joint_699_native.csv'):
        for scope in ('fund','guided'):
            state,good,values=stable_scope(r,scope,True)
            records[r['board'],scope][r['variant']]=dict(state=state,event_pair=r['events'],incident=good,values=values,source=r['source'],
                  joint=float(r['AB_'+scope+'_db']),interaction=float(r[scope+'_interaction_db']),sum=float(r[scope+'_additive_db']))
    for (b,k),m in records.items():
        requirements=['m','x','t','f','w','p','p5','q','o','l']
        missing=[v for v in requirements if v not in m]
        planned=[v for v in requirements if v in m]
        if not planned:continue
        for quantity in ('joint','interaction','sum'):
            values={v:m[v][quantity]for v in planned}
            # v=r reverses direction, a and b alter geometry. Keep these separate.
            contrasts=[('m','t'),('m','x'),('t','f'),('x','f'),('m','f'),('m','w'),('w','p'),('p','p5'),('m','q'),('m','o'),('m','l')]
            deltas={i+'_'+j:values[j]-values[i]for i,j in contrasts if i in values and j in values}
            failing=[v for v in planned if m[v]['state']!='PARTIALLY_VALIDATED']
            over=[v for v,d in deltas.items() if abs(d)>MAX_IL]
            verdict='UNCONVERGED' if over or any(m[v]['state']=='UNCONVERGED'for v in planned) else 'UNRESOLVED'if failing or missing else 'PARTIALLY_VALIDATED'
            reduced.append(dict(board=b,event_pair=m[planned[0]]['event_pair'],scope=k,quantity=quantity,available=planned,pending=missing,
                value_db=values,inside_failed=failing,contrast_db=deltas,change_exceeds_005=over,
                max_abs_change_db=max(map(abs,deltas.values()),default=None),min_db=min(values.values()),max_db=max(values.values()),
                all_above_005_same_sign=not missing and (min(values.values())>.005 or max(values.values())<-.005),
                status=verdict,evidence={v:m[v]['source']for v in planned},
                scope_limit='Scalar forward BeamPROP. Independent direction and spacing interventions excluded. All constituent local port tests required.'))
    if reduced:table('joint_699_native_decisions.csv',reduced)
    return reduced
def evaluate_p8():
    summary=spacing()
    local_il,controls=local()
    groups=four_way()
    return dict(spacing_group_scopes=len(summary),single_through_scopes=Counter(r['status']for r in local_il),
          single_control_outcomes=Counter(r['status']for r in controls),multi_native_outcomes=Counter(r['status']for r in groups))
