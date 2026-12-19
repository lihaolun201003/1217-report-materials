"""Derived series and coverage for independent controls and local fabrication stress budgets."""
from aggregate import *
import json,statistics,csv

AUX=P/'analysis_cache'/'aux';AUX.mkdir(exist_ok=True,parents=True)
def phase_profile(meta,path,data,source,raw_reference,fft=False):
    import numpy as np
    import hashlib
    h=meta['id'];key=(meta['monitor_sha256'] if not fft else meta['trace_sha256'])
    # A bit-identical monitor can recur across versions or reference lengths.
    # The context and the paired loss remain part of the identity.
    context=[h,source,meta['tier'],str(path),key,float(meta['lead_um']),data,
        raw_reference['reference'] if fft else [float(meta[k+'_db']) for k in ('fund','guided','window')]]
    digest=hashlib.sha256(json.dumps(context,sort_keys=True).encode('utf-8')).hexdigest()
    file=AUX/('phaseprofile2_'+digest+'.json')
    if file.is_file():
        cached=load(file)
        assert cached['source']==source and cached['sha256']==key and cached['tier']==meta['tier']
        return cached
    assert sha(path)==key
    if fft:
        obs=np.load(path)['trace']
        z=obs[:,0];fund=obs[:,2];odd=obs[:,4];guide=obs[:,2:5].sum(1);w=obs[:,5]
        val0=obs[:,6]+1j*obs[:,9];val1=obs[:,8]+1j*obs[:,11]
        phi=np.angle(val1*np.conj(val0),deg=True)
    else:
        from verify_migration import readmon
        obs=readmon(path);z=obs[:,0];fund=obs[:,1];odd=obs[:,4];guide=fund+obs[:,3]+odd;w=obs[:,2]
        phi=obs[:,7]-obs[:,5]
    L=[a[0] for a in data]
    j=len(L)//2;z0=sum(L[:j])+float(meta['lead_um']);z1=z0+L[j]
    a,b=np.searchsorted(z,[z0-1.e-7,z1-1.e-7])
    assert 0<a<b<len(z) and min(odd[a:b+1])>1.e-6
    p=np.rad2deg(np.unwrap(np.deg2rad(phi[a:b+1])))
    fit=np.polyfit(z[a:b+1]-z0,p,1)
    residual=p-np.polyval(fit,z[a:b+1]-z0)
    def wrap(u):return float((u+180)%360-180)
    def corrected(t,i):return wrap(phi[i]+fit[0]*(t-z[i]))
    y0=corrected(z0,a);y1=corrected(z1,b)
    reference=raw_reference['reference'] if fft else None
    if fft:
        F,G,W=(float(-10*np.log10(v[-1]/reference[k])) for v,k in zip((fund,guide,w),('fund','guided','window')))
    else:F,G,W=(float(meta[k+'_db']) for k in ('fund','guided','window'))
    result=dict(id=h,source=source,tier=meta['tier'],straight_length_um=L[j],entry_aligned_deg=y0,exit_aligned_deg=y1,
        entry_sample_deg=wrap(phi[a]),exit_sample_deg=wrap(phi[b]),entry_offset_um=z[a]-z0,exit_offset_um=z[b]-z1,
        slope_deg_per_um=fit[0],beat_length_um=-360/fit[0],fit_max_residual_deg=max(abs(residual)),
        accumulated_mod_360_deg=wrap(y1-y0),input_odd=odd[a],before_second_odd=odd[b],final_odd=odd[-1],
        input_fund=fund[a],before_second_fund=fund[b],final_fund=fund[-1],
        input_guided=guide[a],before_second_guided=guide[b],final_guided=guide[-1],
        input_window=w[a],before_second_window=w[b],final_window=w[-1],
        readout_fund_db=F,readout_guided_db=G,readout_window_db=W,
        fund_minus_guided_db=F-G,guided_minus_window_db=G-W,path=str(path),sha256=key)
    save(file,result)
    return result
def phase(new,nums,done):
    seq={k:x['sequence'] for k,x in load(G/'centerlines.json').items() if k in (H421,H209)}
    series=[]
    for q in read(NR/'scalar_pairs.csv'):
        if q['id'] not in seq or not q['trace_sha256']:continue
        d=S/q['path']
        assert sha(d/'result.json')==q['result_sha256']
        series.append(phase_profile(q,d/'trace.npz',seq[q['id']],'FFT_legacy',load(d/'result.json'),True))
    for q in read(NR/'beam_pairs.csv'):
        if q['id'] in seq and q['tier'] in (*GRID,'R','wide'):
            series.append(phase_profile(q,S/q['path']/'out.mon',seq[q['id']],'BeamPROP_2020.03',None))
    for q in new:
        if q['name'] in seq and q['group']=='device' and q.get('fund_db'):
            m=dict(q,id=q['name'])
            series.append(phase_profile(m,R/q['path']/'out.mon',seq[q['name']],'BeamPROP_2026',None))
    for q in nums:
        if q['family']!='mechanism':continue
        f=R/q['evidence'];data=load(f)
        m=dict(id=q['name'],tier=q['scenario'],trace_sha256=data['raw']['trace_sha256'],lead_um=100)
        series.append(phase_profile(m,f.parent/('trace_'+q['key']+'.npz'),seq[q['name']],'FFT_2026',data['raw'],True))
    table(P/'phase_accumulation.csv',series)
    raw=[]
    for h in (H421,H209):
        a=next(q for q in series if q['id']==h and q['source']=='FFT_legacy' and q['tier']=='F')
        for m in series:
            if m['id']!=h or m is a:continue
            diff=lambda k:a[k]-m[k]
            v=dict(id=h,fixed='FFT_legacy_F',reference=m['source'],tier=m['tier'],
                phase_advance_FFT_minus_reference_deg=(diff('accumulated_mod_360_deg')+180)%360-180,
                beat_length_difference_um=diff('beat_length_um'),excess_difference_db=diff('readout_fund_db'),
                three_mode_difference_db=diff('readout_guided_db'),window_difference_db=diff('readout_window_db'),
                within_guided_conversion_difference_db=diff('fund_minus_guided_db'),
                outside_guided_difference_db=diff('guided_minus_window_db'),
                differential_power_before_last_bend=diff('before_second_fund'),differential_power_at_end=diff('final_fund'),
                first_sha=a['sha256'],second_sha=m['sha256'])
            assert abs(v['excess_difference_db']-sum(v[k] for k in ('window_difference_db','within_guided_conversion_difference_db','outside_guided_difference_db')))<1e-10
            raw.append(v)
    table(P/'method_difference_decomposition.csv',raw)
    intervention=[];science=[]
    for rid in (209,421):
        task='phase_bend_'+str(rid)
        if task not in done:continue
        d,m=done[task];u=load(d/'results.json')
        assert m['outputs']['results.json']==sha(d/'results.json')
        assert u['fields_sha256']==m['outputs']['matched_fields.npz'] and u['response_sha256']==m['outputs']['phase_response.csv']
        assert max(u['full_field_relative_replay_error'],u['phase_rotated_relative_replay_error'])<1.e-8
        for s,r in u['outputs'].items():
            intervention.append(dict(task=task,route_label=rid,scope=s[:-3],applied_deg=u['phase_change_applied_deg'],
               straight_mm=u['straight_length_um']*.001,native_tier=u['beam_tier'],**r,
               replay_error=u['full_field_relative_replay_error'],rotation_error=u['phase_rotated_relative_replay_error'],
               readout=(d/'results.json').relative_to(R).as_posix()))
        science.append(dict(id=task,status='PARTIALLY_VALIDATED',reason='实际混合场相位敏感性，标量独立复场回放与相干叠加复核。',evidence=(d/'results.json').relative_to(R).as_posix()))
    table(P/'phase_interventions.csv',intervention)
    return science
def planar(nums,new):
    done={q['name']:q for q in nums if q['family']=='planar_F'}
    stand={q['name']:q for q in new if q['group']=='native_planar'}
    if not done and not stand:return []
    f=P/'planar_frozen.csv'
    if not f.exists():
        want={r['name'] for r in read(P/'numeric_schedule.csv') if r['family']=='planar_F'}
        focus=want|{a['name'] for a in read(P/'36_planar_index.csv')}
        vals=[q for q in read(CV/'planar_checks.csv') if q['group_id'] in focus]
        assert len(want)==257
        table(f,vals)
    rows=[];candidates=[]
    for source in read(f):
        h=source['group_id'];s=source['scope'];q=done.get(h);direct=stand.get(h)
        if not q and not direct:continue
        field=s+'_db'
        m=val(source,'scalar_M_db')
        fine=val(q,field) if q else val(source,'scalar_F_db')
        reference=val(direct,field) if direct else val(source,'BPM_M_isolated_db')
        guard=val(source,'family_control_max_db')
        rows.append(dict(id=h,scope=s,R_mm=source['R_min_mm'],n_arcs=source['n_arcs'],old_status=source['status'],
           scalar_M_db=m,scalar_F_db=fine,new_F=bool(q),F_minus_M_db=sub(fine,m),BPM_M_db=reference,
           new_BPM_M=bool(direct),BPM_M_minus_F_db=sub(reference,fine),family_max_control_db=guard,
           raw_fft=q['evidence'] if q else None,raw_bpm=evidence(direct)))
        if q:
            delta=abs(m-fine)
            if fine<=0:status='UNRESOLVED'
            elif delta>EPS or (reference is not None and abs(reference-fine)>EPS):status='UNCONVERGED'
            else:status='PARTIALLY_VALIDATED'
            candidates.append(dict(id=h,scope=s,value_db=fine,tier='FFT_F',version='independent_2026',evidence_path=q['evidence'],
                old_db=source['hi_db'],new_minus_old_db=fine-val(source,'hi_db'),max_adjacent_post_C_db=delta,
                max_same_grid_control_db=guard,status=status,direction='symmetric',eligible_for_replacement=False,
                decision='Independent_scalar_without_native_fine_grid',model='independent_FFT_DCT'))
    table(P/'planar_recovery.csv',rows)
    return candidates
def fabrication(nums,done):
    schedule=read(P/'process_schedule.csv')
    prior=V/'12_robustness/board'
    required={(x['board'],x['scenario']):x for x in read(prior/'process_coverage.csv')}
    summaries={(x['board'],x['scenario'],x['scope']):dict(x,previously_reported=True,source='2020.03 archive, independent scalar M',scientific_status='PARTIALLY_VALIDATED')
                  for x in read(prior/'process_board_summary.csv')}
    available={(r['scenario'],r['name']) for r in nums if r['family'] in ('process_planar','process_3d')}
    current=[];science=[]
    for k in set(q['task'] for q in schedule):
        if k not in done:continue
        d,m=done[k];v=load(d/'verified.json')
        assert v['task']==k and v['inputs']==m['inputs']['input.json']
        assert v['summary_sha']==m['outputs']['summary.csv']==sha(d/'summary.csv')
        assert v['routes_sha']==m['outputs']['routes.csv.gz']
        rows=read(d/'summary.csv')
        assert len(rows)==2*v['board_scenarios']
        for q in rows:
            s=q['board'],q['scenario'],q['scope']
            assert int(q['n'])==1024
            summaries[s]=dict(q,task=k,evidence=(d/'verified.json').relative_to(R).as_posix())
        science.append(dict(id=k,status='PARTIALLY_VALIDATED',evidence=(d/'verified.json').relative_to(R).as_posix(),
          reason='1024 条实际路线的独立 M 档局部响应组合，属于单变量工艺偏差场景。'))
    for record in schedule:
        pair=record['board'],record['scenario']
        q=required[pair]
        ids=set(json.loads(q['missing_ids']))
        todo=sorted(k for k in ids if (pair[1],k) not in available)
        complete=all((pair+(s,)) in summaries for s in SC)
        current.append(dict(**record,legacy_complete=flag(q['full_board_reported']),current_complete=complete,
            independently_recomputed=record['task'] in done,inputs_remaining=len(todo),missing_ids=' '.join(todo)))
    assert len(current)==200 and sum(q['legacy_complete'] for q in current)==81
    table(P/'process_coverage.csv',current)
    table(P/'process_board_summary.csv',[summaries[k] for k in sorted(summaries)])
    table(P/'process_summary.csv',[dict(scenario=op,legacy_complete=sum(x['legacy_complete'] for x in values),
       total_complete=sum(x['current_complete'] for x in values),verified_2026=sum(x['independently_recomputed'] for x in values),
       expected=len(values)) for op in sorted({q['scenario'] for q in current}) for values in [[q for q in current if q['scenario']==op]]])
    return science
def update(new,done):
    nums=readq(P/'numeric_observations.csv')
    science=phase(new,nums,done)
    if (P/'process_schedule.csv').exists():science.extend(fabrication(nums,done))
    table(P/'auxiliary.science.csv',science)
    return planar(nums,new)
