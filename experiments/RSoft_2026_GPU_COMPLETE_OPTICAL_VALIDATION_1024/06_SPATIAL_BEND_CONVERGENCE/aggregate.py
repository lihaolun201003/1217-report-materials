"""Evidence-preserving reduction of spatial loss measurements, including late 2020.03 data.
No solver is launched by this module. Mixed-version chains are always identified.
"""
from pathlib import Path
import sys,math,os,re,time
from collections import defaultdict,Counter
sys.dont_write_bytecode=True
P=Path(__file__).resolve().parent;R=P.parent;B=R/'07_COMPLETE_ROUTE_PROPAGATION'
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import table,save,read,load,sha,V
S=Path.home()/'sp3d_1212'
G=V/'01_geometry_extraction';NR=V/'03_real_geometry_simulations'
CV=V/'05_numerical_convergence';SW=V/'04_parameter_sweep';WH=V/'06_physical_mechanism'
DB3=V/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
GRID=tuple('CMFUXZ'); SC=('fund','guided'); EPS=.005
H209='128d3afc96369b0500a8';H421='6ea50494bf4209ca7a7e'
HOT={H209,H421,'V450'}
# Only compare domains at fixed mesh and propagation scheme in the same-grid gate.
BASE={t:'M' for t in ('wide','tbc','pml','pml5','pml75','ftbc','ports','lead50','shift','tight','repeat','W36','W20')}
BASE.update(pmlWide='wide',pmlWide5='wide',pml36='W36',R='U',F26='F',Rwide='R',Xwin='X')
BASE.update(pml24explicit='M',ftbc30='wide',pml30thin='wide',W48='M',
   ftbc36='W36',pml36thin='W36',pml36mid='W36',ftbc48='W48',pml48thin='W48',pml48mid='W48',pml48='W48')
MORE=dict(dz025='F',Zstep='R',Ustep='U',Xp='X',adi='M',adi22='M',direct22='M',
    law149='M',law151='M',semiX='M',semiY='M',semiXU='U',semiYU='U',law_product='M')
def readq(f):return read(f) if f.is_file() else []
def native():
    return [dict(a,version_label='2026',evidence_path=(P/'analysis_cache'/(a['id']+'.json')).relative_to(R).as_posix())
        for a in readq(P/'native_2026.csv')]
def old():
    data={}
    for f,label in ((NR/'beam_pairs.csv','primary'),(NR/'supplement/monitor_pairs.csv','late')):
        for a in read(f):
            k=a['id'],a['tier']
            assert k not in data,k
            data[k]=dict(a,version_label='2020.03',evidence_path=str(f),archive=label,name=a['id'])
    assert len(data)==619
    return data
def val(a,k):
    q=a.get(k) if a else None
    if q is None or q=='':return None
    v=float(q);assert math.isfinite(v)
    return v
def sub(a,b):return a-b if a is not None and b is not None else None
def ab(a,b):
    d=sub(a,b)
    return None if d is None else abs(d)
def fmt(x):return '' if x is None else str(x)
def flag(b):return b in (True,'True','true','1',1)
def pwr(q):
    return max(val(q,'peak_window')-1,val(q,'max_power_excess'),0)
def qual(q,scope):
    return max(abs(val(q,'normalized_shape_'+scope+'_db')),val(q,'monitor_shift_'+scope+'_db'))
def comparable(q,scope):
    return qual(q,scope)<=EPS and pwr(q)<=5e-4 and val(q,scope+'_db')>qual(q,scope)
def evidence(a):
    if not a:return None
    return a['evidence_path']
def side(q):
    if not q:return None
    return q['version_label']
def side_pair(q1,q2):
    if q1 and q2:return side(q1) if side(q1)==side(q2) else 'mixed'
def get_pairs(archive,new):
    table0=archive.copy();cross=[]
    for a in new:
        if a['group'] not in ['device','replicate','axis','sweep','efpure','other','native_planar']:continue
        if not a.get('fund_db'):continue
        key=(a['name'],a['tier'])
        if key in table0:
            before=table0[key]
            assert side(before)=='2020.03',key
            for sc in SC:
                name=sc+'_db'
                d=val(a,name)-val(before,name)
                cross.append(dict(id=key[0],tier=key[1],scope=sc,old_db=before[name],new_db=a[name],new_minus_old_db=d,
                  bucket='matched_result' if abs(d)<=EPS else 'inspect_drift',evidence_old=evidence(before),evidence_new=evidence(a),
                  old_monitor_sha256=before['monitor_sha256'],new_monitor_sha256=a['monitor_sha256']))
        table0[key]=a
    return table0,cross
def full_profile(name,primary,sc,kind,base,by,curves,need):
    col=sc+'_db'
    rows={tier:by[name,tier] for tier in GRID+tuple(BASE)+tuple(MORE) if (name,tier) in by}
    table0={t:val(a,col) for t,a in rows.items()}
    scalar={t:val(base,'scalar_'+t+'_db') for t in 'CMFU'}
    if name in curves:
        table0['law_product']=val(curves[name],'product_'+col)
    active=[t for t in GRID if t in rows];fine=active[-1]
    q=rows[fine]
    assert all(val(rows[t],'input_fund')>.9999 for t in active)
    same={};controls=[]
    def ctrl(t,r,k):
        if t not in table0 or r not in table0:return
        v=table0[t];b=table0[r]
        d=v-b
        if k=='same_grid':same[t]=abs(d)
        controls.append(dict(id=name,scope=sc,treatment=t,reference=r,bucket=k,observed_db=v,baseline_db=b,difference_db=d,
            delta_exceeds_005=abs(d)>EPS,measurement_version=side(rows.get(t)),ref_version=side(rows[r]),
            evidence=evidence(rows.get(t)),reference_evidence=evidence(rows[r])))
    for t,r in BASE.items():ctrl(t,r,'same_grid')
    for t,r in MORE.items():ctrl(t,r,'sensitivity')
    for t,r in [('R','F'),('F26','U'),('Zstep','Z'),('dz025','Zstep')]:ctrl(t,r,'transverse_only')
    for t,r in [('F','M'),('Zstep','R'),('dz025','F'),('Ustep','U'),('Xp','X')]:ctrl(t,r,'longitudinal_only')
    gaps={t+r+'_abs_db':ab(table0.get(t),table0.get(r)) for t,r in zip(GRID,GRID[1:])}
    endgap=ab(table0[fine],table0[active[-2]]) if len(active)>=2 else None
    adjacent=[abs(table0[r]-table0[t]) for t,r in zip(active,active[1:]) if t!='C']
    observed=max(adjacent,default=0.)
    projection=max(abs(val(rows[t],'normalized_shape_'+sc+'_db')) for t in active)
    span=max(val(rows[t],'monitor_shift_'+sc+'_db') for t in active)
    meter=max(projection,span)
    worst=max([meter,*same.values()])
    violation=max(pwr(rows[t]) for t in active)
    center=table0[fine];method=ab(center,scalar.get('F'))
    complete=set('CMFU')<=set(active)
    full=set(need)<=set(active)
    native_2026=[t for t in active if side(rows[t])=='2026']
    if center<=meter:
        state='UNRESOLVED';reason='损耗小于或等于读出变化，或为非正值。'
    elif violation>.0005 or observed>EPS or worst>EPS:
        state='UNCONVERGED';reason='功率检查或任一已测相邻细化、同网格控制超限。'
    elif complete:
        state='CONVERGED';reason='已测网格链与现有同网格控制通过，未据此推断绝对精度。'
    else:
        state='PARTIALLY_VALIDATED';reason='缺少至少一个 C/M/F/U 网格。'
    if method is None:agreement='UNRESOLVED'
    elif method>EPS:agreement='UNCONVERGED'
    else:agreement='PARTIALLY_VALIDATED'
    allv=[v for t,v in table0.items() if t!='C']+[v for t,v in scalar.items() if t in 'FU' and v is not None]
    width=max(meter,observed,.0005)
    row=dict(id=name,kind=kind,scope=sc,priority=primary,tier=fine,value_db=center,status=state,reason=reason,
      observed_grids=''.join(active),version_2026_grids=''.join(native_2026),planned_grids=need,plan_complete=full,
      complete_CMFU=complete,old_status=base['status'],old_adopted_tier=base['adopted_tier'],old_db=base['value_db'],
      new_minus_old_db=center-val(base,'value_db'),version=side(q),monitor_sha256=q['monitor_sha256'],
      evidence_path=evidence(q),last_change_abs_db=endgap,max_adjacent_post_C_db=observed if adjacent else None,
      **gaps,max_projection_shape_db=projection,max_output_plane_span_db=span,max_power_excess=violation,
      max_same_grid_control_db=worst,n_same_grid_checks=len(same),worst_same_grid=max(same,key=same.get) if same else None,
      n_same_grid_over005=sum(x>EPS for x in same.values()),fft_F_db=scalar['F'],fft_cross_difference_db=method,
      fft_agreement=agreement,nominal_stress_lo_db=min(min(allv),center-width),nominal_stress_hi_db=max(max(allv),center+width),
      **{'bpm_'+t+'_db':table0.get(t) for t in GRID},
      **{'source_'+t:side(rows.get(t)) for t in GRID},
      **{'monitor_sha256_'+t:rows.get(t,{}).get('monitor_sha256') for t in GRID})
    return row,controls
def spatial(archive,new):
    sel={q['id']:q for q in read(CV/'catalogue/selection.csv')}
    curves={q['id']:q for q in read(CV/'gradient_law/loss_check.csv')}
    base=read(V/'numerical_convergence.csv')
    pri={a['id'] for a in base if flag(a['priority'])}
    assert len(sel)==184 and len(pri)==49 and len(base)==398
    by,cross=get_pairs(archive,new)
    observed={}
    for t in GRID:
        primary={n for n in sel if (n,t) in archive and archive[n,t]['archive']=='primary'}
        late={n for n in sel if (n,t) in archive and archive[n,t]['archive']=='late'}
        current={n for n in sel if (n,t) in by and side(by[n,t])=='2026'}
        all0=primary|late|current
        requested={n for n in sel if t in sel[n]['expanded_plan']}
        observed[t]=dict(tier=t,primary=len(primary),late_additions=len(late),accepted_2026=len(current),
            repeated_2026=len(current&(primary|late)),union=len(all0),requested=len(requested),requested_observed=len(all0&requested),
            requested_remaining=len(requested-all0),planned_missing_ids=' '.join(sorted(requested-all0)))
    assert [observed[t]['primary'] for t in GRID[:4]]==[53,184,57,53]
    assert [observed[t]['late_additions'] for t in GRID[:4]]==[0,0,2,0]
    table(P/'grid_coverage.csv',observed.values())
    entries=[];checks=[];candidates=[]
    for a in base:
        name=a['id'];sc=a['scope']
        need=sel.get(name,{}).get('expanded_plan','CMFU')
        q,controls=full_profile(name,name in pri,sc,a['kind'],a,by,curves,need)
        entries.append(q);checks.extend(controls)
        if name not in sel:continue
        reason=[]
        if q['version']!='2026':reason.append('no_new_finest_reading')
        if not q['plan_complete']:reason.append('incomplete_registered_grid_plan')
        if q['status']!='CONVERGED':reason.append('native_gate')
        if q['fft_cross_difference_db'] is None or q['fft_cross_difference_db']>EPS:reason.append('cross_method_gate')
        if not q['n_same_grid_checks']:reason.append('no_same_grid_control')
        if any(abs(x['new_minus_old_db'])>EPS for x in cross if x['id']==name and x['scope']==sc):reason.append('migration_drift')
        if name in HOT:
            required={'wide','pml5','pml75','ftbc','R','F26','Zstep'}
            if not required.issubset({c['treatment'] for c in controls}):reason.append('missing_focus_controls')
        candidates.append({k:q[k] for k in ('id','scope','value_db','tier','version','evidence_path','monitor_sha256','old_db','new_minus_old_db',
          'max_adjacent_post_C_db','max_same_grid_control_db','fft_cross_difference_db','status')}|
            dict(direction='symmetric',eligible_for_replacement=not reason,decision=' '.join(reason) or 'all_tests_pass',
                model='transported_frame_3D_scalar',same_grid_tests=q['n_same_grid_checks']))
    table(P/'convergence.csv',entries)
    table(P/'single_factor_controls.csv',checks)
    if cross:table(P/'same_grid_2020_2026.csv',cross)
    rollup=[]
    for group,names in [('184_catalogue',set(sel)),('49_priority',pri),('O2_3',HOT),('15_anchors',{q['id'] for q in entries if q['id'] not in sel})]:
        for sc in SC:
            cur=[a for a in entries if a['id'] in names and a['scope']==sc]
            n=len(cur)
            rollup.append(dict(subset=group,scope=sc,total=n,old_grid_pass=sum(q['old_status']=='converged_tested_grids' for q in cur),
                grid_pass=sum(q['status']=='CONVERGED' for q in cur),cross_method_over005=sum((q['fft_cross_difference_db'] or 0)>EPS for q in cur),
                new_native_points=sum(len(q['version_2026_grids']) for q in cur),
                with_new_points=sum(bool(q['version_2026_grids']) for q in cur),
                all_CMFU=sum(q['complete_CMFU'] for q in cur),all_registered=sum(q['plan_complete'] for q in cur),
                **{s:sum(q['status']==s for q in cur) for s in ('PARTIALLY_VALIDATED','UNCONVERGED','UNRESOLVED')}))
    table(P/'coverage_summary.csv',rollup)
    return by,entries,rollup,candidates
def scaling(new):
    samples=[a for a in new if a['group']=='threads']
    results=[];baseline={}
    for z in samples:
        d=R/z['path']
        task=load(d/'task.json')
        prefs=task.get('prefs',{})
        trusted=prefs.get('kind') in ('home','combined') and (d/prefs['file']).exists() and sha(d/prefs['file'])==prefs['sha256']
        actual=None
        if trusted:
            v=set(re.findall(r'(?m)^NumThreads=(\d+)',(d/prefs['file']).read_text(encoding='ascii')))
            assert v=={str(prefs['threads'])}
            actual=int(prefs['threads'])
        block=(2 if 'pool2_' in z['id'] else 1) if trusted else 0
        z.update(benchmark_block=block,active_threads=actual,profile_mode=prefs.get('kind') or 'uncontrolled')
        if actual==1:baseline[z['tier'],block]=z
    for z in samples:
        t=z['tier'];n=z['active_threads'];block=z['benchmark_block']
        q=baseline.get((t,block),baseline.get((t,1)))
        raw=q or next(v for v in samples if v['tier']==t and int(v['threads_requested'])==1)
        assert raw['input_sha256']==z['input_sha256']
        errs=[abs(val(raw,k)-val(z,k)) for k in ('end_fund','end_oddX','end_oddY','end_window','peak_odd')]
        txt=(R/z['path']/'log.txt').read_text(encoding='ascii',errors='replace')
        x=re.search(r'Actual Computation Time = ([0-9.eE+-]+) min',txt,re.I)
        window=val(z,'elapsed_s')
        results.append(dict(id=z['id'],tier=t,block=block,requested=z['threads_requested'],profile=z['profile_mode'],
          ini_threads=n,os_threads_peak=z['threads_peak'],cpu_wall_ratio=val(z,'cpu_s')/window,elapsed_s=window,
          native_compute_s=float(x[1])*60 if x else None,launch_and_io_estimate_s=window-float(x[1])*60 if x else None,
          speedup=val(q,'elapsed_s')/window if q and n else None,
          single_job_throughput_h=3600/window,throughput_per_thread_h=3600/window/n if n else None,baseline=raw['id'],
          overall_monitor_hash_match=raw['monitor_sha256']==z['monitor_sha256'],
          full_field_hash_match=raw['field_sha256']==z['field_sha256'],max_abs_selected_power_error=max(errs),
          passes_output=max(errs)<1e-6,passes_configuration=bool(n and q),evidence=evidence(z)))
    table(P/'thread_scaling.csv',results)
def update(items=None):
    if items is None:
        from reduce import done
        items=done()
    a=old();n=native()
    by,entries,summary,candidates=spatial(a,n)
    scaling(n)
    if (P/'equal_pose.py').exists():
        import equal_pose
        equal_pose.update(a,n,by)
        import pose_mirrors
        pose_mirrors.update()
        import prediction_checks
        prediction_checks.update()
    if (P/'site_controls.py').exists():
        import site_controls
        site_controls.update(by,n)
    if (P/'vertical.py').exists():
        import vertical
        candidates.extend(vertical.update(a,n,by))
    if (P/'auxiliary.py').exists():
        import auxiliary
        candidates.extend(auxiliary.update(n,items))
    if (P/'fit_queue.py').exists():
        import fit_queue
        fit_queue.update(n,items)
    if (B/'O2_progress.py').exists():
        sys.path.insert(0,str(B))
        import O2_progress
        O2_progress.update(n)
    if (P/'route_history.py').exists():
        import route_history
        route_history.update(n,items)
        import route_balance
        route_balance.update(n)
        import route610
        route610.update(n)
        if (P/'route610_audit.py').is_file():
            import route610_audit
            route610_audit.update(n)
            if (P/'phase610_post.py').is_file():
                import phase610_post
                phase610_post.update(n)
    if (P/'handoff/launches.csv').exists():
        import handoff
        handoff.update(n)
        import phase_evidence
        phase_evidence.update(n)
        if (P/'vector_beat_post.py').is_file():
            import vector_beat_post
            vector_beat_post.update(items)
        if (P/'kbar_post.py').is_file():
            import kbar_post
            kbar_post.update(n,items)
            if (P/'prefix_intervention.py').is_file():
                import prefix_intervention
                prefix_intervention.update(n,items)
        if (P/'sem_effects.py').is_file():
            import sem_effects
            sem_effects.update(items)
        if (P/'suffix_post.py').is_file():
            import suffix_post
            suffix_post.update(n,items)
        if (P/'aperture_post.py').is_file():
            import aperture_post
            aperture_post.update(n,items)
        if (B/'modal_pose/native/protocol.json').is_file():
            import pose_modal_post,efmix_post
            pose_modal_post.update(n,items)
            efmix_post.update(n,items)
            if (P/'pose_phase_response.py').is_file():
                import pose_phase_response
                pose_phase_response.update(n,items)
            if (P/'pose_native_errors.py').is_file():
                import pose_native_errors
                pose_native_errors.update(n,items)
        if (P/'ruler_post.py').is_file():
            import ruler_post
            ruler_post.update(n,items)
            if (P/'board_conditional.py').is_file():
                import board_conditional
                board_conditional.update()
                g=B/'reference_audit/conditions'
                if (g/'status.json').is_file() and (P/'check_conditions.py').is_file():
                    h=g/'algorithm_tests.json'
                    if not h.is_file() or h.stat().st_mtime < (g/'per_route.csv.gz').stat().st_mtime:
                        import check_conditions
                        check_conditions.check()
        if (P/'cuda_post.py').is_file() and any(k.startswith('bfit_cuda_') for k in items):
            import cuda_post
            cuda_post.update(n,items)
            if (P/'cuda_pack_post.py').is_file():
                import cuda_pack_post
                cuda_pack_post.update(items)
            if (P/'cuda_drift.py').is_file():
                import cuda_drift
                cuda_drift.update(items)
            if (P/'cuda_ruler_post.py').is_file():
                import cuda_ruler_post
                cuda_ruler_post.update(items)
            if (P/'cuda_grid_post.py').is_file():
                import cuda_grid_post
                cuda_grid_post.update(items)
            if (P/'cuda_workload.py').is_file():
                import cuda_workload
                cuda_workload.update(items)
        if (P/'contrast_post.py').is_file():
            import contrast_post
            contrast_post.update(n)
    if (P/'boundary_readout.py').exists():
        import boundary_readout
        boundary_readout.update(n)
    table(P/'v4_candidates.csv',candidates)
    if (P/'coverage_audit.py').exists():
        import coverage_audit
        coverage_audit.update(a,n,entries)
    if (P/'63_process_pairs.queue.jsonl').exists():
        import process_pairs
        process_pairs.aggregate(items)
    if (B/'64_width_basis.queue.jsonl').exists():
        import width610
        width610.update(n,items)
    if (P/'research_notes.py').exists():
        import research_notes
        research_notes.update(n)
    if (P/'figure_queue.py').exists():
        import figure_queue
        figure_queue.update(items)
    if (P/'68_quarter.queue.jsonl').exists():
        import quarter_test
        quarter_test.report(items)
    print('measurement sets',[(r['subset'],r['scope'],r['all_CMFU'],r['grid_pass']) for r in summary[:4]])
if __name__=='__main__':update()
