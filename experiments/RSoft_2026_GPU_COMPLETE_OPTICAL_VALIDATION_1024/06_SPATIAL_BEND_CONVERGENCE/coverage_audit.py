"""Join each observation to immutable geometry, a compatible paired reference, and a specific claim."""
from aggregate import *
import json,sqlite3
NAMES={'fund':'基模','guided':'三模总功率'}
AUDIT=P/'analysis_cache'
def state():
    db=sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').resolve().as_uri()+'?mode=ro',uri=True,timeout=10)
    jobs=dict(db.execute("SELECT id,state FROM jobs WHERE id GLOB 'bpm_*' OR id GLOB 'bnum_*'"))
    db.close();return jobs
def focus():
    store=P/'focus_inventory.csv'
    if store.exists():return read(store)
    sys.path.insert(0,str(V/'scripts'))
    from common import uid
    wanted={'Z1778':{117,209,235,438},'Z2177':{139,586,846,897},'Z2188':{139,637,897}}
    ids=[]
    for q in read(G/'occurrences.csv'):
        if int(q['route_id']) in wanted.get(q['board'],[]):
            ids.append(dict(**q,source=str(G/'occurrences.csv'),source_sha256=sha(G/'occurrences.csv')))
    for q in read(G/'matched_endpoints.csv'):
        if int(q['route_id']) not in wanted['Z2188']:continue
        ids.append(dict(board='Z2188',route_id=q['route_id'],id=q['control_id'],part=q['control_first']+'..'+q['control_last'],
             kind='traditional',source=str(G/'matched_endpoints.csv'),source_sha256=sha(G/'matched_endpoints.csv')))
    assert len(ids)==11 and len({q['id'] for q in ids})==11
    o=V/'11_loss_aware_milp/O2/routes_ramp.json';digest=sha(o);base=load(o)['routes']
    for r in base:
        for i,x in enumerate(r['parts']):
            if x['kind']=='transition':
                if abs(abs(x['dz_mm'])-.45)>1e-7:continue
                tag='V450';h=1000*x['dz_mm']
            elif x['kind']=='through_ramp':
                tag=uid(x)[:20];h=None
                if tag not in (H209,H421):continue
            else:continue
            ids.append(dict(board='O2',route_id=str(r['route_id']),id=tag,part=str(i),kind=x['kind'],
                signed_transition_um=h,route_sha256=uid(r),part_sha256=uid(x),source=str(o),source_sha256=digest))
    assert Counter(q['id'] for q in ids if q['board']=='O2')=={H209:1,H421:1,'V450':9}
    assert sum(q.get('signed_transition_um')==-450. for q in ids)==5
    table(store,ids)
    return ids
def focus_progress(entries,plans,states):
    data={(q['id'],q['scope']):q for q in entries}
    rows=[]
    for z in focus():
        for sc in SC:
            q=data[z['id'],sc]
            target={t:plans[z['id'],t] for t in GRID if (z['id'],t) in plans}
            rows.append(dict(**z,scope=sc,status=q['status'],native_tier=q['tier'],native_db=q['value_db'],
                native_version=q['version'],grid_chain=q['observed_grids'],added_2026=q['version_2026_grids'],
                extra_planned=''.join(t for t in target if t not in q['planned_grids']),
                pending=' '.join(t for t,v in target.items() if states.get(v['id'])!='COMPLETED'),
                max_adjacent_db=q['max_adjacent_post_C_db'],max_control_db=q['max_same_grid_control_db'],
                max_control=q['worst_same_grid'],fft_F_db=q['fft_F_db'],method_gap_db=q['fft_cross_difference_db'],
                scope_of_claim='transported_frame_only' if z['id']=='V450' else 'local_subassembly',
                evidence=q['evidence_path']))
    table(P/'focus_route_evidence.csv',rows)
def observables(n,entries):
    records=[];summary=[];official=[]
    chain={(v['id'],v['scope']):v for v in entries}
    jobs={(q['name'],q['tier']):q for q in n if q['group']=='device' and q.get('fund_db') and q['tier'] in GRID}
    for q in entries:
        h=q['id'];sc=q['scope'];points=[jobs[h,t] for t in GRID if (h,t) in jobs]
        assert ''.join(q0['tier'] for q0 in points)==q['version_2026_grids']
        anchor=points[-1] if points else {}
        records.append(dict(id=f'grid_{h}_{sc}',structure=h,scope=sc,status=q['status'],
            reason=q['reason'],evidence=(P/'convergence.csv').relative_to(R).as_posix(),native_task_id=anchor.get('id'),
            data_scope='native discretization, metering and tested same-grid controls only',
            includes_2026_native=bool(points),component_type=q['kind'],tested=q['observed_grids'],
            measured_2026=q['version_2026_grids'],finest=q['tier'],finest_version=q['version'],value_db=q['value_db'],
            max_post_C_adjacent_db=q['max_adjacent_post_C_db'],max_same_grid_control_db=q['max_same_grid_control_db'],
            max_absolute_power_excess=q['max_power_excess'],worst_control=q['worst_same_grid'],
            cross_method_status=q['fft_agreement'],cross_method_difference_db=q['fft_cross_difference_db'],
            registered_plan_complete=q['plan_complete'],finest_evidence=q['evidence_path']))
    assert len(records)==398 and len({q['id'] for q in records})==398
    table(P/'grid_observables.science.csv',records)
    for sc in SC:
        for label,keys in [('all199',None),('catalogue184',{u['id'] for u in read(CV/'catalogue/selection.csv')}),
               ('priority49',{u['id'] for u in entries if flag(u['priority'])}),('O2_high_risk',HOT)]:
            for view in ('union','with_2026_points'):
                block=[u for u in records if u['scope']==sc and (keys is None or u['structure'] in keys) and
                       (view=='union' or u['includes_2026_native'])]
                passed=[u for u in block if u['status']=='CONVERGED']
                summary.append(dict(population=label,view=view,scope=sc,n=len(block),
                   **{k:sum(r['status']==k for r in block) for k in ('CONVERGED','UNCONVERGED','PARTIALLY_VALIDATED','UNRESOLVED')},
                   passed_and_cross_method_over005=sum(r['cross_method_status']=='UNCONVERGED' for r in passed),
                   passed_and_plan_complete=sum(flag(r['registered_plan_complete']) for r in passed)))
    table(P/'grid_science_summary.csv',summary)
    # Put only the finest *2026* main-grid process carrying each comparison into the upper dashboard.
    # Older/follower runs retain their individual readout classifications, with no repeated credit.
    for r in records:
        if r['scope']!='fund' or not r['native_task_id']:continue
        h=r['structure'];f,g=[chain[h,k] for k in SC]
        tests=[f['status'],g['status']]
        if tests==['CONVERGED']*2:stamp='CONVERGED'
        else:stamp=next(v for v in ['UNRESOLVED','UNCONVERGED','PARTIALLY_VALIDATED'] if v in tests)
        status_f=f['status'];status_g=g['status']
        descriptor=f"局部标架 BeamPROP 观察网格 {f['observed_grids']}，2026 计入 {f['version_2026_grids']}。基模 {status_f}，三模 {status_g}。独立方法与数据库准入另表。"
        official.append(dict(id=r['native_task_id'],status=stamp,evidence=(P/'convergence.csv').relative_to(R).as_posix(),
            reason=descriptor,structure=h,fund_status=status_f,guided_status=status_g,
            fund_vs_fft=f['fft_agreement'],guided_vs_fft=g['fft_agreement'],tested=f['observed_grids'],
            new_2026=f['version_2026_grids'],observation='grid_chain_and_existing_controls'))
    table(P/'screen.science.csv',official)
def planned(a,n,entries):
    alljobs=state()
    panels={f.name:read(f) for f in P.glob('*_index.csv')}
    plans={(q['name'],q['tier']):dict(q,panel=p) for p,rows in panels.items() for q in rows if q['category']=='device'}
    grid={(x['id'],x['scope']):x for x in entries}
    wanted=read(CV/'catalogue/selection.csv')
    complete={r['id']:r for r in n}
    inventory=[];panel=[]
    for r in wanted:
        h=r['id']
        for t in r['expanded_plan']:
            oldq=a.get((h,t));new=plans.get((h,t));k=new.get('id') if new else None
            v=complete.get(k)
            assert oldq is not None or new is not None,(h,t)
            rec=dict(id=h,tier=t,priority=r['priority'],legacy_source=oldq.get('archive') if oldq else None,
                native_task_id=k,stage=alljobs.get(k,'UNREGISTERED' if new else 'HISTORICAL_ONLY'),
                original_seen=bool(oldq),new_paired_readout=bool(v),paired_observation=bool(oldq or v),
                original_sha=oldq.get('monitor_sha256') if oldq else None,new_sha=v.get('monitor_sha256') if v else None,
                evidence=evidence(v or oldq),target_panel=new.get('panel') if new else None)
            assert rec['paired_observation']==(t in grid[h,'fund']['observed_grids'])
            inventory.append(rec)
    assert len(inventory)==789 and len({(q['id'],q['tier']) for q in inventory})==789
    table(P/'registered_grid_789.csv',inventory)
    for t in GRID:
        points=[q for q in inventory if q['tier']==t]
        panel.append(dict(tier=t,planned=len(points),original=sum(q['original_seen'] for q in points),
            new_paired=sum(q['new_paired_readout'] for q in points),retained=sum(q['paired_observation'] for q in points),
            remaining=sum(not q['paired_observation'] for q in points),unassigned=sum(not q['native_task_id'] and not q['original_seen'] for q in points)))
    table(P/'registered_grid_summary.csv',panel)
    focus_progress(entries,plans,alljobs)
    counts=[]
    for r in read(P/'recovery_map_930.csv'):
        k=r['task_id'];v=complete.get(k)
        counts.append(dict(legacy_key=r['legacy_key'],legacy_name=r['legacy_name'],legacy_tier=r['legacy_tier'],legacy_series=r['legacy_series'],
           decision=r['decision'],native_task_id=k,run=alljobs.get(k,'REUSED_HISTORICAL' if r['previous_output'] else 'UNREGISTERED'),
           paired_or_straight_review=bool(v or r['previous_output']),metering_status=v['status'] if v else None,
           evidence=evidence(v) if v else r['previous_output']))
    assert len(counts)==930
    table(P/'historical_recovery_state.csv',counts)
def update(a,n,entries):
    observables(n,entries)
    planned(a,n,entries)
if __name__=='__main__':update(old(),native(),read(P/'convergence.csv'))
