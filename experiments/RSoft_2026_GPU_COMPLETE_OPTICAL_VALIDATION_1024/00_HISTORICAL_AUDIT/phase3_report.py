"""Consolidate old pause-batch coverage and the paired 2026 reductions."""
from audit_common import *
import sqlite3
OUT=D/'legacy_phase3';T=PHASES[3]
def alternatives():
    prior=PHASES[2]
    verified=[]
    for r in rows(OUT/'unique_roles.csv'):
        if r['exact_verified_receipts']!='[]'or r['engine']!='beamprop':continue
        folder=prior/'01_s_bend_convergence'/r['name']
        for p in folder.glob('*/*/execution.json'):
            q=jread(p)
            if not q['success']:continue
            setup=q['parameters'];d=p.parent
            assert sha(d/'design.ind')==setup['input_sha256']==r['design_sha256']
            assert setup['auxiliary_sha256']==json.loads(r['auxiliary_hashes'])
            assert all(sha(d/k)==v for k,v in setup['auxiliary_sha256'].items())
            assert q['command'][-2:]==['monitor_step_size=25','num_threads=2']
            verified.append(dict(name=r['name'],role=r['role'],case=r['case'],source_path=str(d),execution_sha=sha(p),
                  auxiliary_sha=uid(setup['auxiliary_sha256']),input_sha=r['design_sha256'],out_mon_sha=sha(d/'out.mon'),out_fld_sha=sha(d/'out.fld')))
    assert len(verified)==2 and len({t['case']for t in verified})==1
    cwrite('legacy_phase3/Phase2_match.csv',verified)
    target=next(t for t in rows(prior/'01_s_bend_convergence/all_cases.csv')if t['height_um']=='700'and float(t['grid_offset'])==.5 and float(t['dx_um'])==.125)
    from phase3_measure import bpm,bpm_pair
    c=bpm(prior/target['path_straight'],0)
    p=bpm(prior/target['path_bend'],700)
    assessment,data=bpm_pair('H700_offset',{},dict(grid_um=.125),c,p,'2020.03')
    for t in data:
        tag=t['scope']
        t['monitor_error']=t['monitor_L_db']-float(target['l'+tag+'_db'])
        t['field_error']=t['field_L_db']-float(target['l'+tag+'_final_field_db'])
        assert max(abs(t['monitor_error']),abs(t['field_error']))<1.e-8
    cwrite('legacy_phase3/Phase2_match_observed.csv',data)
def arrivals():
    con=sqlite3.connect('file:'+(D.parent/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    try:jobs={k:(s,json.loads(x))for k,s,x in con.execute("select id,state,spec from jobs")}
    finally:con.close()
    lookup=defaultdict(list);pair=defaultdict(list);scientific=[];readings=[];controls=[];current=[]
    for t in rows(OUT/'role_map_2026.csv'):
        k=t['task'];label=t['case_label'];lookup[t['name']].append(t)
        pair[label].append(t)
    for label,two in pair.items():
        post='audit_phase3_read_'+label
        procs=[jobs[q['task']][0]for q in two];state=jobs[post][0]
        folders=[x['cwd']for x in two]
        folder=OUT/'results'/label
        readout=None
        if state=='COMPLETED':
            rt=jread(folder/'task.json')
            assert rt['rc']==0 and not rt['missing'] and rt['state']=='COMPLETED'
            for f in ('pair.json','metrics.csv'):assert sha(folder/f)==rt['outputs'][f]
            q=jread(folder/'pair.json');metrics=cread(folder/'metrics.csv');readout=q['verdict']
            assert len(metrics)==q['rows'] and {z['id']for z in q['receipts']}=={x['task']for x in two}
            for k in [post]+[a['task']for a in two if a['borrowed']=='False']:
                scientific.append(dict(id=k,status=readout,evidence=(folder/'metrics.csv').relative_to(D.parent).as_posix(),
                    reason='Paired, source-sensitive relative transmission checks. Any directional floor, geometry and adjacent-grid gates apply separately.'))
            if two[0]['engine']=='fullwave':readings.extend(metrics)
            else:controls.extend(metrics)
        current.append(dict(case_label=label,engine=two[0]['engine'],variant=two[0]['variant'],task_a=two[0]['task'],task_b=two[1]['task'],
                     state_a=procs[0],state_b=procs[1],post=post,post_state=state,paired_science=readout,evidence=folders))
    replay={a['name']:a for a in rows(OUT/'Phase2_match.csv')}
    index=[]
    for r in rows(OUT/'unique_roles.csv'):
        k=r['name'];success=r['exact_verified_receipts']!='[]';old_match=k in replay
        new=lookup[k]
        if success:disposition='PRESERVE_DIRECT_LEGACY'
        elif old_match:disposition='MATCHED_EARLIER_PHASE2_SOURCE_AND_RECEIPTS'
        elif r['engine']=='fullwave':disposition='REPLACE_UNVERIFIED_LOCAL_Z_WITH_GLOBAL_AND_LOCAL'
        else:disposition='REPLAY_AND_VERIFY_GLOBAL_FUND'
        assert success or old_match or new
        index.append(dict(name=k,role=r['role'],engine=r['engine'],batches=r['batches'],old_state=r['status'],original_design=r['design_sha256'],
            older_phase2_same_input=old_match,phase2_record=replay.get(k,{}).get('source_path'),historically_observed=success or old_match,
            disposition=disposition,program_2026=[q['task']for q in new],states=[jobs[q['task']][0]for q in new],
            paired_receipts=['legacy_phase3/results/'+q['case_label']+'/pair.json'for q in new if jobs['audit_phase3_read_'+q['case_label']][0]=='COMPLETED']))
    cwrite('legacy_phase3/reconciliation_56.csv',index)
    cwrite('legacy_phase3/pair_progress.csv',current)
    cwrite('phase3.science.csv',scientific,['id','status','evidence','reason'])
    if readings:cwrite('legacy_phase3/fullwave_2026.csv',readings)
    if controls:
        cwrite('legacy_phase3/H700_2026.csv',controls)
        by={(z['case_label'],z['scope']):z for z in controls}
        comparisons=[]
        for t in controls:
            case=t['case_label'];sc=t['scope']
            if case=='H700_reference':continue
            base='H700_TBC'if case=='H700_legacy_TBC'else'H700_reference'
            if (base,sc)not in by:continue
            a=by[base,sc];dif=float(t['field_L_db'])-float(a['field_L_db'])
            complete=t['strict_source_verified']==a['strict_source_verified']=='True'
            verdict='UNRESOLVED'if not complete else 'PARTIALLY_VALIDATED'if abs(dif)<=.005 and all(m['status']=='PARTIALLY_VALIDATED'for m in (a,t))else'UNCONVERGED'
            comparisons.append(dict(scope=sc,reference=base,alternative=case,relative_IL_change_db=dif,explicit_both=complete,
                        status=verdict,physical_meaning='matched terminal-field projection. Legacy source is a diagnostic only.'))
        if comparisons:cwrite('legacy_phase3/H700_checks.csv',comparisons)
    meta=dict(utc=utc(),original_states=Counter(r['old_state']for r in index),disposition=Counter(r['disposition']for r in index),
             distinct_roles=len(index),old_successful_including_Phase2=sum(t['historically_observed']for t in index),
             previously_uncovered=sum(not t['historically_observed']for t in index),
             previously_uncovered_with_2026_paired_reduction=sum(bool(t['paired_receipts'])and not t['historically_observed']for t in index),
             post_states=Counter(t['post_state']for t in current),readout_status=Counter(t['paired_science']for t in current if t['paired_science']),
             native_solver_states=Counter(jobs[t['task']][0]for z in pair.values()for t in z if not asbool(t['borrowed'])),
             absolute_directional_xt_count=0)
    jwrite('legacy_phase3/STATUS.json',meta);print(meta)
if __name__=='__main__':
    if '--verify'in sys.argv or not (OUT/'Phase2_match_observed.csv').exists():alternatives()
    arrivals()
