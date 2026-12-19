"""Resolve frozen and out-of-list historical panels against current evidence.
Panel denominators overlap and must never be summed into a job count.
"""
from audit_common import *
R=D.parent;SUB={int(p.name[:2]):p for p in R.glob('??_*')if p.is_dir()and p.name[:2].isdigit()}
def path(i,s):return SUB[i]/s
def rel(p):return p.relative_to(R).as_posix()
def mapped():
    # Table, primary key, observed predicate, scope predicate for scientific checks.
    catalog={
       'C_M_F_U':(6,'registered_grid_789','id tier','paired_observation','new_paired_readout'),
       'all_convergence_labels':(6,'strict_grid_review','id scope','passes_native','strict_screen'),
       'priority_grid_labels':(6,'strict_grid_review','id scope','passes_native','strict_screen'),
       'E_F_matched':(7,'equal_pose_coverage','pair','pair_both','pair_both'),
       'matched_route_arms':(7,'matched_route_coverage','route_id grid','arm_version','arm_version'),
       'matched_route_pairs':(7,'matched_route_coverage','route_id grid','paired','both_2026'),
       'full_route_predictions':(7,'comparison_coverage_52','model board route_id grid','covered','added_native_2026'),
       'orientation_polarization':(6,'axis_coverage','test transform id first_tier target_id second_tier scope','observed','observed'),
       'reverse_vertical':(6,'vertical_coverage','id scope','covered','covered'),
       'receiver_window':(5,'exit_evidence','id case','exit_or_archive','all_quadratures_pass_5e_6'),
       'model_comparisons':(6,'model_coverage_120','split scope method','panel_present','full_group_verified'),
       'local_process_boards':(6,'process_coverage','board scenario','current_complete','independently_recomputed')}
    specs=jread(D/'SCOPE_AUDIT.json')['matrices']
    assert set(catalog)==set(specs)
    summary=[];detail=[]
    for matrix,(sec,ledger,names,predicate,secondary)in catalog.items():
        plan=specs[matrix];source=D/'scope'/plan['file'];target=path(sec,ledger+'.csv')
        original=cread(source);fresh=cread(target)
        assert len(original)==plan['requested']
        key=lambda r:tuple(r[k] for k in names.split())
        rows0={}
        for i,r in enumerate(fresh,2):
            if ledger=='equal_pose_coverage'and r['grid']!='M':continue
            k=(r['name'],r['mode'])if ledger=='exit_evidence'else key(r)
            assert k not in rows0
            rows0[k]=(i,r)
        current=[];old_digest=sha(source);target_digest=sha(target)
        for i,x in enumerate(original,2):
            k=key(x);line,r=rows0.get(k,(None,None))
            prior=asbool(x['available'])
            assert r or ledger=='exit_evidence'and prior,(matrix,k)
            if ledger=='exit_evidence':
                present=bool(r)or prior
                if r:
                    metric=max(abs(float(r['r_projected'])-float(r['r_monitor'])),abs(float(r['delta_inner'])),abs(float(r['delta_trapezoid'])))<5.e-6
                    note='independent receiver-control readout'
                else:metric=asbool(x['all_quadratures_pass_5e_6']);note='archived original or continuation pair'
            elif ledger=='equal_pose_coverage':
                present=metric=int(r['n_2026_arms'])==2;note='two native M arms required'
            elif predicate=='arm_version':
                present=metric=bool(r[x['tag']+'_version']);note=x['tag'];k=(x['tag'],*k)
            elif predicate=='panel_present':
                present=bool(r['panel']);metric=asbool(r['full_group_verified'])
                note='Model score exists. Complete holdout coverage is a separate criterion.'
            else:
                present=asbool(r[predicate]);metric=int(r['native_2026_arms'])==2 if secondary=='both_2026' else asbool(r[secondary]);note=predicate
            evidence={a:b for a,b in (r or{}).items()if b and a in ('native_status','version','first_tier','second_tier','stage','first_keys','second_keys','source','strict_screen_gaps','native_task_id','task','evidence','E_evidence','F_evidence','Z2177_evidence','Z2188_evidence','monitor_sha','field_sha')}
            item=dict(matrix=matrix,old_key=list(k),old_table=rel(source),old_line=i,old_met=prior,current_table=rel(target),
              current_line=line,current_criterion=predicate,current_met=present,newly_met=not prior and present,secondary_criterion=secondary,
              secondary_met=metric,detail=note,context=evidence)
            current.append(item)
        assert sum(r['old_met']for r in current)==plan['old_available']
        detail.extend(current)
        summary.append(dict(matrix=matrix,denominator=plan['requested'],original_met=plan['old_available'],
                previously_missing=plan['missing'],current_met=sum(r['current_met']for r in current),newly_met=sum(r['newly_met']for r in current),
                pending_or_not_met=sum(not r['current_met']for r in current),current_criterion=predicate,secondary_criterion=secondary,
                secondary_met=sum(r['secondary_met']for r in current),old_table=rel(source),old_sha=old_digest,
                active_table=rel(target),active_sha=target_digest,
                note='Row coverage except for native grid labels. A detected result alone is not scientific acceptance.'))
    cwrite('scope/active_matrix_rows.csv.gz',detail)
    cwrite('scope/active_matrix_summary.csv',summary)
    return summary
E={
 'baseline':['00/FREEZE_AUDIT.json','00/ARCHIVE_CHECK.json','00/source/SOURCE_DECISIONS.json'],
 'historical':['00/legacy_phase3/reconciliation_56.csv','00/legacy_phase3/role_map_2026.csv','00/failures/native_flagged_86.csv'],
 'launch':['00/source/priority_launch_review.csv','00/source/specific_field_review.csv','00/source/B_oblique_manifest.csv','00/source/I_launch_plan_24.csv'],
 'calibration':['02/calibration_gates.csv','02/power_calibration.csv','02/standards_results.csv'],
 'directional':['03/directional_gates.csv','03/observed_incident.csv','03/source_mode_inventory.csv'],
 'interlayer':['04/fem_cases.csv','04/parallel_native.csv','04/section_controls.csv'],
 'proximity':['05/open_individual.csv','05/exposure_pairs.csv','00/xt_recovery_plan.csv','00/source/serial_pair_observations_35.csv'],
 'exit':['05/exit_evidence.csv','00/scope/receiver_16.csv','00/receiver_window_replay_9.csv'],
 'bend':['06/registered_grid_789.csv','06/strict_grid_review.csv','06/single_factor_controls.csv','00/legacy_phase3/role_map_2026.csv'],
 'orientation':['06/axis_coverage.csv','06/vertical_coverage.csv','00/extra_native_manifest.csv'],
 'model':['06/model_coverage_120.csv','07/comparison_coverage_52.csv'],
 'rise':['07/equal_pose_coverage.csv','07/sweep_coverage_186.csv','07/site_whole_controls.csv'],
 'routes':['07/matched_route_coverage.csv','07/O2_native_coverage.csv','07/complete_route_grid_changes.csv'],
 'angle':['08/migration_ledger.csv','08/p1h_pairs_2026.csv','08/p1h_global_pairs.csv','08/p1h_launch_z_effect.csv','00/crossing_329_raw_pair_replay.csv'],
 'geometry':['09/route_identity_2048.csv','09/priority_events.csv','00/source/original_geometry_checks.csv'],
 'multiple':['09/single_inputs.csv','09/joint_699_native.csv','09/route699_plan.csv','09/midpoint_interference.csv'],
 'process':['06/numeric_schedule.csv','06/process_coverage.csv','00/WAVE_PLAN.json','00/wave_missing_10040.csv.gz'],
 'boards':['11/board_catalog.csv','11/board_matrix.py','10/compile_v4.py'],
 'reports':['15/rolling.py','13/figures.py','00/references/static_redirects.csv'],
 'queues':['00/stopped_queues_rechecked.csv','00/source/queue_inventory.csv','00/frozen_947_audit.csv','00/current_mapping_947.csv']}
def evidence(tag):return [rel(path(int(x[:2]),x[3:]))for x in E[tag]]
def line_assignment(n):
    if n in (2,3,4,37,59):return 'baseline'
    if n in (5,6,7,43,44,45,46,47,48,49,50,53,54):return 'geometry'
    if n in (8,18,19,20,23):return 'rise'
    if n in (9,10,12,13,14,15,16,17,24,25,26):return 'bend'
    if n==11:return 'launch'
    if n in (21,22,38,58):return 'routes'
    if n in (27,28):return 'orientation'
    if n in (29,30):return 'exit'
    if n in (31,32):return 'model'
    if n in (33,34,35,36,39,42):return 'boards'
    if n==40:return 'proximity'
    if n==41:return 'directional'
    if n in (51,52):return 'process'
    if n in (55,56,57):return 'queues'
    if n in (60,61,62):return 'reports'
    raise ValueError(n)
def route_line(t):
    project=t['project'];prefix=t['source'].split('/')[0]
    if project=='CROSSING':return 'angle'
    if project=='Phase5':
        letter=prefix.split('_')[0]
        m={'A':'baseline','B':'launch','C':'bend','D':'orientation','E':'launch','F':'bend','G':'calibration','H':'angle','I':'directional','J':'multiple','K':'multiple','L':'interlayer','M':'routes','N':'boards','O':'multiple','P':'process','Q':'boards'}
        if letter in m:return m[letter]
    key=(t['source']+' '+t['text']).lower()
    if project in ('ZERO','INCLINED'):return 'geometry'
    if re.search(r'launch|basis|激励|发射|入射模式',key):return 'launch'
    if re.search(r'geometry|port_pose|几何|几何约束',key):return 'geometry'
    if re.search(r'phase_split|stress|fab_|fabrication|工艺|stress|材料波动|制造',key):return 'process'
    if re.search(r'pause|stop|queue|冻结|脚本停止|pending|中断|defer',key):return 'historical'if project=='Phase3'else'queues'
    if re.search(r'calibration|normalization|功率归一|绝对功率|poynting',key):return 'calibration'
    if re.search(r'cluster|多交叉|连续交叉|真实交叉|相邻交叉',key):return 'multiple'
    if re.search(r'board|整板|network|整网|1024|database|数据库',key):return 'boards'
    if re.search(r'angle|crossing|角度|交叉|fdtd|fullwave|time_window',key):return 'angle'
    if re.search(r'xt_|xtalk|crosstalk|串扰|邻近|邻芯|proximity|neighbor',key):return 'proximity'
    if re.search(r'coupler|layer_gap|层间|supermode|femsim|超模',key):return 'interlayer'
    if re.search(r'polarization|vertical|方向|偏振|orientation|方向',key):return 'orientation'
    if re.search(r'模型|model_|拟合|holdout',key):return 'model'
    if re.search(r'receiver|接收面|handoff|escape',key):return 'exit'
    if re.search(r'route|通道|路径|整路',key):return 'routes'
    if re.search(r'等位姿|sweep|controlled_d|bend_in|弯中',key):return 'rise'
    if re.search(r'bend|bpm|beamprop|弯|升降|网格|grid|收敛|convergence',key):return 'bend'
    return 'historical' if project in ('Phase1','Phase2','Phase3','Phase4')else'baseline'
def cues():
    targets=[];hints=[];ledgers=[]
    for r in rows(D/'scope/frozen_status_sha256.csv'):
        n=int(r['original_line']);tag=line_assignment(n)
        limit={42:'A screened board matrix is not a complete set of direct native channel-pair measurements.',
               54:'Earlier G3 geometry certification remains a separate question. New optical measurements cannot certify those legacy layouts.',
               20:'186 individual arms and 93 matched M pairs are different denominators.',
               30:'Seven available at freeze, nine when later receipts are included. Check all quadratures separately.',
               11:'Local mode files require independent source checks, including negative controls.'}.get(n,'Historical baseline and active evidence are kept separate.')
        targets.append(dict(**r,area=tag,active=evidence(tag),limitation=limit))
    for j,r in enumerate(rows(D/'source/plan_and_limitation_lines.csv.gz'),2):
        area=route_line(r);hints.append(dict(index_line=j,project=r['project'],source=r['source'],line=r['line'],kind=r['kind'],labels=r['labels'],
                  review_index=area,current_contacts=evidence(area),count_as_job=False,
                  scope='Archive statement indexed by topic. Refer to explicit panel or job keys for a completion claim.'))
    for r in rows(D/'source/queue_inventory.csv'):
        q=r['queue']
        if r['scope']=='frozen_explicit_targets':tag='queues'
        elif q in ('wave_stress','fab_B','fab_check','fab_library','fab_priority','planar')or q.startswith(('sem_','phase_split','isolated_','peak_')):tag='process'
        elif q in ('footprint','plane_change','orientation','vertical_extrema','vertical_index','vertical_peak'):tag='orientation'
        elif q in ('launch_verify','bpm_align','bpm_low'):tag='launch'
        elif q in ('controlled_D','site_alternatives')or q.startswith('sweep_'):tag='rise'
        elif q in ('escape','radiation_exit'):tag='exit'
        elif q in ('fw_checked','bpm_cross','event_mirror'):tag='angle'
        elif q.startswith(('fem_','modal_pair')):tag='interlayer'
        elif q.startswith(('cluster','event_joint','junction4')):tag='multiple'
        elif q.startswith(('xt_','open_pair','material_xt','neighbor')):tag='proximity'
        elif r['scope']=='early_or_alternate_native_plan':tag='bend'
        else:tag='baseline'
        ledgers.append(dict(queue=q,scope=r['scope'],historical_plan=r['plan'],counter=r['checkpoint_counter'],
              expected=r['checkpoint_total'],primary_area=tag,links=evidence(tag),
              separate_input_mapping='00_HISTORICAL_AUDIT/source/other_queue_crosswalk.csv'if r['scope']=='early_or_alternate_native_plan'else None))
    cwrite('scope/frozen_status_followup.csv',targets)
    cwrite('scope/report_and_script_lookup.csv.gz',hints)
    cwrite('scope/queue_followup_116.csv',ledgers)
    return dict(historical_status_rows=len(targets),indexed_report_and_code_cues=len(hints),queue_groups=len(ledgers),
          missing_evidence_files=sorted(set(p for tag in E for p in evidence(tag)if not(R/p).is_file())))
def main():
    panels=mapped();anchors=cues()
    result=dict(utc=utc(),matrix_count=len(panels),**anchors,
        note='Nonadditive review denominators. Report and script hits are a topic index. The original and current evidence rows, not the topic labels, establish coverage.')
    jwrite('scope/ACTIVE_REVIEW.json',result);print(result)
if __name__=='__main__':main()
