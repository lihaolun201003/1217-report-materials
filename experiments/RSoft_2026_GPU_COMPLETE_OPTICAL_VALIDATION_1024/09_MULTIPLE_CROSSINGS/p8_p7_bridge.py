"""Join reference protocols and actual directions without relabeling legacy results."""
from p8_common import *
A=ROOT.parent/'08_CROSSING_ANGLE_RESEARCH'
B=ROOT.parent/'03_DIRECTIONAL_CROSSTALK'
X=A/'reconstructed'
def f(r,k):return None if not r or r[k]=='' else float(r[k])
def true_circles():
    table0=[]
    for row in rows(ROOT/'event_map_5098.csv.gz'):
        key=float(row['angle_deg']);gap=key-75.
        if abs(gap)>.5:continue
        label=row['original_branch']
        assert row['shape']!='line_line'
        table0.append({**{k:row[k]for k in ('case_name','board','event','source','neighbor','shape','angle_deg','folded_deg','alignment',
               'paired_location_key','canonical_case','is_alias','undirected_key','canonical_event','physical_location_weight','physical_crossing_weight',
               'original_branch','mirror_to_positive_fold','primary_kappa_before_inv_mm','primary_kappa_after_inv_mm',
               'aligned_neighbor_kappa_before_inv_mm','aligned_neighbor_kappa_after_inv_mm')},'angle_minus_75':gap,
               'corresponding_exit_branch':label,'corresponding_entry_branch':'P4'if label=='P3'else'P3',
               'angle_exact':abs(gap)<1.e-7,'eligible_for_direct_reuse':False,'absolute_xt_db':None,
               'scope':'nearest-degree inventory only. No interpolation or assignment of a measured XT level.'})
    table0.sort(key=lambda x:(abs(x['angle_minus_75']),x['case_name']))
    table('near_75_reference_events.csv',table0)
    return table0
def bridge():
    q=cread(D/'crossing_320_reusable_pairs.csv')
    assert len(q)==len({r['pair_identity_sha256']for r in q})==320
    history={(r['case_id'],r['port'],float(r['distance_um'])):r for r in rows(D/'crossing_raw_observables.csv')
       if r['solver']=='FullWAVE'and r['mode']=='fund'and r['port']in ('P3','P4')and asbool(r['historical_pair_retained'])}
    launch={(r['case_id'],r['role']):r for r in rows(A/'launch_revision.csv')if r['source']=='P3'}
    near={r['case_id']:r for r in rows(X/'p1h_declared/p1h_all_pairs.csv')if r['family']=='P1'}
    gates=[r for r in rows(B/'directional_gates.csv')if r['series']=='far'and r['source']=='P1'and r['port']in ('P3','P4')and r['role']=='branch']
    gl={}
    for r in rows(A/'roles_ports.csv'):
        if r['series']=='P3_GL'and r['signal']=='baseline'and r['scope']=='fund'and r['plane']=='1'and r['port']in ('P3','P4'):
            gl[r['case_id'],r['port']]=r
    output=[]
    for row in gates:
        h=float(row['h']);p=row['port'];a=float(row['angle'])
        if a not in (45.,60.,75.,90.):continue
        name=f'a{a:g}_g{h:.2f}'
        before=history.get((name,p,10.))
        if not before:continue
        baseline=name+'_baseline'
        lo=launch[baseline,'control'];hi=launch[baseline,'pair']
        old=next(r for r in q if r['pair_identity_sha256']==before['pair_identity_sha256'])
        assert old['pair_ind_sha256']==hi['original_sha']and old['control_ind_sha256']==lo['original_sha']
        if name in near:
            assert near[name]['control']==lo['task']and near[name]['pair']==hi['task']
        active=row['active'];d=B/'jobs'/active[5:];m=jread(d/'meta.json');j=jread(d/'task.json')
        assert m['src']=='P1'and m['angle']==a and m['h']==h and j['id']==active and j['state']=='COMPLETED'
        assert sha(d/'design.ind')==j['inputs']['design.ind']
        other=gl.get((baseline,p))
        if other:assert other['control']==lo['task']and other['pair']==hi['task']
        obs={k:row[k]for k in ('domain','key','source','port','mode','angle','h','active','blank','readout','radii','readings',
          'center_db','plane_span_db','launch_pass','margin_min_db','limit_db','projection_max_delta_db','projection_screen',
          'plane_screen','coarser_h','coarser_center_delta_db','coarser_delta_max_db','adjacent_screen','status','checks')}
        raw=before['xt_candidate_db']
        output.append(dict(**obs,reference_case=name,legacy_320_pair=old['pair_identity_sha256'],legacy_protocol='scalar monitor amplitude squared, 10 um',
            legacy_role=before['mode'],legacy_origin=old['origin_rows'],legacy_resolution=before['diagnostic_status'],legacy_conditional_center_db=raw,
            legacy_detection_line_db=before['conditional_line_db'],legacy_absolute_xt_db=None,P1_in_08=name in near,
            P3_in_08=baseline,GL_control=lo['task'],GL_pair=hi['task'],GL_position_um=hi['position_um'],GL_launch='WGMODE',
            GL_task_result_ready=other is not None,GL_raw_center_db=f(other,'pair_raw_db'),
            GL_resolution=(other or{}).get('terminal_status'),GL_conditional_db=f(other,'conditional_candidate_db'),
            far_source=m['launch']['launch_type'],far_file=m['launch'].get('launch_file'),far_position_um=m['launch']['launch_position_z'],
            far_ct_um=m['ct'],far_half_y=m['half'],far_h=h,far_input_sha=j['inputs']['design.ind'],
            activated_as_replacement=False,validated_for_absolute_xt=False,reverse_launch=False,
            note='Different incident source, port distance, run duration and vector normalization. Branch at P4 is not a P4 launch.'))
    if output:table('angle_protocol_bridge.csv',output)
    sites=true_circles()
    m75=[r for r in output if float(r['angle'])==75 and float(r['h'])in (.1,.12,.15)]
    assert len(m75)>=8
    table('angle_75_protocols.csv',m75)
    summary=dict(historical_pairs=len(q),historical_ledgers=Counter(t['solver']for t in q),new_control_group_rows=len(output),
        n_75_protocol_rows=len(m75),n_event_rows_near_75=len(sites),n_event_exact_75=sum(x['angle_exact']for x in sites),
        closest_angle=sites[0]['angle_deg'],nearest_real_event=sites[0]['case_name'],closest_branch=sites[0]['corresponding_exit_branch'],
        unique_nearest_degree=sum(int(x['physical_crossing_weight'])for x in sites),links_replacing_historical=0,
        source_files={str(p):sha(p)for p in (D/'crossing_320_reusable_pairs.csv',D/'crossing_raw_observables.csv',A/'launch_revision.csv',
              X/'p1h_declared/p1h_all_pairs.csv',B/'directional_gates.csv',A/'roles_ports.csv',ROOT/'event_map_5098.csv.gz')},
        scope='75-degree candidates are conditional directional diagnostics for straight lines. Full route aliases do not imply optical equivalence to this benchmark.')
    save('ANGLE_PROTOCOL_BRIDGE.json',summary)
    return summary
if __name__=='__main__':
    print({k:v for k,v in bridge().items()if k!='source_files'})

