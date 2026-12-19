"""Map the 72 non-deck P3 cases and 40 external P4 contexts, without editing their old indices."""
from angle_revision import *
B=ROOT/'03_DIRECTIONAL_CROSSTALK';Y=X/'p1h_yaw'
def fullstatus():
    db=sqlite3.connect('file:'+(ROOT/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    try:return {k:s for k,s in db.execute("select id,state from jobs")}
    finally:db.close()
def contexts(status):
    old={(r['case_id'],r['role']):r for r in rows(X/'p1h_legacy_receipts.csv')if r['family']=='P1'}
    p1={r['old_original_sha256']:r for r in rows(X/'p1h_declared/registration_287.csv')if r['family']=='P1'}
    results=[]
    for q in rows(X/'P4_external_P1_40.csv'):
        case=q['case_id'];matches=[];tasks=[];legacy=[];witness=[]
        for k in ('control','pair'):
            h=q[k+'_sha256']
            inp=X/q[k+'_relative_ind']
            assert sha(inp)==h
            r=p1.get(h)
            if r:
                assert r['role']==k and r['case_id']==case
                assert sha(ROOT/r['cwd']/'design.ind')==r['design_2026_sha256']
                matches.append(r['design_2026_sha256']);tasks.append(r['task'])
            prior=old.get((case,k))
            if prior:
                legacy.append(prior['path']);witness.append(prior['output_sha256'])
        assert len(matches) in (0,2)and len(legacy)in (0,2)
        if tasks:action='REVISED_GL_REFERENCE';summary='Same input template under corrected global plus local launch. Physical observation limits remain.'
        elif legacy:action='HISTORICAL_SOURCE_ONLY';summary='Archived .tmn replayed under its legacy local declaration. This is not source-matched to corrected long-domain launches.'
        else:
            assert q['status_in_final_p1']=='superseded_unlaunched'
            action='SUPERSEDED_SHORT_PLAN';summary='Historical short design superseded. Keep its input fingerprint. Do not revive the unverified local launch.'
        results.append(dict(job_id=q['p4_job_id'],case_id=case,original_context=q['p4_legacy_state'],verified_class=q['status_in_final_p1'],
            minimum_aperture_margin_um=q['minimum_aperture_margin_um'],old_control=q['control_sha256'],old_pair=q['pair_sha256'],
            legacy_monitor_folders=legacy,legacy_monitor_sha=witness,global_tasks=tasks,global_inputs=matches,stage=[status.get(k)for k in tasks],disposition=action,reason=summary))
    assert len(results)==40
    cwrite('source/P4_external_contexts_40.csv',results)
    return results
def adjacent(status):
    out=[]
    current={r['case_id']+'_'+r['role']:r for r in rows(X/'P3_roles.csv')}
    targets={r['registered_case']+'_'+r['role']:r for r in rows(Y/'roles_96.csv')}
    for r in rows(B/'fixed_designs.csv'):
        if r['series'] not in ('bisect','farShift'):continue
        tag=r['id'];path=B/'jobs'/tag.removeprefix('port_');m=jread(path/'meta.json')
        case=f"a{int(float(r['angle']))}_g{float(r['h']):.2f}";role='pair'if m['active']else 'control'
        source=path/'design.ind';s=sha(source)
        candidate=case+('_yaw_22.5' if r['series']=='bisect'else'_shift_x0.25_z0.25')
        if r['series']=='bisect':
            alt=targets[candidate+'_'+role];match=alt['id']
        else:
            ref=current[candidate+'_'+role]
            assert ref['level']=='0.25,0.25' and float(m['shift'])==.25
            match=next(z['task']for z in rows(A/'launch_revision.csv')if z['case_id']==candidate and z['role']==role)
        out.append(dict(known_task=tag,known_state=status[tag],series=r['series'],role=role,source=m['src'],rotation_deg=m['rot'],box_shift_fraction=m['shift'],
             angle_deg=m['angle'],h=m['h'],source_radius_um=m['source_radius'],source_method=m['method'],monitor_radii_um=m['plane_radius'],pml_um=m['pml'],
             stop_ct_um=m['ct'],registered_sha=r['sha'],actual_design_sha=s,sha_same=s==r['sha'],p3_case=candidate,p3_task=match,
             p3_status=status.get(match,'DESIGN_ONLY'),p3_source_radius_um=14,p3_method='WGMODE',p3_monitors_um=[8.,10.,12.],p3_pml_um=2.,p3_ct_um=150.,
             source_or_plane_match=False,decision='Use as a separate distant-plane witness. Requested grid or yaw alone does not establish identical excitation and readout geometry.'))
    assert len(out)==12
    cwrite('source/P3_external_geometry_checks_12.csv',out)
    return out
def p3(status):
    ids={(r['case_id'],r['role']):r for r in rows(X/'P3_no_deck_72_roles.csv')}
    act={(r['registered_case'],r['role']):r for r in rows(Y/'roles_96.csv')}
    indices={(r['registered_case'],r['role']):r for r in rows(Y/'material_references_348.csv')}
    fw={(r['case_id'],r['role']):r for r in rows(A/'launch_revision.csv')if r['source']=='P3'}
    available={(r['control'],r['role']):r for r in rows(A/'index_actual.csv')}
    supplemental={r['case_id']:r for r in rows(A/'p1h_yaw_plans_64.csv')}
    locations={'port_coordinates':'signed_lab_integral, rotation_identity_error, net_dft, quadrature_relative_error',
            'mode_projection':'fit_gram, observable_cond, weighted_residual, orthogonality_remainder, raw and projected powers',
            'power_normalization':'incident_guided, incident_fund, input_fund_fraction, behind_fraction, guided_ratio, fund_ratio, flux_ratio'}
    result=[]
    for key,r in ids.items():
        name,role=key;sig=r['signal'];base=r['baseline'];request=base+'_baseline'
        path='';target='';legacy='';post='';field='';idx='';flags=[]
        if sig=='index_diagnostic':
            v=available[key];idx=v['id']
            src=A/'roles'/idx
            assert v['source_sha']==r['base_sha']==sha(src/'design.ind') and v['ipf_sha']==sha(src/'out.ipf')
            path=(src/'out.ipf').relative_to(ROOT).as_posix()
            notes='Native CAD index slice recovered with its signed grid. This is not the material tensor at staggered Yee locations.'
            criterion='index_actual.csv and reconstructed/p1h_yaw/zero_index_replay.csv'
        else:
            if sig in ('yaw_deg','conformal_mesh'):request=name
            u=act[request,role]
            assert u['original_sha256']==r['base_sha'] and u['mode_files_sha256']==r['auxiliary_sha']
            target=u['id'];idx=indices[request,role]['index_task']
            post='p1h_yread_'+target[4:-1]
            path=u['cwd']+'/design.ind';assert sha(ROOT/path)==u['declared_ind_sha256']
            field='08_CROSSING_ANGLE_RESEARCH/reconstructed/p1h_yaw/read/'+target[4:-1]
            if sig=='yaw_deg':
                criterion='Rotated global/local WGMODE, signed port normals and all 12 field planes versus the matched blank.'
                notes='Preserve launch checks, including the backward fraction and the oblique field model. Positive rotation about y.'
            elif sig=='conformal_mesh':
                criterion='Actual index against explicit centre-sampled xz mask with y unchanged. Matched straight and crossing.'
                notes='Proxy only. Automatic conformal subcell remains active. No documented internal switch was identified.'
                flags.append('INTERNAL_SWITCH_UNVERIFIED')
            else:
                pair=fw[base+'_phasors',role];legacy=pair['task']
                assert pair['original_sha']==r['phasor_sha']
                criterion=locations[sig]
                notes='Four original complex ports at 10 um plus common 8, 10 and 12 um phasor acquisition. Different P1 sign and DFT controls stay distinct.'
                flags.append('ABSOLUTE_CALIBRATION_NOT_ESTABLISHED')
        extra=supplemental.get(name,{})
        result.append(dict(case_id=name,role=role,baseline=base,signal=sig,prior_reason=r['empty_input_reason'],contract=criterion,
          current_source=path,supplementary_task=target,task_state=status.get(target,'DESIGN_ONLY')if target else '',
          verification_job=post,verification_state=status.get(post,'DESIGN_ONLY') if post else '',result_folder=field,
          index_task=idx,index_state=status.get(idx),GL_phasor_task=legacy,GL_state=status.get(legacy,'')if legacy else '',
          supplemental_evidence=extra.get('evidence','index_actual.csv'),contract_status=extra.get('status','exported_XZ_only'),
          completed_pair_check=extra.get('id'),pair_check_state=status.get(extra.get('id'),''),flags=flags,limitations=notes))
    assert len(result)==144
    cwrite('source/P3_non_deck_144_roles.csv',result)
    return result
def grid(status):
    out=[]
    for v in rows(Y/'registered_grid_phase_252.csv'):
        k=v['physical_source'];ikey=v['index_task']
        out.append(dict(case_id=v['registered_case'],role=v['role'],phase_x=v['requested_x_fraction'],phase_z=v['requested_z_fraction'],
              physical_deck=v['GL_design'],unchanged_except_domain=v['unchanged_except_box_phase'],input_sha=v['GL_sha'],
              fullwave_task=k,solver_state=status.get(k,'CONDITIONAL_NOT_QUEUED'),index_task=ikey,index_state=status.get(ikey),
              signal='P3 lattice shift. The aperture positions and structure stay fixed, the outer boundary shifts with the grid.'))
    assert len(out)==252
    cwrite('source/P3_shift_252_roles.csv',out)
    return out
def main():
    status=fullstatus();ext=contexts(status);same=adjacent(status);other=p3(status);lattice=grid(status)
    audit=cread(A/'p1h_arrival_P4_156.csv')
    plans=cread(A/'p1h_steady_plan.csv')
    timed=Counter(t['task']for t in rows(A/'p1h_steady_roles.csv')if t['signal']=='net')
    seen=Counter(r['task']for r in plans)
    cwrite('source/angle_launch_and_time_600.csv',[dict(**r,solver_state=status.get(r['task'],'preserved_not_registered'),
        role_references=seen[r['task']],read_steady_net_references=timed[r['task']],
        has_source_overlap=(int(r['source_core_intersections'])>0 if r['source_core_intersections']else None),
        interpreted_as_temporal=(r['engine']=='fullwave'),
        evidence='08_CROSSING_ANGLE_RESEARCH/reconstructed/p1h_arrival/README.md')for r in plans])
    old={r['id']:r for r in rows(A/'p1h_arrival_P4_observed.csv')if 'id'in r}
    cwrite('source/P4_timing_156.csv',[dict(**r,current_task_status=status.get(r['task'],'preserved_not_registered'),
       observed_timing_available=r['task']in old,evidence='08_CROSSING_ANGLE_RESEARCH/p1h_arrival_P4_observed.csv')for r in audit])
    data=dict(utc=utc(),external_P4=Counter(r['disposition']for r in ext),far_03=Counter(r['series']for r in same),
      different_source_or_observation=sum(not r['source_or_plane_match']for r in same),non_deck_cases=len(set(v['case_id']for v in other)),
      non_deck_roles=Counter(v['signal']for v in other),index_states=Counter(v['index_state']for v in other),
      shift_roles=Counter(v['solver_state']for v in lattice),shift_position_verifications=Counter(v['index_state']for v in lattice),
      P4_timing_roles=len(audit),P4_timing_satisfied_bound=sum(asbool(r['conservative_pass150'])for r in audit),
      source_checks=len(plans),source_intersection_pair_cases=sum(int(r['source_core_intersections']or 0)>0 and r['role']=='pair' for r in plans),
      separate_stationary_roles=sum(r['engine']=='beamprop'for r in plans),time_checks_unique_tasks=len(timed),
      P4_timing_observed=len(old),P4_timing_control_min_margin_um=min(float(r['conservative_margin'])for r in audit),
      note='Distinct plan references can share one phasor acquisition. Index-only tasks are not propagations. Never merge the two source definitions by final task name.')
    jwrite('source/ANGLE_SUPPLEMENT.json',data);print(data)
if __name__=='__main__':main()
