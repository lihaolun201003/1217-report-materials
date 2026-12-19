"""Collect scheduler receipts and readouts for the P3 yaw and phase controls.

No solver or material generation is invoked. Physical completion, local diagnostics,
three-plane stability and two-grid agreement remain separate decisions.
"""
from p1h_yaw import *
from p1h_yaw_width import extract
import sqlite3,traceback
IL=0.005
XT=1.0
RES='UNRESOLVED'
UNC='UNCONVERGED'
PAR='PARTIALLY_VALIDATED'
OK='COMPLETED'
SIGNALS={'port_coordinates','mode_projection','power_normalization'}
def snapshot():
    db=sqlite3.connect('file:'+(ROOT/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    try:q={k:dict(state=s,spec=json.loads(spec),rc=rc)for k,s,spec,rc in db.execute(
       "select id,state,spec,rc from jobs where id glob 'p1h_y*' or id glob 'idx7_*' or id glob 'angf_*' or id glob 'angz_*' or id glob 'p1h_z*'")}
    finally:db.close()
    return q
def project_path(p):return str(p.relative_to(ROOT).as_posix())
def receipt(item,ident,refresh=False):
    spec=item['spec'];assert item['state']==OK and item['rc']==0
    d=ROOT/spec['cwd'];rec=jread(d/'task.json')
    assert rec['state']==OK and rec['id']==ident==spec['id'] and rec['rc']==0 and not rec['missing']
    assert rec['cmd']==spec['cmd'] and rec['cwd']==spec['cwd']
    if 'design.ind'in rec['inputs']:assert rec['inputs']['design.ind']==sha(d/'design.ind')
    for f in spec['expects']:
        assert f in rec['outputs'] and (d/f).is_file()
        if refresh or spec['lane']!='gpu':assert sha(d/f)==rec['outputs'][f]
    return d,rec
def number(v,key):
    if v is None or v.get(key) in ('',None):return None
    x=float(v[key])
    return x if math.isfinite(x)else None
def convert(rows,k,absolute=False):
    q=[number(r,k) for r in rows]
    return [abs(x)if absolute else x for x in q if x is not None]
def peak(rows,k):return max(convert(rows,k,True),default=None)
def minimum(rows,k):return min(convert(rows,k),default=None)
def at_most(x,y):return x is not None and abs(x)<=y
def joint_status(states):
    return RES if any(s==RES for s in states)else UNC if any(s==UNC for s in states)else PAR if all(s==PAR for s in states)and states else 'PENDING'
def decision(ident,s,p,note):return dict(id=ident,status=s,evidence=project_path(p),reason=note)
def problem(k,e,stage):return dict(id=k,stage=stage,exception=repr(e),trace=traceback.format_exc())
def records(tasks,refresh,issues):
    science={};index={};tables={};phases={};log=[]
    for r in rows(Y/'zero_index_replay.csv'):index[r['id']]=r
    for k,value in tasks.items():
        if value['state']!=OK or not k.startswith('p1h_y'):continue
        try:
            d,t=receipt(value,k,refresh)
            if t['lane']!='post':
                log.append(dict(id=k,cwd=t['cwd'],lane=t['lane'],task_sha=sha(d/'task.json'),
                   design_sha=t['inputs']['design.ind'],output_set_sha=uid(t['outputs']),elapsed_s=t['elapsed'],
                   max_rss_mib=t.get('max_rss_mib'),threads=t.get('threads'),files=len(t['outputs'])))
                continue
            assert all(tasks[dep]['state']==OK for dep in t['deps'])
            if k.startswith('p1h_yidx_read_'):
                info=jread(d/'validation.json')
                q=cread(d/'measurements.csv');assert len(q)==info['verified']==len(t['deps'])
                assert {r['id']for r in q}==set(t['deps'])
                for r in q:
                    assert r['id']not in index
                    index[r['id']]=r
                continue
            if k.startswith('p1h_yread_'):
                info=jread(d/'analysis.json');pair=cread(d/'paired.csv')
                assert len(pair)==24 and set(t['deps'])=={z['task']for z in info['raw']}
                for z in info['raw']:
                    assert z['digest']==sha(ROOT/z['raw_dir']/'task.json') and z['DFT_files']>=72
                port=cread(d/'port_values.csv');scalar=cread(d/'scalar.csv')
                assert len(port)==24 and len(scalar)==10 and info['tag']==d.name
                tables[info['case']]=dict(id=k,summary=info,pair=pair,port=port,scalar=scalar)
                center=next(r for r in pair if r['port']=='P2'and r['ordinal']=='1'and r['scope']=='fund')
                note='P2 directed fundamental relative IL, three planes only. '+str(info['statuses'])+'. Absolute XT and internal Yee coefficients unverified.'
                if info['kind']=='mesh':note+=' Explicit xz staircase. No solver switch verified.'
                for n in [k,*t['deps']]:science[n]=decision(n,center['status'],d/'paired.csv',note)
                continue
            if k.startswith('p1h_yphase_'):
                info=jread(d/'contrast.json');fields=cread(d/'fields.csv');samples=cread(d/'histories.csv')
                assert len(fields)==8 and len(samples)==4
                phases[d.name]=dict(id=k,summary=info,fields=fields,histories=samples)
                status=joint_status([r['status']for r in fields if r['port']in ('P1','P2')])
                if info['matched_60_scalar_series']!=4 and status==PAR:status=UNC
                science[k]=decision(k,status,d/'contrast.json','Matched legacy GL 10 um vs expanded 8-cycle DFT. P1/P2 only. Mask and time-window effects retained.')
                continue
            raise ValueError('unidentified post task')
        except Exception as e:issues.append(problem(k,e,'receipt'))
    return science,index,tables,phases,log
def material(tasks,obs,science,refresh,issues):
    roles=cread(Y/'material_references_348.csv')
    lookup={r['index_task']:r for r in roles};width=[];stats={};data={}
    for job,y in lookup.items():
        if job not in obs:continue
        try:
            row=obs[job];d,t=receipt(tasks[job],job,False)
            assert sha(d/'out.ipf')==row['ipf_sha']==t['outputs']['out.ipf']
            assert row['source_ind_sha']==t['inputs']['design.ind']==y['index_sha']
            w=extract(row,y,refresh);width+=w;w0=w[0]
            stage=RES if not asbool(row['grid_phase_pass'])or w0['gross_flip_interior']else PAR if asbool(row['material_pass'])else UNC
            for val in w:val['status']=stage
            stats[job]=stage
            data[job]=dict(interior_max_error=row['interior_peak_fill_error'],inconsistent_cells=row['interior_discrepant_cells'],
               grid_phase_pass=row['grid_phase_pass'],material_pass=row['material_pass'],constant_edge_extension=w0['constant_edge_extension'],
               gross_flips_inside=w0['gross_flip_interior'],gross_flips_padding=w0['gross_analytic_flip_pad'],
               width_1_um=w0['median_um'],width_2_um=w[1]['median_um']if len(w)>1 else None,index_ipf_sha=row['ipf_sha'])
            if job.startswith('p1h_y'):
                science[job]=decision(job,stage,A/'p1h_yaw_widths.csv',
                     'Exported XZ slice, phase and interior geometry. Rejected or unresolved for nominal fill on disagreement. No internal Yee claim.')
        except Exception as e:issues.append(problem(job,e,'index and width'))
    for g in rows(Y/'material_groups.csv'):
        j=g['id']
        if j in tasks and tasks[j]['state']==OK:
            deps=tasks[j]['spec']['deps'];s=[stats.get(k,RES)for k in deps]
            science[j]=decision(j,joint_status(s),ROOT/g['cwd']/'measurements.csv','Per-slice interior geometry '+str(dict(Counter(s)))+'.')
    matrix=[]
    for role in roles:
        k=role['index_task'];j=role['physical_source']
        matrix.append(dict(**role,index_lifecycle=tasks.get(k,{}).get('state','NOT_REGISTERED'),
            optical_lifecycle=tasks.get(j,{}).get('state','NOT_REGISTERED'),material_assessment=stats.get(k,'PENDING'),**data.get(k,{})))
    return matrix,width
def orbital(roles,tables):
    led=[];compare=[];allp=[];allv=[];alls=[]
    for r in roles:
        if r['role']!='pair':continue
        b=r['base'];name=r['registered_case']
        entry=tables.get(name)
        if not entry:continue
        by={'id':entry['id'],'case_id':name,'base':b,'kind':r['kind'],'angle':float(r['angle']),'h':float(r['h']),'yaw_deg':float(r['yaw_deg'])}
        val=entry['pair'];incident=[i for i in entry['port']if i['port']=='P1']
        base=tables.get(b+'_baseline')
        summary=dict(**by,incident_planes=len(incident),launch_pass_planes=sum(asbool(q['incident_pass'])for q in incident),
           minimum_fund_fraction=minimum(incident,'input_fund_fraction'),maximum_rear_fraction=peak(incident,'behind_fraction'),
           min_incident_guided=minimum(incident,'incident_guided'),max_rotation_identity=entry['summary']['max_rotation_error'],
           peak_finite_aperture_gram=peak(entry['port'],'fit_gram'),max_field_residual=peak(entry['port'],'raw_residual_l2'),
           status_by_observable=entry['summary']['statuses'],baseline_ready=base is not None,
           true_solver_switch=False,internal_Yee_known=False,absolute_calibrated=False)
        for v in val:
            key=(v['port'],v['scope'],v['ordinal']);is_il=v['port']=='P2'
            k1,k2=(('relative_IL_db','relative_ls_db')if is_il else('raw_candidate_db','raw_alt_candidate_db'))
            ref=next((u for u in base['pair'] if (u['port'],u['scope'],u['ordinal'])==key),None)if base else None
            if v['ordinal']=='1':
                label=v['port']+'_'+v['scope']
                summary[label+'_status']=v['status'];summary[label+'_raw_db']=number(v,k1)
            pc=next((q for q in entry['scalar'] if q['port']==v['port'] and q['mode']==('fund'if v['scope']=='fund'else'guided_relative_only')
                   and number(q,'distance_um')==number(v,'distance_um')),None)
            a,b1=number(v,k1),number(ref,k1);x,z=number(v,k2),number(ref,k2);ds=delta(a,b1)
            dlegacy=number(pc,'relative_il_db'if is_il else'xt_candidate_db')
            mode=joint_status([v['status'],ref['status']])if ref else'PENDING'
            if mode==PAR and not at_most(ds,IL if is_il else XT):mode=UNC
            compare.append(dict(**by,port=v['port'],scope=v['scope'],distance_um=number(v,'distance_um'),clearance_um=v['clearance_um'],
                 raw_db=a,zero_yaw_raw_db=b1,raw_minus_zero_db=ds,least_squares_raw_db=x,ls_minus_zero_db=delta(x,z),
                 old_protocol_db=dlegacy,directed_minus_scalar_db=delta(a,dlegacy),scalar_status=(pc or{}).get('diagnostic_status'),
                 directed_local_status=v['local_status'],directed_status=v['status'],baseline_status=(ref or{}).get('status'),
                 comparison_status=mode,interpretation='relative_loss' if is_il else 'directional_candidate_only',
                 absolute_xt_db=None,source_and_aperture_required=True))
        led.append(summary)
        allp.extend(val);allv.extend(entry['port']);alls.extend(dict(**q,case=name)for q in entry['scalar'])
    return led,compare,allp,allv,alls
def across_mesh(compare):
    out=[]
    group=defaultdict(dict)
    for r in compare:
        k=(r['angle'],r['kind'],r['yaw_deg'],r['port'],r['scope'],r['distance_um'])
        group[k][r['h']]=r
    for k,q in group.items():
        if set(q)!={.18,.24}:continue
        a=q[.18];b=q[.24]
        diff=delta(a['raw_db'],b['raw_db']);ds=delta(a['raw_minus_zero_db'],b['raw_minus_zero_db'])
        s=joint_status([a['directed_status'],b['directed_status']])
        limit=IL if a['port']=='P2'else XT
        if s==PAR and not at_most(diff,limit):s=UNC
        out.append(dict(angle_deg=k[0],kind=k[1],yaw_deg=k[2],port=k[3],scope=k[4],distance_um=k[5],
            fine=a['case_id'],coarse=b['case_id'],fine_raw_db=a['raw_db'],coarse_raw_db=b['raw_db'],mesh_difference_db=diff,
            fine_effect_db=a['raw_minus_zero_db'],coarse_effect_db=b['raw_minus_zero_db'],mesh_effect_change_db=ds,
            screen_db=limit,status=s,independent_fine_limit=False))
    return out
def basis_peak(rows,keys):
    vals=[peak(rows,f'{side}_{q}')for side in ('zero','legacy')for q in keys]
    return max(vals)if vals and None not in vals else None
def offline(tables,phases):
    result=[];details=[];windows=[]
    for plan in inputs()[1]:
        kind=plan['signal']
        if kind not in SIGNALS:continue
        b=plan['baseline'];main=tables.get(b+'_baseline');q=phases.get(b)
        item=dict(case_id=plan['case_id'],base=b,signal=kind,level=plan['level'],required_check=plan['required_check'],
          original_pair_GL=bool(q),expanded_planes_GL=bool(main),paired_task=(main or{}).get('id'),contrast_task='p1h_yphase_'+b,
          status='PENDING',absolute_calibrated=False,internal_Yee_known=False,independent_full_y=False)
        if main is not None:
            native=main['port'];overlap=[v for v in native if v['port']in ('P1','P2')and v['ordinal']=='1']
            inc=[v for v in overlap if v['port']=='P1']
            obs=next(v for v in main['pair']if v['port']=='P2'and v['ordinal']=='1'and v['scope']=='fund')
            item.update(signed_integral_rotation_error=peak(native,'rotation_identity_error'),
                incident_flux_min=minimum(inc,'incident_flux'),incident_guided_min=minimum(inc,'incident_guided'),
                min_fund_fraction=minimum(inc,'input_fund_fraction'),max_rear_fraction=peak(inc,'behind_fraction'),
                launch_pair_pass=all(asbool(v['incident_pass'])for v in inc),aperture_clear=asbool(obs['geometry_pass']),
                corrected_IL_db=number(obs,'relative_IL_db'),LS_IL_db=number(obs,'relative_ls_db'),
                net_flux_IL_db=number(obs,'net_flux_IL_db'),raw_IL_db=number(obs,'relative_uncorrected_db'),
                net_minus_directed_db=delta(number(obs,'net_flux_IL_db'),number(obs,'relative_IL_db')),
                fit_delta_db=number(obs,'fit_difference_db'),three_plane_status=obs['status'],weighting='finite_aperture_reciprocal_Gram',
                peak_flux_defect_P12=peak(overlap,'plane_flux_relative_error'),peak_quadrature_defect_P12=peak(overlap,'quadrature_relative_error'),
                aperture_gram_condition=peak(native,'fit_gram'),observed_gram_condition=peak(native,'observable_cond'),
                largest_model_residual_P12=peak(overlap,'weighted_residual'),peak_orthogonality_error=peak(native,'orthogonality_remainder'),
                parity_models=sorted(set(v['symmetry']for v in native)),models=sorted(set(v['model']for v in native)))
        if q is not None and kind=='port_coordinates':
            details.extend(q['fields']);windows.extend(q['histories'])
        if main is not None and q is not None:
            f=q['fields'];ref=[r for r in f if r['role']=='control'and r['port']in ('P1','P2')]
            assert len(ref)==2
            count=q['summary']['complete_DFT_ports']
            paired_ref=all(v.get('grid_matches')=='True'for v in ref)
            sign=all(number(v,'original_flux')is not None and number(v,'original_flux')>1.e-9 and
                     number(v,'expanded_flux_in_original_sign')is not None and number(v,'expanded_flux_in_original_sign')>1.e-9 for v in ref)
            item.update(original_complete_ports=count,aligned_reference_axes=paired_ref,signed_matched_blank=sign,
              matching_60_columns=q['summary']['matched_60_scalar_series'],min_P12_blank_correlation=minimum(ref,'abs_correlation'),
              max_P12_blank_flux_difference_db=peak(ref,'flux_loss_difference_db'),
              max_P12_blank_fund_difference_db=peak(ref,'directed_fund_loss_difference_db'),
              interpolation_max_error=basis_peak(f,['interpolation_peak_error']),reflected_y_error=basis_peak(f,['reflected_parity_mismatch']),
              parity_axis_error_um=basis_peak(f,['y_symmetry_error_um']),gram_condition_max=basis_peak(f,['independent_gram_condition']),
              peak_finite_gram_defect=basis_peak(f,['independent_gram_hermitian_error','independent_normal_equation_error','projection_closure_error']),
              fundamental_space_residual=basis_peak(f,['fund_subspace_residual']),guided_space_residual=basis_peak(f,['guided_subspace_residual']),
              projected_power_max_difference=basis_peak(f,['P3_minus_reference_positive_power','P3_minus_reference_negative_power']))
            if count<8:
                item.update(status=RES,reason='missing original GL complex exports')
            elif kind=='port_coordinates':
                passed=paired_ref and sign and at_most(item['signed_integral_rotation_error'],1.e-10)
                item.update(status=PAR if passed else RES,reason='signed local and laboratory identity, aligned straight reference only')
            elif kind=='mode_projection':
                passed=all(at_most(item[k],x)for k,x in (('interpolation_max_error',1.e-10),('reflected_y_error',1.e-8),
                   ('parity_axis_error_um',1.e-6),('gram_condition_max',100.),('peak_finite_gram_defect',1.e-8),('projected_power_max_difference',1.e-6)))
                item.update(status=PAR if passed else UNC,reason='parity reconstruction is conditional on half-domain symmetry. No absolute calibration.')
            else:
                stage=joint_status([item['three_plane_status'],*[r.get('status',RES)for r in ref]])
                if not sign or not paired_ref or not item['launch_pair_pass']or not item['aperture_clear']:stage=RES
                if item['matching_60_columns']!=4 and stage==PAR:stage=UNC
                item.update(status=stage,reason='relative straight pair only. Net flux and projected power have separate denominators.')
        result.append(item)
    assert len(result)==24
    return result,details,windows
def shifted(matrix):
    # The owner of 08 computes scalar monitors and their IL windows. Reuse
    # only those rows whose GL task IDs match both sides of this experiment.
    ctx=defaultdict(dict);envelope=[];cases=[];gl=defaultdict(list)
    for r in matrix:
        if r['kind']=='shift':ctx[r['registered_case']][r['role']]=r
    assert len(ctx)==126
    for r in rows(A/'roles_ports.csv'):
        if r['series']=='P3_GL'and r['launch_scope']=='global_and_local'and r['signal']in ('lattice_phase_xz','baseline'):
            gl[r['case_id']].append(r)
    for case,both in ctx.items():
        a=both['pair'];b=both['control'];base=a['base']
        source=gl[case];refs=gl[base+'_baseline']
        c=dict(case_id=case,base=base,angle=a['angle'],h=a['h'],sx=a['requested_x_fraction'],sz=a['requested_z_fraction'],
             schedule=a['schedule'],control_id=b['physical_source'],pair_id=a['physical_source'],
             control_index=b['index_task'],pair_index=a['index_task'],optical_completion=[q['optical_lifecycle']for q in (b,a)],
             verified_offsets=True,phase=(a.get('grid_phase_pass'),b.get('grid_phase_pass')),
             interior_fill_status=joint_status([q['material_assessment']for q in (b,a)]),
             width1=number(a,'width_1_um'),width2=number(a,'width_2_um'),
             complete_pair=False,total_windows=0,relative_IL_db=None,difference_db=None,status='PENDING')
        if source:
            assert all(q['control']==c['control_id'] and q['pair']==c['pair_id']for q in source)
            for row in source:
                t=(row['port'],row['scope'],row['plane'])
                ref=next((q for q in refs if (q['port'],q['scope'],q['plane'])==t),None)
                key='excess_db'if row['port']=='P2'else'pair_raw_db'
                v=number(row,key);zero=number(ref,key);diff=delta(v,zero)
                stage=joint_status([row['terminal_status'],ref['terminal_status']])if ref else'PENDING'
                if stage==PAR and not at_most(diff,IL if t[0]=='P2'else XT):stage=UNC
                if t==('P2','fund','1'):
                    c.update(complete_pair=True,relative_IL_db=v,difference_db=diff,status=stage,total_windows=len(source))
                envelope.append(dict(case_id=case,base=base,sx=c['sx'],sz=c['sz'],port=t[0],scope=t[1],plane=t[2],
                   distance_um=row['distance_from_origin_um'],control_id=c['control_id'],pair_id=c['pair_id'],raw_db=v,zero_db=zero,
                   difference_db=diff,definition=key,local_status=row['terminal_status'],comparison_status=stage,absolute_xt_db=None))
        cases.append(c)
    return cases,envelope
def per_plan(tables,offline_rows,tasks):
    result=[]
    idx={q['case_id']:q for q in offline_rows}
    roles={q['registered_case']:q for q in rows(Y/'roles_96.csv')if q['role']=='pair'}
    for r in inputs()[1]:
        case=r['case_id'];kind=r['signal']
        if kind not in SIGNALS and not (kind=='yaw_deg'or kind=='conformal_mesh'and r['level']=='disabled'):continue
        x=dict(case_id=case,base=r['baseline'],category=kind,level=r['level'],original_readiness=r['readiness'],verification=r['required_check'],
           historical_decks_available=False,internal_Yee_known=False,absolute_xt_qualified=False)
        if case in idx:
            item=idx[case]
            x.update(id=item['contrast_task'],method='offline_on_original_and_expanded_GL',original_satisfied=item['status']==PAR,
                  lifecycle=tasks.get(item['contrast_task'],{}).get('state','NOT_REGISTERED'),status=item['status'],evidence='p1h_yaw_offline_24.csv')
        else:
            role=roles[case];tag=role['id'][4:-1];key='p1h_yread_'+tag
            item=tables.get(case);stage='PENDING'
            if item:
                val=next(q for q in item['pair']if q['scope']=='fund'and q['port']=='P2'and q['ordinal']=='1')
                stage=val['status']
            proxy=kind=='conformal_mesh'
            x.update(id=key,method='center_mask_xz_proxy_only'if proxy else'rotated_source_guides_and_ports',
                 lifecycle=tasks.get(key,{}).get('state','NOT_REGISTERED'),original_satisfied=False if proxy else stage==PAR,
                 status=RES if proxy else stage,proxy_assessment=stage if proxy else None,evidence='p1h_yaw_pairs.csv')
        result.append(x)
    assert len(result)==64
    return result
def process(refresh=False):
    tasks=snapshot();issues=[]
    science,index,tables,phases,log=records(tasks,refresh,issues)
    matrix,width=material(tasks,index,science,refresh,issues)
    led,compare,allp,allv,alls=orbital(cread(Y/'roles_96.csv'),tables)
    mesh=across_mesh(compare)
    off,fields,series=offline(tables,phases)
    shift,panels=shifted(matrix)
    plan=per_plan(tables,off,tasks)
    for name,data in [('verified_receipts',log),('material_348',matrix),('widths',width),('pairs',led),('contrast',compare),
             ('grid',mesh),('directions',allp),('observed',allv),('legacy_scalar',alls),('offline_24',off),('basis',fields),
             ('histories',series),('phase_126',shift),('phase_observations',panels),('plans_64',plan)]:
        output(A/f'p1h_yaw_{name}.csv',data,None if data else ['case_id'])
    output(A/'p1h_yaw.science.csv',list(science.values()),['id','status','evidence','reason'])
    output(Y/'read_issues.csv',issues,['id','stage','exception','trace'])
    info=dict(utc=utc(),physical_completion=Counter(t['spec']['lane']+'_'+t['state']for k,t in tasks.items()if k.startswith('p1h_y')),
       scientific_decisions=Counter(t['status']for t in science.values()),resolved_material_identities=len(set(r['id']for r in width)),
       material_roles=len(matrix),interior_fill_by_role=Counter(r['material_assessment']for r in matrix),
       matched_gl_shift_pairs=sum(q['complete_pair']for q in shift),expanded_phasor_pairs=len(led),expanded_port_planes=len(allv),
       original_phasor_pairs=len(phases),original_offline_plans=Counter(q['status']for q in off),
       plans_64=Counter(q['status']for q in plan),unimplemented_mesh_switch=8,errors=len(issues),
       scope='Relative apertures only. No historical local-only excitation reused for physical acceptance. No internal Yee tensor or absolute XT claim.')
    save(A/'p1h_yaw_status.json',info)
    print('P3 supplementary',info)
    if issues and refresh:raise RuntimeError(issues[0])
    return info
if __name__=='__main__':process('--verify'in sys.argv)

