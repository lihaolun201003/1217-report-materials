"""Assess complete native receipts for extra shape controls and matched steering tests."""
from audit_common import *
R=D.parent;X=S/'04_parameter_sweep/footprint';Y=S/'06_physical_mechanism/bend_planes/orientation'
SC=('fund','guided','window')
def measurement(task):
    d=R/task['check_cwd'];p=d/'measurement.json'
    if not p.is_file() or not (d/'task.json').is_file():return
    control=jread(d/'task.json')
    if control['state']!='COMPLETED':return
    assert control['id']==task['check_id'] and control['outputs']['measurement.json']==sha(p)
    q=jread(p);assert q['pairing_sha']==sha(d/'pairing.json')
    s=R/task['solver_cwd'];ref=R/task['ruler_cwd']
    left=jread(s/'task.json');right=jread(ref/'task.json')
    assert left['state']==right['state']=='COMPLETED' and left['id']==task['solver_id'] and right['id']==task['ruler']
    assert q['solver_mon_sha']==left['outputs']['out.mon'] and q['solver_fld_sha']==left['outputs']['out.fld'] and q['ruler_mon_sha']==right['outputs']['out.mon']
    return dict(id=task['solver_id'],post_id=task['check_id'],native_group=task['group'],name=task['name'],tier=task['tier'],source=task['solver_cwd'],reference=task['ruler'],
      ind_sha=task['design_sha256'],mon_sha=q['solver_mon_sha'],fld_sha=q['solver_fld_sha'],ruler_mon_sha=q['ruler_mon_sha'],
      native_checks=q['single_tier_checks'],individual_pass=q['single_tier_all_pass'],shared_with_06=asbool(task['already_planned']),
      metadata=json.loads(task['meta']),measurement=p.relative_to(R).as_posix(),**q['metrics'])
def evaluate():
    tasks=cread(D/'extra_native_manifest.csv')
    data={r['design_sha256']:z for r in tasks if (z:=measurement(r)) is not None}
    if not data:print('No completed pair reductions.');return
    forecasts={(r['id'],r['tier']):r for r in rows(X/'locked.csv')}
    controls={(r['name'],r['level']):r for r in rows(Y/'independent.csv')}
    controls3={(r['pair'],r['level'],r['scope'],r['family'],r['minus']):r for r in rows(X/'contrast.csv')}
    nominal={};rot=[];foo=[];comparisons=[];trials=[];science=[];sensitivity=[]
    bykey={(q['native_group'],q['name'],q['tier']):q for q in data.values()}
    for rec in tasks:
        sig=rec['design_sha256'];a=data.get(sig)
        if not a:continue
        name=a['name'];tier=a['tier'];group=a['native_group'];r=a['metadata']
        other=bykey.get((group,name,'M' if tier=='F' else 'F'))
        status='PARTIALLY_VALIDATED' if a['individual_pass'] else 'UNCONVERGED'
        if other:
            detail=dict(name=name,kind=group,M_solver=a['id'] if tier=='M' else other['id'],F_solver=a['id'] if tier=='F' else other['id'])
            for s in SC:
                f=s+'_db';d=(a[f]-other[f])*(1 if tier=='F' else -1)
                detail[s+'_F_minus_M_db']=d
                if s in SC[:2] and abs(d)>.005:status='UNCONVERGED'
            if tier=='F':sensitivity.append(detail)
        a['status']=status
        note='同档发射、功率与端面复核完成。M 和 F 仅改变纵向步长。'
        if status=='UNCONVERGED':note='至少一项端口、输出场闭合或 M/F 步长检查未通过。'
        check=[a['post_id']]+([] if a['shared_with_06'] else [a['id']])
        for job in check:science.append(dict(id=job,status=status,evidence='00_HISTORICAL_AUDIT/extra_measurements.csv',reason=note))
        if group=='nominal':
            nominal[name,tier]=a
        elif group=='orientation':
            ref=data.get(rec['nominal_ind_sha256'])
            if not ref:continue
            assert ref['metadata']['id']==r['id'] and ref['tier']==a['tier']
            assert not asbool(r['matched_pose'])
            row=dict(**r,tier=tier,alternative=a['id'],reference_id=ref['id'],reference_path=ref['source'],rotated_path=a['source'])
            for s in SC:
                k=s+'_db';c=a[k]-ref[k]
                row.update({'original_'+k:ref[k],'rotated_'+k:a[k],'change_'+k:c})
                for level in ('h24w','s28w','h28w','h32w'):
                    if (name,level) not in controls:continue
                    y=controls[name,level];b=controls['plane_'+r['route_id']+'_p0',level]
                    dy=float(y[k])-float(b[k])
                    row.update({level+'_change_'+k:dy,level+'_minus_native_'+k:dy-c})
            rot.append(row)
        elif group=='footprint':
            forecast=forecasts[name,tier]
            assert forecast['sequence_sha']==r['sequence_sha'] and abs(float(forecast['length_mm'])-r['length_mm'])<1e-8
            y=dict(**r,tier=tier,solver_id=a['id'],path=a['source'])
            for s in SC:
                k=s+'_db';f=float(forecast[k])
                y.update({k:a[k],s+'_total_db':a[k]+r['propagation_db'],'prediction_'+k:f,'prediction_minus_native_'+k:f-a[k]})
            foo.append(y)
    by={(r['pair'],r['family'],r['tier']):r for r in foo}
    for p in sorted({r['pair'] for r in foo}):
        for i,j in ([('F','E')] if p=='offgrid' else [('F3','E'),('F5','E'),('F5','F3')]):
            for tier in ('M','F'):
                a=by.get((p,i,tier));b=by.get((p,j,tier))
                if not a or not b:continue
                for s in ('fund','guided'):
                    k=s+'_db';d=a[s+'_total_db']-b[s+'_total_db']
                    pred=a['prediction_'+k]-b['prediction_'+k]+a['propagation_db']-b['propagation_db']
                    comp=dict(pair=p,scope=s,tier=tier,alternative=i,reference=j,theta_deg=a['theta_deg'],height_um=a['height_um'],selection=a['selection'],
                      shape_excess_db=a[k]-b[k],length_difference_db=a['propagation_db']-b['propagation_db'],delta_with_material_loss_db=d,
                      predicted_delta_db=pred,predicted_minus_native_db=pred-d,minimum_005db_effect=abs(d)>.005,reference_job=b['solver_id'],alternative_job=a['solver_id'])
                    for l in ('s28w','h28w'):
                        v=controls3.get((p,l,s,i,j))
                        if v:comp[l+'_prior_delta_db']=float(v['including_prop_db'])
                    comparisons.append(comp)
    for name,records in [('extra_measurements.csv',list(data.values())),('extra_steps.csv',sensitivity),
        ('plane_changes.csv',rot),('footprint_test.csv',foo),('footprint_pair_contrast.csv',comparisons),('extra.science.csv',science)]:
        if records:cwrite(name,records)
    report=dict(utc=utc(),measured=len(data),expected=65,rotations=len(rot),paired_footprint_observations=len(comparisons),footprint_individuals=len(foo),
      cross_tiers=len(sensitivity),labels=Counter(v['status']for v in data.values()),
      caution='The steering controls change exit pose and therefore do not constitute equivalent routes. The footprint panel is selected and does not estimate a population effect.')
    jwrite('EXTRA_SUMMARY.json',report);print(report)
if __name__=='__main__':evaluate()
