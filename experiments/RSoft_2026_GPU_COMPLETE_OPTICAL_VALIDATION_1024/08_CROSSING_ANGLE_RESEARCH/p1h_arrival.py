"""Audit axial lattice delays before scheduling any new time extension.

This is a carrier group-delay diagnostic. It neither measures a wavefront nor
predicts a guided power on a finite or oblique port.
"""
from p1h_yaw import *
import sqlite3
LOCK=B/'transient/timing_lock.csv'
TIME=X/'p1h_arrival'
GL=X/'p1h_declared'
NEFF=1.503744386
DTS={.24:.109167,.2:.109167,.18:.081875,.15:.081875,.12:.0655,.1:.0545833,.08:.0409375}
def ng(h,dt,n):
    u=math.pi*dt/1.31
    beta=n*h*(math.sin(u)/dt if dt else math.pi/1.31)
    return n*math.cos(u)/math.sqrt(1.-beta**2)if abs(beta)<1 else None
def load_jobs():
    db=sqlite3.connect('file:'+(ROOT/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    try:return {k:(state,json.loads(o))for k,state,o in db.execute("select id,state,spec from jobs where lane='gpu'")}
    finally:db.close()
def dt_evidence(jobs):
    result={}
    for k,(state,spec)in jobs.items():
        if state!='COMPLETED':continue
        d=ROOT/spec['cwd']
        if not (d/'design.ind').is_file()or not (d/'log.txt').is_file():continue
        t=(d/'design.ind').read_text(errors='ignore')[:1800]
        a=attrs(t.split('segment 1')[0])
        if a.get('fdtd_time_step_auto')!='1':continue
        try:h=float(a.get('grid_size',''))
        except ValueError:continue
        if h not in DTS or h in result:continue
        p=d/'log.txt';m=re.search(r'Auto Time Step = ([0-9.]+)',p.read_text(errors='ignore'))
        if m is None or abs(float(m[1])-DTS[h])>1.e-8:continue
        task=jread(d/'task.json')
        assert task['outputs']['log.txt']==sha(p)
        result[h]=dict(h=h,observed_dt=float(m[1]),id=k,cwd=spec['cwd'],observed_log_sha=sha(p))
        if set(result)==set(DTS):break
    assert set(result)==set(DTS)
    return result
def info(body,dtmap):
    a=attrs(body.split('segment 1')[0]);h=float(a['step_size']);ct=float(a['fdtd_stop_time'])
    assert max(abs(float(a[k])-h)for k in ('grid_size','grid_size_y'))<1.e-9
    assert float(a['free_space_wavelength'])==1.31
    auto=asbool(a['fdtd_time_step_auto'])
    dt=DTS.get(h)if auto else float(a['fdtd_time_step'])
    origin=float(a['launch_position_z'])
    probes=[(float(q['begin.x']),float(q['begin.z']))for i,q in monitor_names(body)]
    radius=max(math.hypot(x,z)for x,z in probes)
    farthest_axis=max(z for x,z in probes if abs(x)<1.e-6 and z>0)
    d=abs(origin)+radius;ax=abs(origin)+farthest_axis
    v=ng(h,dt,NEFF)if dt else None
    conservative=ng(h,0.,1.5065)
    cutoff_h=1.31/(math.pi*1.5065)
    max_dt=1.5*h/math.sqrt(3.)
    beyond_cutoff=ng(h,max_dt,1.5)is None
    source=dtmap[h]['id']if auto and h in dtmap else 'unobserved_auto'if auto else 'fixed_by_input'
    e=d*v if v else None;c=d*conservative if conservative else None
    return dict(h=h,dt=dt,dt_source=source,automatic=auto,ct=ct,source=a['launch_type'],source_z=origin,
           end_axis_um=farthest_axis,farthest_radius_um=radius,axis_distance_um=ax,combined_path_um=d,
           reference_index=NEFF,group_index=v,reference_axis_ct=ax*v if v else None,
           conservative_group_limit=conservative,estimated_ct=e,nominal_margin=ct-e if e else None,
           axial_limit_dx_dt_zero=cutoff_h,core_index_upper=1.5065,conservative_ct=c,
           homogeneous_courant_limit=max_dt,axial_cutoff_entire_CFL_interval=beyond_cutoff,
           conservative_margin=ct-c if c else None,nominal_mask=bool(v is not None),
           pass150=bool(e and ct>=e+150.),conservative_pass150=bool(c and ct>=c+150.),
           fallback='no real beta in homogeneous reference'if not c else'zero-step envelope n=1.5065, constant axial projection. Ignores bandwidth.')
def audit():
    jobs=load_jobs();dtmap=dt_evidence(jobs)
    output(TIME/'auto_dt_observations.csv',dtmap.values())
    timing=cread(LOCK)
    for row in timing:
        assert abs(ng(float(row['h']),float(row['dt']),NEFF)-float(row['n_group_yee']))<1.e-10
    base=cread(A/'launch_revision.csv')
    old={(r['source'],r['case_id'],r['role']):r for r in rows(A/'migration_ledger.csv')}
    matrix=[]
    for r in base:
        if r['source']!='P4'or not r['angle']or float(r['angle'])>=40:continue
        before=old['P4',r['case_id'],r['role']];assert before['engine']=='fullwave'
        job=r['task'];p=A/'declared'/job/'design.ind'
        assert sha(p)==r['gl_design_sha']
        if job in jobs:
            s=jobs[job][1];assert sha(ROOT/s['cwd']/'design.ind')==sha(p)
        else:assert r['legacy_action']=='preserved_original_exceeds_single_card_plan'
        v=info(p.read_text(),dtmap);assert v['group_index']is not None
        angle=float(r['angle'])
        parallel=next((q for q in timing if float(q['angle'])==angle and q['id'].endswith('_on'if r['role']=='pair'else'_off')),None)
        other={}
        if parallel:
            k=parallel['id'];s=jobs[k][1]
            w=ROOT/s['cwd']/'design.ind';assert sha(w)==parallel['new_sha']
            core=lambda data:re.sub(r'(?m)^fdtd_stop_time = .*$','',data)
            x=core(w.read_text())==core(p.read_text());u=attrs(w.read_text().split('segment 1')[0])
            other.update(lock_task=k,lock_h=parallel['h'],lock_origin=parallel['input_z'],lock_source=u.get('launch_type',''),
                lock_ct=parallel['new_ct'],lock_old_ct=parallel['old_ct'],lock_old_bytes_match=sha(p)==parallel['old_sha'],
                lock_new_bytes_match=sha(p)==parallel['new_sha'],equal_except_time=x,interchangeable=False)
            assert not x
        matrix.append(dict(case_id=r['case_id'],role=r['role'],task=job,legacy_action=r['legacy_action'],angle=angle,
          actual_reserved=job in jobs,ind_path=p.relative_to(ROOT).as_posix(),ind_sha=sha(p),**v,
          early_window_margin=v['ct']*.65-v['estimated_ct'],late_window_margin=v['ct']*.82-v['estimated_ct'],
          approve_untested_power=False,decision='retain_prepared_duration'if v['conservative_pass150']else'check_measured_dt',**other))
    assert len(matrix)==156 and sum(r['actual_reserved']for r in matrix)==124
    output(A/'p1h_arrival_P4_156.csv',matrix)
    paired=cread(GL/'p1h_all_pairs.csv');native={r['id']:r for r in rows(GL/'p1h_all_native.csv')}
    checks=[]
    for r in paired:
        if r['engine']!='fullwave':continue
        for role in ROLES:
            k=r[role];n=native[k];file=ROOT/n['cwd']/'design.ind'
            assert sha(file)==n['design_2026_sha256']
            body=file.read_text()
            v=info(body,dtmap)
            stage=('no_axial_carrier'if v['axial_cutoff_entire_CFL_interval']else
                 'extension_required'if float(r['angle_deg'])<40 and not v['conservative_pass150']else
                 'compact_reference_only'if not v['conservative_pass150']else'covered')
            checks.append(dict(family=r['family'],case_id=r['case_id'],role=role,task=k,input_sha=sha(file),angle=r['angle_deg'],
                scope=r['scope'],timing_stage=stage,**v))
    output(A/'p1h_arrival_H_P1.csv',checks)
    summary=dict(utc=utc(),timing_lock=sha(LOCK),independent_P4_longGL=len(matrix),
       P4_worst_margin=min(r['nominal_margin']for r in matrix),P4_worst_bound=min(r['conservative_margin']for r in matrix),
       P4_early_margin=min(r['early_window_margin']for r in matrix),P4_late_margin=min(r['late_window_margin']for r in matrix),
       P4_early_before_packet=sum(r['early_window_margin']<=0 for r in matrix),P4_full_disposition=Counter(r['decision']for r in matrix),
       compared_to_03=sum('lock_task'in r for r in matrix),equal_except_time=sum(r.get('equal_except_time',False)for r in matrix),
       H_P1_assessment=Counter((r['family']+'_'+r['timing_stage'])for r in checks),
       pending_small=sorted(set(r['case_id']for r in checks if r['timing_stage']=='extension_required')),
       warning='Group delay is an axial homogeneous carrier estimate. Use measured response, windows, matched input, finite aperture and native pair checks for acceptance.')
    save(A/'p1h_arrival_audit.json',summary);print(summary)
if __name__=='__main__':audit()

