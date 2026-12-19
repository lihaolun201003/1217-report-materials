"""Verify current receipts, publish measured rows, and test each observable in its own domain.
The pipeline reads immutable solver outputs and the central scheduler in read-only mode.
"""
from p1h_science import *
import sqlite3,traceback,time
M=X/'p1h_reduced'
def live_inputs():
    y=X/'p1h_declared'
    if not (y/'commit.json').exists():return X
    commit=jread(y/'commit.json')
    for k,v in commit['active_tables'].items():assert sha(y/k)==v
    return y
def primary_id(k):
    return k.startswith(('p1h_f_','p1h_b_'))
def registered_jobs():
    db=sqlite3.connect('file:'+(ROOT/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    try:return {t[0]:dict(state=t[1],rc=t[2],started=t[3],ended=t[4])for t in db.execute("select id,state,rc,start,end from jobs where lane in ('gpu','cpu')")}
    finally:db.close()
def measured(rec,role,refresh=False):
    folder=ROOT/rec['cwd']
    receipt=folder/'task.json'
    monitor='out.tmn'if rec['engine']=='fullwave'else'out.mon'
    cached=M/(rec['id']+'.json')
    sources=(receipt,folder/'design.ind',folder/monitor,folder/'log.txt',A/'p1h_measure.py',A/'p1h_pipeline.py',X/'p1h_all_native.csv')
    attrs=[[p.stat().st_size,p.stat().st_mtime_ns]for p in sources]
    if cached.exists()and not refresh:
        prev=jread(cached)
        if prev['attrs']==attrs:return prev
    job=jread(receipt)
    assert job['id']==rec['id']and job['state']=='COMPLETED'and job['rc']==0 and not job['missing']
    assert job['inputs']['design.ind']==rec['design_2026_sha256']==sha(folder/'design.ind')
    modes={k:v for k,v in job['inputs'].items()if re.fullmatch(r'(mode_..\.m\d\d|basis\d.dat)',k)}
    assert uid(modes)==rec['auxiliary_set_sha256'] and len(modes)==int(rec['n_mode_files'])
    prefs=job.get('prefs',{})
    if rec['id'].startswith('p1h_'):
        assert prefs['threads']==1 and prefs['kind']=='home'and job['threads']==1
        assert sha(folder/prefs['file'])==prefs['sha256']
        if rec['engine']=='beamprop':assert f"monitor_step_size={float(rec['monitor_step_size']):g}" in job['cmd']
    for path in job['expects']:
        assert job['outputs'][path]==sha(folder/path)
    if refresh:
        for name,value in modes.items():assert sha(folder/name)==value
    out=read_role(folder,role,gpu_check=(rec['engine']=='fullwave'))
    meta=out['meta']
    assert meta['output_sha256']==job['outputs'][monitor]
    if rec['engine']=='fullwave':assert meta.get('grid_count')
    detailed=dict(id=job['id'],elapsed_s=job['elapsed'],threads=job['threads'],peak_rss_mib=job.get('max_rss_mib'),
       CPU_seconds=job.get('cpu_seconds'),native_ini_kind=prefs.get('kind'),native_ini_threads=prefs.get('threads'),
       auxiliary_set_sha256=rec['auxiliary_set_sha256'],primary_monitor=monitor,task_json_sha256=sha(receipt),
       working_directory=rec['cwd'],**meta)
    result=dict(attrs=attrs,values=out,details=detailed)
    save(cached,result);return result
def integer_status(observations,states,pairs):
    by={(r['case_id'],r['port'],float(r['port_z_um'])):r for r in observations if r['family']=='P1'and r['observable']=='fund'}
    bycase={r['case_id']:r for r in pairs if r['family']=='P1'}
    answer=[]
    for a in range(40,91):
        for h in (.24,.18):
            cid=f'a{a}_g{h:.2f}';q=bycase[cid];p=by.get((cid,'P2',10.),{});x=by.get((cid,'P3',10.),{});y=by.get((cid,'P4',10.),{})
            state=states['P1',cid]
            item=dict(case_id=cid,angle_deg=a,h_um=h,protocol=q['scope'],control_id=q['control'],pair_id=q['pair'],
                 pair_readout=state['status'],P2_center_raw_il_db=p.get('excess_il_db'),P2_center_status=p.get('status'),
                 P2_center_tail_change_db=p.get('window_change_db'),P3_center_relative_db=x.get('screened_relative_xt_db'),
                 P4_center_relative_db=y.get('screened_relative_xt_db'),P3_status=x.get('status'),P4_status=y.get('status'),
                 P3_center_line_db=x.get('detection_line_db'),P4_center_line_db=y.get('detection_line_db'),
                 common_10um_aperture_clearance_um=p.get('other_core_clearance_um'),absolute_power_calibrated=False)
            answer.append(item)
    return answer
def local_state(series,obs):
    if series=='H'and obs[0]['engine']=='fullwave':
        selected=[v for v in obs if v['observable']=='fund_overlap'and v['port_z_um']==11 and v['window_age']==0]
    elif series=='P1':
        selected=[v for v in obs if v['observable']=='fund'and v['port']=='P2' and v['port_z_um']==10]
    else:selected=[v for v in obs if v['observable']=='fund'and v['port']=='P2']
    assert len(selected)==1
    return selected[0]['status']
def write_if_data(dest,content,minimum=('version','case_id')):
    content=list(content)
    output(dest,content,None if content else list(minimum))
def process(refresh=False):
    tic=time.monotonic()
    active_root=live_inputs()
    refs=cread(active_root/'p1h_all_input_references.csv')
    records=cread(active_root/'p1h_all_native.csv')
    pairs=cread(active_root/'p1h_all_pairs.csv')
    declared=active_root!=X
    fw_scope='global_and_local'if declared else 'local_only'
    tasks=registered_jobs()
    role={(r['family'],r['case_id'],r['role']):r for r in refs}
    primary={r['task']:r for r in reversed(refs)}
    measured_cache={};states={};receipts=[];problems=[];science=[];obs=[];pair_map=defaultdict(list)
    for spec in records:
        task=spec['id'];s=tasks[task]['state']
        if s!='COMPLETED':continue
        try:
            value=measured(spec,primary[task],refresh)
            measured_cache[task]=value['values'];receipts.append(value['details'])
        except Exception as exc:
            problems.append(dict(stage='task',id=task,cwd=spec['cwd'],error=repr(exc),trace=traceback.format_exc()))
    for r in pairs:
        family,cid=r['family'],r['case_id']
        ctrl=r['control'];active=r['pair']
        raw=[tasks[t]['state']for t in (ctrl,active)]
        status=next((state for state in ['FAILED','BLOCKED','RUNNING','NOT_STARTED']if state in raw),'COMPLETED')
        n=0
        if all(t in measured_cache for t in (ctrl,active)):
            try:
                vals=read_pair(r,role[family,cid,'pair'],measured_cache[ctrl],measured_cache[active])
                n=len(vals);obs.extend(vals);status=local_state(family,vals)
            except Exception as exc:
                status='FAILED'
                problems.append(dict(stage='paired_readout',id=cid,cwd=[ctrl,active],error=repr(exc),trace=traceback.format_exc()))
        elif any(state=='COMPLETED'and t not in measured_cache for t,state in zip((ctrl,active),raw)):status='FAILED'
        for task in (ctrl,active):pair_map[task].append(status)
        states[family,cid]=dict(**r,control_process=raw[0],pair_process=raw[1],n_observations=n,status=status,
                 meaning='Central fundamental relative IL. Individual directional controls and grid tests have separate states.')
    for rec in records:
        k=rec['id']
        if not primary_id(k) or tasks[k]['state']!='COMPLETED':continue
        ps=pair_map[k];ss=Counter(ps)
        if k not in measured_cache:judge='FAILED'
        elif 'PARTIALLY_VALIDATED'in ps:judge='PARTIALLY_VALIDATED'
        elif 'UNCONVERGED'in ps:judge='UNCONVERGED'
        elif 'UNRESOLVED'in ps:judge='UNRESOLVED'
        elif 'FAILED'in ps:judge='FAILED'
        else:judge='COMPLETED'
        science.append(dict(id=k,status=judge,evidence='08_CROSSING_ANGLE_RESEARCH/p1h_pairs_2026.csv',
             reason='Native receipt and central normalized through readout. Absolute power remains unverified. '+rec.get('launch_scope','original')+' '+flat(ss)))
    legacy=cread(X/'p1h_legacy_values.csv')
    checks=assess_h(obs,'2026')
    contrast=migrate(obs,legacy)
    mesh=by_mesh(obs)
    three=p1_three_planes(obs);bpmchange=p2_step(obs)
    integer=integer_status(obs,states,pairs)
    # Preserve registered scope comparisons above.  Only the global controls
    # in p1h_diagnostics can establish incidence for a requested BPM file.
    for r in obs:
        bpm=r['engine']=='beamprop'
        r['launch_scope']='local_only' if bpm else fw_scope
        r['actual_declared_source_verified']=False
        r['source_limit']=('Historical-default control. See p1h_global_measurements.csv for file excitation.'
                           if bpm else 'WGMODE z shift tested at 60 degrees only. Check arrival and incident floor in each case.')
        r['protocol_status']=r['status']
        if bpm:
            r['historical_default_relative_xt_db']=r.get('screened_relative_xt_db')
            r['screened_relative_xt_db']=None
            r['status']='UNRESOLVED'
    for r in checks:
        r['protocol_status']=r['status']
        r['launch_scope']='local_only'if r['solver']=='BeamPROP'else fw_scope
        r['scope']+=' under '+r['launch_scope']+' declaration, relative numerical check only'
        r['actual_declared_source_verified']=False
        if r['solver']=='BeamPROP':r['status']='UNRESOLVED'
        elif r['status']=='CONVERGED':r['status']='PARTIALLY_VALIDATED'
    for rows0 in (mesh,bpmchange,three,integer,states.values(),contrast):
        for r in rows0:
            bpm=r.get('engine')=='beamprop' or r.get('family')=='P2' or rows0 is bpmchange or (r.get('family')=='H'and r['case_id'].startswith('bp_'))
            r['launch_scope']='local_only' if bpm else fw_scope
            r['source_limit']='Use separate global file test.' if bpm else 'Per-case timing and incident controls required before physical interpretation.'
            if rows0 is contrast:
                r['comparison_scope']='historical local declaration only' if bpm else 'launch declaration and release changed together; no release-only attribution'
                r['isolated_release_test']=False
            if bpm:
                if r.get('status'):
                    r['protocol_status']=r['status']
                    if r['status'] in ('PARTIALLY_VALIDATED','CONVERGED','UNCONVERGED'):r['status']='UNRESOLVED'
    for r in science:
        if r['id'].startswith('p1h_b_') and r['status'] in ('PARTIALLY_VALIDATED','CONVERGED','UNCONVERGED'):
            r['status']='UNRESOLVED'
    write_if_data(A/'p1h.science.csv',science,('id','status','evidence','reason'))
    output(A/'p1h_pairs_2026.csv',states.values())
    output(A/'p1h_40_to_90.csv',integer)
    output(A/'p1h_H_checks.csv',checks)
    write_if_data(A/'p1h_measurements.csv',obs)
    write_if_data(A/'p1h_migration.csv',contrast)
    write_if_data(A/'p1h_adjacent_mesh.csv',mesh)
    write_if_data(A/'p1h_three_planes.csv',three)
    write_if_data(A/'p1h_BPM_step.csv',bpmchange)
    write_if_data(A/'p1h_native_receipts.csv',receipts,('id','task_json_sha256'))
    write_if_data(A/'p1h_read_errors.csv',problems,('stage','id','cwd','error','trace'))
    report=dict(utc=utc(),registered_owned=sum(primary_id(t['id'])for t in records),
         inputs_by_lane=Counter(t['engine']for t in records if primary_id(t['id'])),
         native_states=Counter(tasks[r['id']]['state']for r in records if primary_id(r['id'])),
         separate_08_inputs=sum(not primary_id(r['id'])for r in records),all_good_receipts=len(receipts),
         launch_scope_fullwave=fw_scope,active_registry=active_root.relative_to(ROOT).as_posix(),
         measurement_rows=len(obs),diagnostic_issues=len(problems),
         read_pairs=Counter(x['family']for x in states.values()if x['n_observations']),
         pair_science=Counter(x['status']for x in states.values() if x['n_observations']),
         integer_pairs_read=sum(r['P2_center_status']is not None for r in integer),integer_pairs_requested=102,
         H_relative_gates=Counter(r['status']for r in checks if r['observed_inputs']),
         H_historical_protocol_gates=Counter(r['protocol_status']for r in checks if r['observed_inputs']),
         matched_legacy_quantities=len(contrast),three_plane_checks=Counter(r['status']for r in three),
         adjacent_checks=Counter(r['status']for r in mesh),absolute_directional_xt_count=0,
         limits='H reproduces the original step, stop, half-domain, modal and eight-period diagnostics. P1 uses its two registered fractional windows. P2 is scalar forward propagation only. No absolute P3 or P4 power. Logical pair counts can overlap. Latest source SHA checks are in the per-task tables.',
         elapsed_s=round(time.monotonic()-tic,3))
    save(A/'p1h_status.json',report)
    print({k:v for k,v in report.items()if k!='limits'})
    if problems:print('READOUT_ISSUES',[(q['id'],q['error'])for q in problems[:6]])
if __name__=='__main__':process('--verify'in sys.argv)
