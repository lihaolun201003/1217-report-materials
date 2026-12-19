"""Join the launch declaration inventory to raw monitors, fields and scheduled controls.
No invocation of a simulator. A launch declaration is never considered evidence
that the corresponding complex field was actually applied.
"""
from source_scope import *
A=D.parent/'08_CROSSING_ANGLE_RESEARCH';X=A/'reconstructed'
Q=D.parent/'09_MULTIPLE_CROSSINGS'
def shortpath(s):return str(s).replace('\\','/').strip('/').casefold()
def series(s):return ('history'if s.get('archive')else'2026')
def physical_id(t):
    if series(t)=='2026':return t['id']
    return t['archive']+':'+t['section']+':'+t['source_index_row']
def get_path(t):
    if series(t)=='2026':return D.parent/t['input_path']
    return oldroot(t['archive'],t['section'])/t['source_path']
def safe(p):return list(rows(p)) if p.is_file() else []
def launch_options(r):
    local=json.loads(r['local_declarations'])
    return {**(local[0]if local else{}),**json.loads(r['global_declarations'])}
def file_group(name):
    pat=re.fullmatch(r'(.*_)(?:ex|ey|ez|hx|hy|hz)(\.m\d\d)',name,re.I)
    if pat:return [pat[1]+k+pat[2]for k in ('ex','ey','ez','hx','hy','hz')]
    return [name] if name else []
def history_manifest():
    data=defaultdict(dict)
    for p in sorted((D/'readback').glob('*.csv.gz')):
        tag=p.name.split('.')[0]
        for r in rows(p):
            folder,_,name=r['relative_path'].replace('\\','/').rpartition('/')
            if not (name in ('out.fld','out.mon','out.tmn')or re.search(r'(?i)\.m\d\d$|\.dat$|^incident\.fld$',name)):continue
            if r['state']!='ok':continue
            data[tag,r['source_id'],shortpath(folder)][name]=r['observed_sha256']
    return data
def source_domains():
    links=defaultdict(set);past=defaultdict(set)
    p3=safe(D/'legacy_phase3/role_map_2026.csv')
    for r in p3:
        if r['case_label']=='H700_legacy_TBC':
            links[r['task']].update(v['task'] for v in p3 if v['case_label']=='H700_TBC' and v['role']==r['role'])
    for r in safe(D/'source/angle_revision_818.csv'):
        if r['revised_via']=='time225_trace_only':continue
        old,v=r['original_task'],r['active_task']
        if old!=v:links[old].add(v)
        past['sha:'+r['original_sha256']].add(v)
    for r in safe(X/'p1h_declared/registration_287.csv'):
        past['sha:'+r['old_original_sha256']].add(r['task'])
        if r['task']!=r['old_task']:links[r['old_task']].add(r['task'])
    for r in rows(X/'p1h_global_refs.csv'):
        links[r['source_task']].add(r['task'])
    items=cread(X/'p1h_position_refs.csv')
    for r in items:
        if r['scope']!='L':continue
        for s in items:
            if s['scope']=='GL'and r['source_case_id']==s['source_case_id'] and s['source_role']==r['source_role']and r['declared_z']==s['declared_z']:links[r['task']].add(s['task'])
    items=cread(X/'p1h_launch_refs.csv')
    for r in items:
        if r['requested_mode']!='1':continue
        for s in items:
            if s['requested_mode']=='1' and s['source_task']==r['source_task']and s['task']!=r['task'] and 'global' in s['scope'].lower():links[r['task']].add(s['task'])
    for r in rows(Q/'phase5_K_743_launch_controls.csv'):links[r['local_variant']].add(r['id'])
    for r in rows(D/'xt_recovery_plan.csv'):
        k=r['id']
        if '_old_'not in k:continue
        links[k].add(k.replace('_old_','_norm_'))
        if '_old_p1'in k:links[k].add(k.replace('_old_','_file_'))
    for r in rows(SCOPE/'B_oblique_manifest.csv'):
        k=r['id']
        if r['declaration']=='local':links[k].add(k.removesuffix('_local')+'_global')
        else:past[shortpath(r['legacy_path'])].add(k)
    for r in rows(SCOPE/'I_launch_plan_24.csv'):
        if r['historical_local']:past[shortpath(r['historical_local'])].add(r['id'])
    return links,past
def entry_measure(t):
    d=json.loads(t['entry_observation']or'{}')
    m=t['launch_file'].lower();f=d.get('fund');x=d.get('oddX');y=d.get('oddY');w=d.get('window');z=d.get('z_um')
    target={'basis0.dat':f,'basis1.dat':x,'basis2.dat':y}.get(m)
    rel=target/w if w and w>0 and z is not None and abs(z)<1e-8 and target is not None else None
    return dict(z0_um=z,window0=w,fund0=f,oddX0=x,oddY0=y,
         target_over_window=rel,reference_98pct=(.98<=rel<=1.02)if rel is not None else None,
         strict_99p95pct=(.9995<=rel<=1.0005)if rel is not None else None)
def fw_context():
    # Each value is the least input readout for the original comparison windows,
    # not the excitation efficiency. The port sensor need not be power-normalized.
    legacy=defaultdict(list);current=defaultdict(list)
    for p,output in [(X/'p1h_legacy_values.csv',legacy),(A/'p1h_measurements.csv',current)]:
        for r in safe(p):
            if r['engine']!='fullwave':continue
            for k,m in [('pair_id','cross_input_power'),('control_id','straight_input_power')]:
                if r.get(m)and r.get(k)and r.get('observable')in ('fund','fund_overlap','ey_file_overlap'):output[r[k]].append(float(r[m]))
    return {k:min(v)for k,v in legacy.items()},{k:min(v)for k,v in current.items()}
def response_signature(t,files):
    name='out.mon' if t['engine']=='beamprop' else 'out.tmn'
    mon=files.get(name)
    fields={k:v for k,v in files.items()if k=='out.fld'or re.match(r'^out_m\d+_f\d+_(?:ex|ey|ez|hx|hy|hz)\.dat$',k)}
    return dict(mon_sha=mon,field_count=len(fields),field_hash=uid(fields)if fields else None,
                raw_signature=uid([mon,fields]) if mon and fields else None)
def prepare(source,archive_db,fw_minima,do_hash=False):
    now=source=='2026'
    if now:
        db=sqlite3.connect('file:'+(D.parent/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
        deps={k:json.loads(s).get('deps',[])for k,s in db.execute("select id,spec from jobs where lane in ('gpu','cpu')")}
        db.close()
    name='current_source_declarations.csv'if now else'historical_source_declarations.csv.gz'
    table=[];snap={}
    for t in rows(SCOPE/name):
        key=physical_id(t);engine=t['engine'];p=get_path(t);folder=p.parent;typ=t['file_kind'];target=t['launch_file']
        isfield=typ in ('specific_field','vector_mode','other_file','file_without_resolved_path')
        index=t['initial_review']=='index_only_no_propagation'
        if now:
            job=folder/'task.json'
            receipt=jread(job)if t['state']=='COMPLETED'and job.exists()else{}
            inputs=receipt.get('inputs',{});outputs=receipt.get('outputs',{})
            state=t['state']
        else:
            subfolder=shortpath(t['source_path'].replace('\\','/').rpartition('/')[0])
            inputs=archive_db[t['archive'],t['section'],subfolder];outputs=inputs
            state='HISTORICAL_OUTPUT' if t['has_monitor']=='True'else'NO_ADJACENT_MONITOR'
        group=file_group(target)
        selected={k:inputs.get(k)for k in group}
        matched=None
        if isfield and now:
            checked={}
            for k in group:
                q=folder/k
                if q.is_file():
                    # Explicit source files only. Hash hardlinked inputs once per inode.
                    st=q.stat();ck=(st.st_dev,st.st_ino,st.st_mtime_ns,st.st_size)
                    if ck not in snap:snap[ck]=sha(q)
                    checked[k]=snap[ck]
            if inputs:matched=bool(checked and checked==selected)
            selected=checked
        elif isfield and not now and t['has_monitor']=='True' and (do_hash or not all(selected.values())):
            checked={k:sha(folder/k)for k in group if (folder/k).is_file()}
            matched=bool(checked and checked==selected)if all(selected.values())else None
            selected=checked
        available=bool(group and len(selected)==len(group) and all(selected.values()))
        raw=response_signature(t,outputs)
        src=uid(selected)if available else None
        significant=bool(t['declaration']=='local_only'or isfield or t['parameter_conflicts']!='{}')
        sig=raw['mon_sha'] if not now else key
        r=dict(id=key,series=source,archive=t.get('archive',''),section=t['section'],engine=engine,
          input_path=t.get('input_path')or t.get('source_path'),state=state,
          input_sha256=t['input_sha256'],index_only=index,significant=significant,declaration=t['declaration'],
          file_kind=typ,launch_type=t['launch_type'],launch_file=target,
          requested_entry_z=t['global_position_z']or t['local_position_z'],
          source_files=len(group),witnessed_files=sum(bool(x) for x in selected.values()),source_set_sha256=src,
          source_file_hashes=selected if isfield else None,source_matches_receipt=matched,
          conflict=t['parameter_conflicts']!='{}',surrogate_key=t['normalized_without_source'],
          launch_signature=uid([launch_options(t),src]),**raw,**entry_measure(t),
          matched_min_incident_readout=fw_minima.get(sig) if engine=='fullwave' else None)
        if now:r['source_dependencies']=deps.get(key,[]) if isfield else []
        if r['mon_sha']and not now and t['input_name']!='design.ind':
            r.update(mon_sha=None,raw_signature=None,field_count=0,field_hash=None,matched_min_incident_readout=None)
        table.append(r)
    return table
def comparable(rows0):
    groups=defaultdict(list);equiv=defaultdict(set)
    for t in rows0:
        if t['raw_signature'] and t['state'] in ('HISTORICAL_OUTPUT','COMPLETED')and not t['index_only']:
            groups[t['series'],t['archive'],t['section'],t['surrogate_key'],t['raw_signature']].append(t)
    witness=[]
    for sig,g in groups.items():
        if len(g)<2:continue
        for i,r in enumerate(g):
            for q in g[:i]:
                if r['launch_signature']==q['launch_signature']:continue
                if 'local_only'not in(r['declaration'],q['declaration']):continue
                if r['file_kind']=='wg_mode'and q['file_kind']=='wg_mode'and r['requested_entry_z']==q['requested_entry_z']and r['archive']!='P5':continue
                if not(r['launch_file']!=q['launch_file']or r['source_set_sha256']!=q['source_set_sha256']or r['launch_type']!=q['launch_type']or r['requested_entry_z']!=q['requested_entry_z']):continue
                equiv[r['id']].add(q['id']);equiv[q['id']].add(r['id'])
                witness.append(dict(series=r['series'],left=r['id'],right=q['id'],left_launch=r['launch_file']or r['launch_type'],
                   right_launch=q['launch_file']or q['launch_type'],left_source_set=r['source_set_sha256'],right_source_set=q['source_set_sha256'],
                   nonlaunch_screening_key=r['surrogate_key'],same_monitor=r['mon_sha'],same_field_count=r['field_count'],same_field_hash=r['field_hash']))
    return witness,equiv
def recommendation(r):
    kind=r['file_kind'];local=r['declaration']=='local_only';old=r['series']=='history'
    seen=bool(r['mon_sha']);specific=kind in ('specific_field','vector_mode','other_file','file_without_resolved_path')
    if r['index_only'] or r['engine']=='femsim':return 'NA','INDEX_OR_EIGENMODE','No propagation claim'
    if r['conflict']:return 'A','GLOBAL_LOCAL_CONFLICT','Resolve precedence and rerun'
    if old and not seen:return 'NA','NO_DIRECT_RECEIPT','Input reference only'
    if r['state']in ('FAILED','BLOCKED'):return 'A','FAILED_OR_BLOCKED','Inspect solver and rerun'
    if local:
        if r['identical_despite_different_launch']:
            if kind=='wg_mode':
                return 'B','DEFAULT_GROUP_CONTROL','Same raw response as another declaration. Position and polarization unverified.'
            return 'A','INDISTINGUISHABLE_RAW_RESPONSE','Use explicit source and negative control before claiming requested field'
        if specific:return 'A','LOCAL_COMPLEX_SOURCE','Check a global counterpart and source-sensitive negative control'
        if kind=='scalar_basis':
            if r['strict_99p95pct']:return 'B','ENTRY_OVERLAP_ONLY','Retain measured entry. Verify default against global mode before using file identity.'
            if r['reference_98pct']:return 'B','BROAD_ENTRY_PASS_FILE_UNVERIFIED','Broad entry screen only. Recompute with a global source for file-mode attribution.'
            if seen:return 'A','ENTRY_FAILED_OR_MISSING','Explicit launch and first-sample check required'
            return 'B','PENDING_LOCAL_BASIS_CONTROL','Compare paired global source'
        if kind=='wg_mode':return 'B','UNPROVEN_POSITION_OR_MODE','Use paired default results only. Shift z and test arrival separately.'
        return 'B','LOCAL_OTHER_LAUNCH','Require positive and negative launch tests for source-sensitive claims'
    if specific:
        if r['source_matches_receipt']is False:return 'A','SOURCE_HASH_DISAGREEMENT','Reconcile input set before using output'
        if r['witnessed_files']!=r['source_files']and r.get('source_dependencies')and r['state']=='NOT_STARTED':return 'C','PENDING_HANDOFF','Reread input after producer task'
        if r['witnessed_files']!=r['source_files']or r['source_files']==0:return 'B','SOURCE_FILE_UNWITNESSED','Check materialization and native receipt'
        return 'C','EXPLICIT_COMPLEX_OR_VECTOR','Check incident field and coordinate/discretization separately in the originating study'
    if kind=='scalar_basis':
        if not seen:return 'C','PENDING_GLOBAL_CONTROL','Read native first sample after completion'
        if r['strict_99p95pct']:return 'C','OBSERVED_ENTRY_PASSED','Input projection passed only'
        if r['input_path'].startswith('facet/'):return 'C','INTENTIONAL_OFFSET','Input offset experiment. Compare to its centered reference only.'
        if r['input_path'].startswith(('bpm_align/e581','bpm_low/e581','J_real_geometry_crossing/native/G4_581_A_')):return 'A','FAILED_581_ENTRY','Reject as calibrated source. See section 09 for the aligned relaunch and curved controls.'
        return 'A','EXPLICIT_BASIS_REVIEW','Check intended modal mixture, numerical projection and source'
    if kind=='wg_mode':return 'C','EXPLICIT_MODE_REQUEST','Source position still needs a timing check'
    return 'C','OTHER_OR_IMPLICIT','No specific field inferred'
def attach(history,current):
    allr=history+current
    lookup={r['id']:r for r in allr}
    exact=defaultdict(set);globalrefs=defaultdict(set);witness,equiv=comparable(allr)
    links,past=source_domains()
    for r in allr:
        if r['series']=='2026':exact[r['input_sha256']].add(r['id'])
        if r['declaration'].startswith('global') and not r['index_only'] and r['mon_sha']:
            globalrefs[r['surrogate_key'],r['launch_file']].add(r['id'])
    for r in allr:
        k=r['id'];old=r['series']=='history'
        r['identical_despite_different_launch']=sorted(equiv[k])
        r['priority'],r['assessment'],r['required_control']=recommendation(r)
        global_candidates=globalrefs.get((r['surrogate_key'],r['launch_file']),set())if r['declaration']=='local_only'else set()
        r['same_unsourced_text_global_candidates']=sorted(global_candidates)
        r['global_candidates_strict_entry']=sorted(i for i in global_candidates if lookup[i]['strict_99p95pct']and r['source_set_sha256']and r['source_set_sha256']==lookup[i]['source_set_sha256'])
        targets=set(links[k])
        if old:
            targets.update(past.get('sha:'+r['input_sha256'],set()))
            r['same_deck_2026']=sorted(x for x in exact[r['input_sha256']] if lookup[x]['engine']==r['engine'])
            r['same_deck_and_launch_file_2026']=[x for x in r['same_deck_2026'] if not r['launch_file']or (r['source_set_sha256']and r['source_set_sha256']==lookup[x]['source_set_sha256'])]
            for x in r['same_deck_and_launch_file_2026']:targets.update(links[x])
            targets.update(past.get(shortpath(oldroot(r['archive'],r['section'])/Path(r['input_path']).parent),set()))
        r['scheduled_comparisons']=sorted(targets)
        r['scheduled_states']={q:lookup.get(q,{}).get('state')for q in sorted(targets)}
        r['compared_strict_entry']=sorted(i for i in targets if lookup.get(i,{}).get('strict_99p95pct'))
        r['authority']='source check only'
    cwrite('source/equal_raw_distinct_launch.csv',witness)
    vector_three(history)
    return witness
def vector_three(history):
    # Recheck the unrounded P5 FullWAVE records independently of historical
    # summaries. Only numeric assignment zero and launch scope are normalized.
    def strip_launch(r):
        text=(P/r['input_path']).read_text(encoding='utf8')
        return [re.sub(r'=\s*0(?:\.0+)?$', '= 0',s.strip())for s in LOCAL.sub('',text).splitlines()if s.strip()and not KEY.match(s)]
    roles={r['input_path'].split('/')[2]:r for r in history if r['archive']=='P5'and r['section']in ('G','I') and r['mon_sha']and r['engine']=='fullwave'}
    checks=[]
    for a,b,c in [('straight_g024','straight_g024_vector02','straight_g024_vector02_global'),
                  ('cal_P1','cal_P1_mode2','fileglobal_m2_blank'),('orth_P1','orth_P1_mode2','fileglobal_m2_crossing')]:
        x,y,z=[roles[s]for s in (a,b,c)]
        assert x['raw_signature']and x['raw_signature']==y['raw_signature']and y['raw_signature']!=z['raw_signature']
        assert x['field_count']==y['field_count']==z['field_count']and y['source_set_sha256']==z['source_set_sha256']
        assert strip_launch(x)==strip_launch(y)==strip_launch(z)
        y['verified_global_archive_role']=z['id']
        checks.append(dict(section=y['section'],default_role=a,default_id=x['id'],local_mode2=b,local_id=y['id'],
          global_mode2=c,global_id=z['id'],components_and_monitor=1+y['field_count'],default_and_local_equal=True,
          normalized_nonlaunch_deck_equal=True,source_component_set_sha256=y['source_set_sha256'],local_monitor_sha256=y['mon_sha'],
          global_monitor_sha256=z['mon_sha'],monitor_changed=z['mon_sha']!=y['mon_sha'],field_set_changed=z['field_hash']!=y['field_hash'],
          local_field_hash=y['field_hash'],global_field_hash=z['field_hash']))
    cwrite('source/P5_global_vector_witnesses.csv',checks)
def report(history,current,witness):
    h0=[r for r in history if r['archive']!='sp3d-prior' and r['state']=='HISTORICAL_OUTPUT'and r['mon_sha']and not r['index_only']]
    c0=[r for r in current if not r['index_only']and r['engine']!='femsim']
    def profile(records):
        loc=[r for r in records if r['declaration']=='local_only']
        scal=[r for r in loc if r['file_kind']=='scalar_basis'and r['mon_sha']]
        gs=[r for r in records if r['declaration'].startswith('global')and r['file_kind']=='scalar_basis'and r['mon_sha']]
        complex0=[r for r in records if r['file_kind']in ('vector_mode','specific_field')]
        return dict(records=len(records),local_requests=len(loc),local_kind=Counter(r['file_kind']for r in loc),
          local_readouts=sum(bool(r['mon_sha'])for r in loc),local_exact_negative_controls=sum(bool(r['identical_despite_different_launch'])for r in loc),
          local_scalar_observed=len(scal),local_scalar_98pct=sum(bool(r['reference_98pct'])for r in scal),
          local_scalar_99p95pct=sum(bool(r['strict_99p95pct'])for r in scal),global_scalar_observed=len(gs),global_scalar_99p95pct=sum(bool(r['strict_99p95pct'])for r in gs),
          complex_vector_requests=len(complex0),explicit_complex_vector_consistent_files=sum(r['declaration'].startswith('global')and r['witnessed_files']==r['source_files']and r['source_files']>0 and r['source_matches_receipt']is not False for r in complex0),
          local_complex_vector=sum(r['declaration']=='local_only'for r in complex0),
          local_complex_vector_ids=[r['id']for r in complex0 if r['declaration']=='local_only'],
          local_by_assessment=Counter(r['assessment']for r in loc),global_by_assessment=Counter(r['assessment']for r in records if r['declaration'].startswith('global')),
          missing_local_scalar_comparison=[r['id']for r in loc if not r['scheduled_comparisons']and r['file_kind']=='scalar_basis'] if records is c0 else None,
          final_receipt_conflicts=[r['id']for r in records if r['source_matches_receipt']is False])
    out=dict(utc=utc(),historical_reference_rows=len(history),current_reference_rows=len(current),history_observed_distinct_archive_groups=profile(h0),current_native_propagation=profile(c0),
          pending_materialization=len(safe(SCOPE/'current_source_inputs_pending.csv')),equal_raw_pairs=len(witness),
          limitations=['Archive references can overlap. The history profile excludes the sp3d-prior secondary index, index profiles and inputs without native monitor receipts.',
             'A repeated raw response requires an equal monitor digest and at least one equal terminal field set with distinct source declarations or source bytes. Source-stripped text groups are candidates, never proof of identical full physics.',
             'Entry screens use target FILE_POWER along path 1 divided by total window at z=0. They do not establish mode phase, vector orthogonality or output convergence.',
             'The 98 percent broad screen is a reference diagnostic. The 99.95 percent screen is a stricter audit criterion. Neither supersedes each study-specific law.',
             'A complex-file hash identifies a staged input. A successful physical excitation for that input still requires source-sensitive validation.'])
    jwrite('source/SOURCE_DECISIONS.json',out)
    cwrite('source/historical_source_decisions.csv.gz',history)
    cwrite('source/current_source_decisions.csv',current)
    cwrite('source/priority_launch_review.csv',[r for r in h0+c0 if r['priority']=='A'])
    cwrite('source/specific_field_review.csv',[r for r in h0+c0 if r['file_kind']in ('specific_field','vector_mode')])
    cwrite('source/local_scope_review.csv.gz',[r for r in h0+c0 if r['declaration']=='local_only'])
    print(json.dumps({k:{x:y for x,y in v.items()if not isinstance(y,dict)and x!='local_complex_vector_ids'}for k,v in out.items() if isinstance(v,dict)}))
def main():
    legacy,now=fw_context()
    history=prepare('history',history_manifest(),legacy,'--verify'in sys.argv)
    current=prepare('2026',{},now)
    witness=attach(history,current)
    report(history,current,witness)
if __name__=='__main__':main()
