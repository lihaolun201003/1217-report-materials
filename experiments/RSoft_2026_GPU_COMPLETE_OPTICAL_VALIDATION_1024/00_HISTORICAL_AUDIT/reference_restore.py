"""Source-address map for packaged copies that omit large field files.
A substitute source folder never establishes a successful propagation.
"""
from source_scope import oldroot
from audit_common import *
from cross_reference import groups
R=D.parent;REF=D/'references';X=next(R.glob('08_*'))/'reconstructed'
def decks():
    h=cread(REF/'historical_deck_dependencies.csv.gz')
    u=cread(REF/'current_deck_dependencies.csv.gz')
    prior={q['id']:q for q in rows(D/'source/historical_source_decisions.csv.gz')}
    history=defaultdict(list);modern=defaultdict(list)
    for index,vec in [(history,h),(modern,u)]:
        for r in vec:
            if r['found']==r['file_refs'] and int(r['found']):index[r['deck_sha256']].append(r)
    escape={f"{r['name']}_{r['grid']}_{r['mode']}":r for r in rows(S/'06_physical_mechanism/escape/trials.csv')}
    pilot=jread(CR['p0']/'coordination/straight_reference_reuse_offline/offline_audit.json')['pilot']
    original=pilot['reference_file_hashes'];pinned=uid(original)
    assert len(original)==36 and all(sha(X/'decks/fullwave'/k)==v for k,v in original.items())
    preparatory={r['sha256']:r['auxiliary_set_sha256']for r in rows(X/'P3_roles.csv')}
    preparatory[pilot['deck_sha256']]=pinned
    answer=[]
    for r in h:
        if r['file_refs']==r['found']:continue
        k=r['id'];key=r['deck_sha256'];mon=prior[k]['mon_sha'];cand=history[key]
        observed=r['state']=='OBSERVED'
        station=Path(r['source']).stem
        evidence='';carried=None;new=False
        if observed:
            cand=[t for t in cand if prior[t['id']]['mon_sha']==mon and mon]
            evidence='DESIGN_AND_RAW_MONITOR_MATCH'
        elif r['archive']=='sp3d-release'and station in escape and 'incident.fld'in json.loads(r['files']):
            row=escape[station]
            cand=[t for t in cand if t['archive']=='sp3d-native'and t['source']==row['path']+'/design.ind']
            assert len(cand)==1,(r['source'],row['path'])
            folder=RAW/row['path']
            carried=sha(folder/'incident.fld')
            assert carried==row['parent_field']==sha(RAW/row['parent']/'out.fld')
            assert sha(folder/'out.mon')==row['monitor_sha']
            evidence='ESCAPE_PARENT_FIELD_MONITOR_AND_DESIGN_MATCH'
        elif cand:evidence='DESIGN_MATCH_UNIQUE_FIELD_SET'
        elif key in modern and r['archive']=='sp3d-release':
            cand=modern[key];new=True;evidence='RECONSTRUCTED_WITH_SAME_2026_DECK'
        elif key in preparatory:
            assert preparatory[key]==pinned and sorted(json.loads(r['files']))==sorted(original)
            evidence='PINNED_PREPARED_VECTOR_SET'
        else:evidence='UNRESOLVED'
        ids=sorted(t['id']for t in cand)
        identities=set(t['field_set_sha256']for t in cand)
        if len(identities)>1:evidence='MULTIPLE_FIELD_SETS_UNRESOLVED'
        exemplar=cand[0]if cand and len(identities)==1 else None
        if exemplar:
            p=exemplar
            loc=(R if new else oldroot(p['archive'],p['section']))/p['source']
            folder=loc.parent
            assert json.loads(p['files'])==json.loads(r['files'])
            assert p['deck_sha256']==r['deck_sha256']
            signature=p['field_set_sha256']
        elif evidence=='PINNED_PREPARED_VECTOR_SET':
            folder=X/'decks/fullwave';signature=pinned
        else:folder=signature=None
        answer.append(dict(id=k,archive=r['archive'],state=r['state'],source=r['source'],deck_sha256=key,
                 named_references=int(r['file_refs']),observed_monitor_sha=mon,comparison=evidence,
                 candidate_ids=ids,distinct_field_sets=len(identities) if cand else int(bool(signature)),source_folder=str(folder)if folder else None,
                 field_set_sha256=signature,parent_field_sha256=carried,duplicate_evidence=observed,source_located=bool(signature)))
    cwrite('references/recovered_field_locators.csv.gz',answer)
    cwrite('references/field_locators_unresolved.csv',[r for r in answer if not r['source_located']],list(answer[0]))
    result=dict(utc=utc(),packaged_inputs=len(answer),package_level_file_references=sum(x['named_references']for x in answer),
         candidates_by_evidence=Counter(x['comparison']for x in answer),source_located=sum(x['source_located']for x in answer),
         observed_archives_reconnected=sum(x['source_located']and x['duplicate_evidence']for x in answer),
         still_unlocated=sum(not x['source_located']for x in answer),limits='An input template has no implied successful solve. Identical deck and observed monitor identify a second archive reference, not a second independent sample.')
    jwrite('references/FIELD_RECOVERY.json',result);print(result)
def vendor_copy():
    src=next((P/'G_fullwave_power_normalization/native/official_wg3d').glob('*/*/case.json'))
    meta=jread(src);case=src.with_name('design.ind')
    assert sha(case)==meta['design_sha256']
    # Reverse only the documented source-to-fixture edits from queue_g. The
    # archived pre-edit digest must match before publishing a recovered copy.
    header='fdtd_dft_cw_timewindow = 8*free_space_wavelength\n'
    fixture=case.read_text(encoding='ascii')
    assert fixture.startswith(header) and fixture.count('\ntime_monitor 5\n')==1
    original,suffix=fixture[len(header):].split('\ntime_monitor 5\n')
    edits=[('fdtd_stop_time = 16.65','fdtd_stop_time = 48'),('fdtd_stop_auto = 1','fdtd_stop_auto = 0'),
           ('fdtd_stop_time_auto = 1','fdtd_stop_time_auto = 0')]
    for before,after in edits:
        assert original.count(after)==1
        original=original.replace(after,before)
    recovered=original.replace('\n','\r\n').encode('ascii')
    assert sha(recovered)==meta['source_sha256']
    for before,after in edits:original=original.replace(before,after)
    replay=(header+original+'\ntime_monitor 5\n'+suffix).encode('ascii')
    assert replay==case.read_bytes()
    dest=REF/'restored_vendor_example/wg3d.ind';dest.parent.mkdir(exist_ok=True)
    if not dest.is_file():dest.write_bytes(recovered)
    assert sha(dest)==meta['source_sha256']
    jwrite('references/VENDOR_EXAMPLE.json',dict(utc=utc(),historical_source=meta['source'],historical_source_present=Path(meta['source']).is_file(),
        archived_case=str(case),archived_case_sha256=sha(case),source_pin_metadata=str(src),source_pin_sha256=sha(src),
        transformation_script=str(P/'G_fullwave_power_normalization/queue_g.py'),copy=dest.relative_to(D).as_posix(),
        source_bytes=len(recovered),expected_source_sha256=meta['source_sha256'],recovered_source_sha256=sha(dest),
        source_digest_matches=True,forward_replay_matches=True,
        scope='Exact bytes restored from the archived modified example, with the 2020.03 source digest pinned in case.json. No original installation or fresh simulation implied.'))
    return dest
def redirect():
    reports=[]
    for r in rows(REF/'static_unresolved.csv'):
        x=Path(r['referenced']);p=r['project'];candidates=[];reason=None;flags=[]
        if p=='CROSSING':
            for k in ('P0','P1','P2'):
                root=C/'evidence/historical'/k
                if x.is_relative_to(root):candidates.append(C/x.relative_to(root))
            if x.name=='P2_HANDOFF.md':candidates.append(C/x.name)
            if x.name=='p0_case_dependency_handoff.json':candidates.append(CR['p0']/'coordination'/x.name)
            if x.name=='simulation_manifest.json':candidates.append(C/x.name)
            if x.name==C.name:candidates.append(C)
            reason='ARCHIVED_CROSSING_DIRECTORY_CHANGED'
        elif p=='FINAL':
            candidates.append(PHASES[1] if x.name==PHASES[1].name else PHASES[1]/x.name)
            reason='PHASE1_NATIVE_ROOT_IN_WORKSPACE'
        elif p in ('new_00','new_09')and Path(r['source_path']).name=='common.py':
            # These are frozen helper copies. No path aliases are changed in
            # them because numerical task hashes include their exact bytes.
            helper=R/r['source_path'];assert sha(helper)==sha(S/'scripts/common.py')
            candidates.append(EX/x.name);reason='PINNED_HELPER_DECLARATION_ONLY'
        elif p=='INCLINED':
            candidates.extend([EX/'variable_bend_radius_1024/00_baseline_frozen/process_rules.json',
               WORK/'1217-report-materials/experiments/variable_bend_radius_1024/00_baseline_frozen/process_rules.json'])
            reason='RESOLVE_VIA_HISTORICAL_ROUTING_ROOT'
        elif p=='Phase5'and x.name=='wg3d.ind':
            candidates.append(vendor_copy())
            reason='VENDOR_BYTES_RESTORED_SHA_AND_FORWARD_REPLAY'
            flags.append('Recovery copy, independent of the old installation location.')
        if not candidates:candidates.extend(Path(v)for v in json.loads(r['alternates']))
        targets=[t for t in candidates if t.exists()]
        alt=[str(q)for q in targets]
        hashes=[sha(q)if q.is_file()else None for q in targets]
        if not targets:flags.append('Missing path needs scope review')
        reports.append(dict(project=p,source=r['source_path'],line=r['line'],unavailable_literal=str(x),
                    resolution=reason,alternative_locations=alt,alternative_sha256=hashes,located=bool(targets),flags=flags))
    cwrite('references/static_redirects.csv',reports)
    print('static',len(reports),Counter((x['located'],x['resolution']) for x in reports))
def archived_failures():
    records=cread(REF/'current_jobs.csv');by={r['id']:r for r in records};result=[]
    for r in records:
        if 'launcher_script_missing'not in r['issues']:continue
        target=r['id'].split('__failed_')[0];t=by.get(target,{})
        scripts=[x for x in json.loads(t.get('resolved_paths','[]'))if x.endswith('.py')]
        supported=next((f for f in scripts if (R/f).exists()),None)
        result.append(dict(archived=r['id'],failed_path=r['cwd'],active_task=target,active_state=t.get('state'),active_cwd=t.get('cwd'),
             script=supported,script_sha256=sha(R/supported)if supported else None,
             explanation='The failed task was moved to raw evidence. Its relative command path belongs to its original working directory.'))
    if result:cwrite('references/relocated_failed_commands.csv',result)
    print('moved',len(result),Counter(v['active_state']for v in result))
if __name__=='__main__':decks();redirect();archived_failures()
