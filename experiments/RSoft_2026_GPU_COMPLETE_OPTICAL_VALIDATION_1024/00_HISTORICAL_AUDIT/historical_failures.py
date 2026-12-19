"""Read all retained failed/unclean attempt receipts, solver and diagnostic logs.
Input-equal successes are candidates for review, not automatic scientific substitutes.
"""
from audit_common import *
import itertools
def path_long(p):
    p=Path(p)
    if os.name=='nt' and len(str(p))>=248 and not str(p).startswith('\\\\?\\'):return Path('\\\\?\\'+str(p))
    return p
def digest(p):
    q=path_long(p)
    return sha(q) if q.is_file() else ''
def parse_attempts():
    f=F/'evidence/native_run_ledger.csv'
    for i,r in enumerate(rows(f),2):
        loc=PHASES[int(r['phase'])];p=loc/r['source_record']
        yield dict(archive='P1-4',phase=r['phase'],id=r['attempt_identity'],solver=r['solver'],kind=r['kind'],
                index=str(f),line=i,role='native',folder=str(p.parent),record=str(p),record_hash='',native_state=r['status'],
                disposition=r['detail'],rc=r['return_code'],input_hash=r['input_sha256'],input_file=str(loc/r['input_project']),
                detail=r['cancellation_reason'],flagged=r['status']!='success',usable=r['status']=='success')
    f=P/'archive/native_attempt_index.csv'
    for i,r in enumerate(rows(f),2):
        p=P/r['path'];q=P/r['classification_receipt']
        yield dict(archive='P5',phase=r['stage'],id=r['case'],solver=r['solver'],kind='native',index=str(f),line=i,role='native',
                folder=str(p),record=str(q),record_hash=r['classification_sha256'],native_state=r['original_state'],
                disposition=r['final_state'],rc=r['return_code'],input_hash=r['input_key'],input_file=str(p/'design.ind'),
                detail=r['initial_receipt'],flagged=r['final_state']!='usable',usable=r['final_state'].startswith('usable'))
    f=C/'evidence/native_attempts.csv'
    for i,r in enumerate(rows(f),2):
        p=CR[r['root_id']]/r['source_attempt'];q=p/'execution.json'
        yield dict(archive='CROSS',phase=r['phase'],id=r['source_attempt'],solver=r['solver'],kind=r['subset'],index=str(f),line=i,
                role=r['role'],folder=str(p),record=str(q),record_hash=r['execution_sha256'],native_state=r['status'],
                disposition=r['status'],rc=r['return_code'],input_hash=r['input_sha256'],input_file=str(p/'design.ind'),
                detail='',flagged=r['status']!='success',usable=r['status']=='success')
    f=S/'native_simulation_ledger.csv'
    fails={v['attempt_dir'] for v in rows(S/'evidence/native_failures.csv')}
    for i,r in enumerate(rows(f),2):
        p=RAW/r['attempt_dir']
        yield dict(archive='SP3D',phase=r['series'],id=r['case'],solver=r['solver'],kind=r['job_kind'],index=str(f),line=i,role='native',
                folder=str(p),record=str(p/'execution.json'),record_hash=r['execution_sha256'],native_state='launcher_success='+r['launcher_success'],
                disposition=r['disposition'],rc=r['rc'],input_hash=r['design_sha256'],input_file=str(p/'design.ind'),
                detail='missing='+r['missing'],flagged=r['attempt_dir'] in fails,usable=r['attempt_dir'] not in fails)
RX=re.compile(r'exception|error|not found|invalid|timeout|timed.out|memory|failed|warning|aborted|interrupted|unsupported|cannot|unrecognized|critical|license|拒绝|异常|错误|超时|中断',re.I)
def log_excerpt(f):
    x=path_long(f).read_bytes()
    try:s=x.decode('utf-8-sig')
    except UnicodeError:s=x.decode('gb18030','replace')
    out=[]
    if f.suffix=='.json':
        j=json.loads(s)
        if isinstance(j,dict):
            for k,v in j.items():
                if v and re.search(r'^errors?$|^failure$|issue|missing|warn|cancel|timeout|timed_out|exception|reject|diagnos|reason|note|recheck|status|solver_errors|requalif|superseded|error_message',k,re.I):
                    out.append(f'{k}={str(v)[:550]}')
    else:
        lines=s.splitlines()
        for i,l in enumerate(lines):
            if RX.search(l) and not re.search(r'no error|(?:0|no)\s+warnings|license.+(?:ok|successful)|errors?\s*[:=]\s*0',l,re.I):
                out.append(' '.join(q.strip() for q in lines[i:i+3])[:550])
    return len(x),sha(x),list(dict.fromkeys(out))[:12]
def attempt_logs():
    all_rows=list(parse_attempts())
    assert len(all_rows)==4901
    by=defaultdict(list)
    for r in all_rows:
        if r['usable'] and r['input_hash']:by[r['archive'],r['phase'],r['solver'],r['input_hash']].append(r)
    selected=[];logs=[]
    for r in all_rows:
        if not (r['flagged'] or r['rc']!='0' or 'exception' in r['native_state']):continue
        p=Path(r['folder']);q=Path(r['record']);d=digest(q)
        assert d and (not r['record_hash'] or d==r['record_hash']),(q,r['record_hash'],d)
        r['record_hash']=d
        r['deck_sha256']=digest(Path(r['input_file']))
        if r['archive']=='P1-4':assert r['deck_sha256']==r['input_hash']
        same=[k['line'] for k in by[r['archive'],r['phase'],r['solver'],r['input_hash']] if k['line']!=r['line']]
        r['same_design_candidate_lines']=same
        r['retry_identity_basis']='P5 input_key' if r['archive']=='P5' else 'same deck SHA only, independent checks still required'
        candidates=[path_long(f) for f in path_long(p).iterdir() if f.is_file() and
             (f.suffix.lower()=='.log' or f.name.lower() in ['log.txt','mpiexeclog.txt','reject.txt','failure.txt','error.txt']
              or (f.suffix.lower()=='.json' and not any(w in f.name.lower() for w in ('resource','case.json','machine','running.json','state.json','field.json','data.json'))))]
        candidates=sorted(set([*candidates,path_long(q)]),key=str)
        excerpts=[]
        for item in candidates:
            size,h,issues=log_excerpt(item)
            logs.append(dict(archive=r['archive'],phase=r['phase'],index_line=r['line'],file=str(item),bytes=size,sha256=h,notes=issues))
            if issues:excerpts+=issues
        r['files_reviewed']=len(candidates)
        r['diagnostic_excerpt']=list(dict.fromkeys(excerpts))[:10]
        if r['rc']=='3221225477':
            r['classification']='EXCEPTION_WITH_LEGACY_REQUALIFICATION' if r['usable'] else 'EXCEPTION_KEEP_DIAGNOSTIC_ONLY'
        elif r['disposition'] in ('usable_requalified','rechecked_vector_payload'):r['classification']='ARCHIVE_RECHECKED_REVIEW_SCOPE'
        elif r['usable']:r['classification']='NONSTANDARD_RECEIPT_REVIEW_SCOPE'
        elif 'timeout' in r['disposition'] or 'interrupted' in r['disposition'].lower() or r['native_state']=='interrupted':r['classification']='INTERRUPTED_OR_TIMEOUT'
        elif r['rc']=='0':r['classification']='EXIT_0_GATE_OR_PAYLOAD_REJECTED'
        else:r['classification']='FAILED_OR_UNCONFIRMED'
        selected.append(r)
    critical=[r for r in selected if r['flagged']]
    assert len(critical)==86
    cwrite('failures/native_flagged_86.csv',critical)
    cwrite('failures/all_nonstandard_receipts.csv',selected)
    cwrite('failures/reviewed_logs.csv.gz',logs)
    return dict(native_attempts=len(all_rows),flags=len(critical),archive_flags=Counter(r['archive'] for r in critical),
          receipts_including_nonstandard_exit=len(selected),reviewed_log_and_receipt_files=len(logs),reviewed_log_bytes=sum(r['bytes'] for r in logs),
          code_3221225477_by_archive={k:dict(Counter('accepted_historically' if r['usable'] else 'not_accepted' for r in selected if r['archive']==k and r['rc']=='3221225477')) for k in ['P1-4','P5','SP3D']},
          categories=Counter(r['classification'] for r in selected))
def prelaunch():
    a=cread(P/'archive/native_attempt_index.csv');out=[]
    for v in rows(P/'archive/reuse_and_derived_index.csv'):
        if v['kind'] not in ('prelaunch_failure','withheld_at_preflight'):continue
        path=P/v['source'];stage=v['stage'];key=v['key']
        if stage=='H':
            detail=jread(path)['native_cases'][v['identity']]['path'];key,=re.findall(r'(?<=[\\])([a-f0-9]{16})(?=[\\])',detail)
            assert key in ('38f41c3b3f712472','5d5a82005ad81770')
        elif stage=='D':
            detail=path.read_text(encoding='utf-8-sig',errors='ignore')[-600:]
        else:
            q=cread(path)[int(v['source_line'])-2];detail=q.get('reason',q.get('detail'))
        hits=[r for r in a if r['stage']==stage and r['final_state'].startswith('usable') and key and r['input_key'].startswith(key)]
        assert len(hits)==(0 if stage=='K' else 1)
        out.append(dict(**v,source_sha256=digest(path),reason=detail,input_prefix=key,native_recovered=bool(hits),
          replacement_case=(hits or [{}])[0].get('case'),replacement_path=(hits or [{}])[0].get('path'),
          replacement_input_key=(hits or [{}])[0].get('input_key'),replacement_evidence=(hits or [{}])[0].get('classification_sha256'),
          new_work='09_MULTIPLE_CROSSINGS/06_k743.queue.jsonl' if stage=='K' else ''))
    assert len(out)==18
    cwrite('failures/prelaunch_18.csv',out)
    return dict(no_solver_launch=len(out),prior_native_replacements=sum(r['native_recovered'] for r in out),prior_withheld_quartet='K pair743_base_fwd_m0')
if __name__=='__main__':
    res=dict(updated_utc=utc(),**attempt_logs(),**prelaunch(),note='Retained classifications are historical. An archived success or a matched design does not establish scientific convergence.')
    jwrite('FAILURE_AUDIT.json',res);print(res)

