"""Reconcile the 947 frozen keys to live 2026 dispatch IDs, preserving repeated observations."""
from audit_common import *
import sqlite3
R=D.parent
BP=R/'06_SPATIAL_BEND_CONVERGENCE'
TX=R/'05_REAL_3D_PROXIMITY'
def current():
    db=sqlite3.connect('file:'+(R/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True,timeout=12)
    statuses={k:(s,rc,json.loads(js)) for k,s,rc,js in db.execute("SELECT id,state,rc,spec FROM jobs WHERE lane='cpu'")}
    db.close()
    return statuses
def canonical_text(d):
    # Only the two literal global PML widths may move within the header. All other order stays fixed.
    p=re.compile(r'(?<![\w.])[-+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][-+]?\d+)?(?![\w.])')
    data=[p.sub(lambda z:str(float(z[0])),l).strip() for l in d.splitlines() if l.strip()]
    sections=next((i for i,v in enumerate(data) if v.startswith(('launch_field ','segment ','monitor ','pathway '))),len(data))
    pair=[]
    for key in ('pml_width_x','pml_width_y'):
        hits=[(i,v) for i,v in enumerate(data) if key in v]
        if len(hits)!=1 or hits[0][0]>=sections or not re.fullmatch(key+r' = [0-9]+[.][0-9]+',hits[0][1]):return '\n'.join(data)
        pair.append(hits[0][1])
    return '\n'.join(pair+[v for v in data if v not in pair])
def main():
    db=current();alias={};known={}
    plans=cread(D/'frozen_947_audit.csv');keyed={r['job_key']:r for r in plans};assert len(keyed)==947
    with gzip.open(D/'legacy_specs_1577.jsonl.gz','rt',encoding='utf-8-sig') as f:
        source={}
        for text in f:
            row=json.loads(text);k=row['job_key']
            if k in keyed:source[k]=row
    assert len(source)==947
    resolved={r['legacy_key']:r for r in rows(BP/'recovery_map_930.csv')}
    review={r['legacy_key']:r for r in rows(BP/'historical_recovery_state.csv')}
    exitinfo={r['id']:r for r in rows(TX/'exit_evidence.csv')}
    science={}
    for f in R.glob('*/*.science.csv'):
        for r in rows(f):
            if r.get('id'):science[r['id']]=r
    staged={}
    for folder in [BP,R/'07_COMPLETE_ROUTE_PROPAGATION',TX]:
        for f in folder.glob('*.queue.jsonl'):
            for l in f.read_text(encoding='utf-8-sig').splitlines():
                if not l.strip():continue
                a=json.loads(l)
                if a['lane']=='cpu':staged[a['id']]=a
    file_hash={}
    def digest(p):
        s=p.stat();key=(s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns)
        if key not in file_hash:file_hash[key]=sha(p)
        return file_hash[key]
    index=[]
    for old in plans:
        k=old['job_key'];r=source[k]
        assert r['name']==old['name'] and r['design_sha256']==old['design_sha256']==sha(r['design'].encode())
        series=old['series'];role=old['name'];prior=None
        if k in resolved:
            p=resolved[k];job=p['task_id'];decision=p['decision'];prior=p['previous_output']
            assert p['original_design_sha256']==r['design_sha256'] and p['legacy_name']==role
        elif series in ('exit_control','exposure_checks'):
            job=('exit_' if series=='exit_control' else 'exp_')+role
            decision='MATCHED_RECEIVER_CONTROL' if series=='exit_control' else 'MATCHED_EXPOSURE_PROBE'
        else:raise ValueError(old)
        if job:
            prior=prior or None
            if job in db:state,rc,spec=db[job]
            elif job in staged:state,rc,spec='STAGED',None,staged[job]
            else:state,rc,spec='NOT_REGISTERED',None,None
            if spec:
                root=R/spec['cwd'];args=spec['cmd'][6:]
                assert spec['cmd'][1:5]==['-hide','design.ind','prefix=out','wait=0']
                outputs=spec['expects'];cmdthreads=spec['cmd'][5]
            else:root=None;args=None;outputs=None;cmdthreads=None
        else:
            assert decision=='REUSED_2020_EXACT_CASE_ALIAS' and prior
            root=RAW/prior;data=jread(root/'execution.json');state='REUSED_HISTORICAL';rc=data['rc']
            args=data['args'][5:];outputs=r['expected'];cmdthreads=data['args'][4]
        expected={**r['basis_sha256'],**r['auxiliary_sha256']}
        extra={};match='UNASSIGNED';real=None;aux=None;receipt=None;outputs_complete=None;native_ledger=None
        if root:
            real=digest(root/'design.ind')
            if real==r['design_sha256']:match='BYTE_IDENTICAL'
            elif decision=='NUMERICALLY_IDENTICAL_PML_ALREADY_QUEUED' and canonical_text((root/'design.ind').read_text(encoding='ascii'))==canonical_text(r['design']):match='EQUAL_NUMERIC_TOKENS'
            else:match='REVIEW_CHANGE'
            if not job:
                actual=data['basis_sha256']
                extra={name:actual.get(name) for name in expected if actual.get(name)!=expected[name]}
                receipt=digest(root/'execution.json')
            else:
                for name,h in expected.items():
                    file=root/name
                    check=digest(file) if file.exists() else None
                    if check!=h:extra[name]=check
                if state=='COMPLETED':
                    if not (root/'task.json').exists():raise ValueError(root)
                    t=jread(root/'task.json');assert t['id']==job and t['state']=='COMPLETED' and t['rc']==rc==0
                    receipt=digest(root/'task.json');native_ledger=t.get('outputs')
            aux=not extra
            if state in ('COMPLETED','REUSED_HISTORICAL'):
                outputs_complete=all((root/f).is_file() for f in outputs)
        identical_args=(args==r['args']);expected_files=set(outputs or [])==set(r['expected'])
        quality=science.get(job,{})
        metering=review.get(k,{})
        observed=quality.get('status') or metering.get('metering_status')
        if state=='COMPLETED' and series=='exit_control' and job in exitinfo and not observed:observed='RECEIPT_AND_FIELD_TABLE'
        evidence=quality.get('evidence') or metering.get('evidence')
        if job and job in exitinfo and not evidence:evidence=(TX/'exit_evidence.csv').relative_to(R).as_posix()
        index.append(dict(frozen_line=old['frozen_line'],job_key=k,name=r['name'],tier=r['tier'],series=series,unit_kind=old['kind'],
             original_disposition=old['disposition'],mapping=decision,id=job,run_status=state,rc=rc,review_label=observed,science_source=evidence,
             historical_alias_output=prior or None,physical_job_dir=(root.relative_to(R).as_posix() if root and job else str(root) if root else None),
             old_design_sha256=r['design_sha256'],current_design_sha256=real,deck_check=match,auxiliary_matched=aux,auxiliary_mismatches=extra,
             old_arguments=r['args'],current_arguments=args,postprefix_arguments_matched=identical_args,threads_argument=cmdthreads,matching_expected_files=expected_files,
             complete_output_names=outputs_complete,receipt_sha=receipt,observed_output_hashes=native_ledger,
             reduction_dependencies=old['reduction_dependencies'],comparison_keys=old['comparison_keys']))
    cwrite('current_mapping_947.csv',index)
    flags=[r for r in index if r['deck_check'] not in ('BYTE_IDENTICAL','EQUAL_NUMERIC_TOKENS') or not r['auxiliary_matched'] or not r['postprefix_arguments_matched'] or not r['matching_expected_files'] or r['complete_output_names'] is False]
    cwrite('current_mapping_exceptions.csv',flags,fields=list(index[0]))
    ids={r['id'] for r in index if r['id']}
    out=dict(utc=utc(),all=947,unique_ids=len(ids),aliases_without_new_jobs=sum(not r['id'] for r in index),state_by_key=Counter(r['run_status'] for r in index),
       states_by_job=Counter(db[k][0] if k in db else 'NOT_REGISTERED' for k in ids),
       mapping=Counter(r['mapping'] for r in index),input_class=Counter(r['deck_check'] for r in index),review_flags=len(flags),
       identical_args=sum(r['postprefix_arguments_matched'] for r in index),auxiliary_match=sum(bool(r['auxiliary_matched']) for r in index),
       note='A solver process, an exact input, a paired observation and an accepted scientific result are separate fields. A historical alias is not a new run.')
    jwrite('CURRENT_947.json',out);print(out)
if __name__=='__main__':main()
