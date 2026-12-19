"""Reconcile historical P3 and P4 source roles against the active 2026 specs.
Read-only with respect to the angle study and scheduler. No solver is executed.
"""
from audit_common import *
import sqlite3
ROOT=D.parent
A=ROOT/'08_CROSSING_ANGLE_RESEARCH'; X=A/'reconstructed'
HEADER=b'fdtd_gpu = 1\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\nfdtd_float = 1\n'
CASE='a60_g0.24_time_1.5'
TRUNCATE='audit_time225_tmn'
def key(r):
    return (r['source'],r['case_id'],r['role'])
def inputs():
    files=['reconstructed/P3_roles.csv','reconstructed/P4_roles.csv','migration_ledger.csv','launch_revision.csv',
           'reconstructed/p1h_global_refs.csv','declared/commit.json','p1h_launch_z_effect.csv']
    assert sha(A/'launch_revision.csv')==jread(A/'declared/commit.json')['arm_file_sha']
    return {k:sha(A/k) for k in files}
def active():
    db=sqlite3.connect('file:'+(ROOT/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    out={k:(st,json.loads(t)) for k,st,t in db.execute("SELECT id,state,spec FROM jobs WHERE id GLOB 'ang*' OR id GLOB 'p1h_*' OR id GLOB 'fw_*' OR id GLOB 'audit_time*'")}
    db.close()
    for f in A.glob('*.pending.jsonl'):
        for line in f.read_text(encoding='utf-8-sig').splitlines():
            if not line:continue
            j=json.loads(line)
            if j['id'] not in out:out[j['id']]=(f.name.split('.')[0].upper()+'_NOT_QUEUED',j)
    return out
def full_body(old):
    decl=[s.strip() for s in old.splitlines()if re.match(rb'^\s*launch_\w+\s*=',s)]
    assert len(decl)==3 and decl[:2]==[b'launch_pathway = 1',b'launch_type = LAUNCH_WGMODE'] and decl[2].startswith(b'launch_position_z = ')
    return b'\n'.join(decl)+b'\n'+old
def bp_body(old):
    m=re.search(rb'(?ms)^launch_field 1\n(.*?)^end launch_field\n',old)
    assert m
    decl=[s.strip()for s in m.group(1).splitlines()]
    assert decl==[b'launch_pathway = 1',b'launch_type = LAUNCH_FILE',b'launch_file = basis0.dat']
    return b'\n'.join(decl)+b'\n'+old[:m.start()]+old[m.end():]
def physical(e,b,aux):
    return uid(dict(solver=e,original_input_sha256=sha(b),auxiliary_set_sha256=aux,monitor_step_size=1.0 if e=='beamprop' else None))
def main():
    manifest=inputs();current=active()
    orig={key(r):r for f in ['P3_roles.csv','P4_roles.csv']for r in rows(X/f)}
    old={key(r):r for r in rows(A/'migration_ledger.csv')}
    fw={key(r):r for r in rows(A/'launch_revision.csv')}
    bp={key(r):r for r in rows(X/'p1h_global_refs.csv')if r['source']=='P4'}
    assert len(orig)==818 and set(old)==set(orig) and len(bp)==18
    aliases=defaultdict(list)
    for q in fw.values():aliases[q['old_key']].append(q)
    names={};cache={};modes_verified={}
    for engine,folder,n in [('fullwave',A/'declared/basis',36),('beamprop',X/'decks/beamprop',3)]:
        names[engine]=[p.name for p in folder.iterdir() if re.fullmatch(r'(?:mode_..\.m\d\d|basis\d\.dat)',p.name)]
        assert len(names[engine])==n
        modes_verified[engine]=uid({k:sha(folder/k) for k in names[engine]})
    def digest(f):
        st=f.stat();ident=(st.st_dev,st.st_ino,st.st_mtime_ns,st.st_size)
        if not st.st_ino:return sha(f)
        if ident not in cache:cache[ident]=sha(f)
        return cache[ident]
    seen={};out=[]
    for k,v in orig.items():
        u=old[k];engine=v['engine'];aux=v['auxiliary_set_sha256'];src=X/v['relative_ind'];raw=src.read_bytes()
        assert sha(raw)==u['design_sha']==v['sha256'] and aux==modes_verified[engine]
        assert u['physical_key']==v['physical_input_key']
        source=k[0];mode='direct';match='source_scope_only';note=''
        post=''
        if k in bp:
            q=bp[k];assert q['source_task']==u['task'] and q['source_sha256']==sha(raw)
            body=bp_body(raw);hdr=b'';target=q['task'];actual=q['group_input'];exact=q['sha256']
            mode='P4_global_file';note=q['input_role_note']
        else:
            if k in fw:
                q=fw[k];assert q['old_task']==u['task']
                mode='P3P4_global_local';note=q['why']
            elif aliases.get(u['physical_key']):
                assert k[1].endswith('_mesh_auto') and u['action']=='historical_raw_retained'
                q=aliases[u['physical_key']][0]
                assert len(set(x['task']for x in aliases[u['physical_key']]))==1
                mode='mesh_auto_exact_alias';note='Same original deck, source and auxiliary input set as the baseline. Count once.'
            else:
                assert k[1]==CASE and u['action']=='historical_raw_retained'
                q=fw[source,'a60_g0.24_time_2',k[2]]
                replacement=raw.replace(b'fdtd_stop_time = 225.0\n',b'fdtd_stop_time = 300.0\n')
                assert sha(replacement)==q['original_sha'] and replacement!=raw
                mode='time225_trace_only';match='duration_300_tmn_prefix_only';post=TRUNCATE
                note='Check the 150 um prefix against the direct GL run before accepting the 225 um scalar time series. No DFT field, phasor, or absolute power can be obtained by this reuse.'
            if mode!='time225_trace_only':assert q['old_key']==u['physical_key'] and q['original_sha']==sha(raw)
            hdr=HEADER;body=full_body(replacement if mode=='time225_trace_only' else raw)
            target=q['task'];actual=q['physical_key'];exact=q['gl_design_sha']
        assert physical(engine,body,aux)==actual,(k,actual)
        st,spec=current[target];folder=ROOT/spec['cwd'];active_ind=folder/'design.ind';binary=hdr+body
        assert active_ind.read_bytes()==binary and sha(binary)==exact
        assert spec['physical_input_key']==actual and not any(x.startswith('launch_')for x in spec['cmd'])
        if engine=='beamprop':assert any(x=='monitor_step_size=1'for x in spec['cmd'])
        if target not in seen:
            linked=all((folder/n).is_file() for n in names[engine])
            if not linked:assert st=='OVERSIZE_NOT_QUEUED',(target,st)
            ref=folder if linked else A/'declared/basis'
            assert uid({n:digest(ref/n) for n in names[engine]})==aux
            seen[target]=ref
        ref=seen[target]
        out.append(dict(source=source,case_id=k[1],role=k[2],logical_job=v.get('job_id',''),engine=engine,angle_deg=v['angle_deg'],
            grid_um=v['dx_um'],original_ledger_action=u['action'],original_task=u['task'],original_physical_key=u['physical_key'],
            original_deck=src.relative_to(ROOT).as_posix(),original_sha256=sha(raw),original_pin=v['pinned_sha256'],
            revised_via=mode,comparison=match,active_task=target,state=st,active_physical_key=actual,
            active_deck=active_ind.relative_to(ROOT).as_posix(),active_deck_sha256=exact,source_diff_verified=True,
            auxiliary_manifest_sha256=aux,auxiliary_files=len(names[engine]),mode_directory=ref.relative_to(ROOT).as_posix(),
            linked_at_solver=ref==folder,post_id=post,post_state=current.get(post,('NOT_REGISTERED',))[0] if post else '',
            source_row='/'.join(key(q)),reconciliation=note))
    cwrite('source/angle_revision_818.csv',out)
    grouped=defaultdict(list);p4={}
    for v in out:
        if v['source']=='P3':grouped[v['case_id']].append(v)
        else:p4[v['logical_job']]=v
    def trace(sub):
        return dict(mapped_role_count=len(sub),source_modes=sorted({r['revised_via']for r in sub}),
            revised_task_ids=[r['active_task']for r in sub],revised_states=[r['state']for r in sub],
            revised_paths=[r['active_deck']for r in sub],auxiliary_ready=all(r['linked_at_solver']for r in sub) if sub else None)
    plans=[]
    for r in rows(X/'P3_pending_342.csv'):
        sub=grouped[r['case_id']]
        assert len(sub)==int(r['decks'])
        plans.append(dict(source='P3',legacy_id=r['case_id'],kind=r['group'],original_state=r['old_reason'],
            original_gate=r['required_check'],old_dependencies=r['dependencies'],if_no_deck='' if sub else r['disposition_for_2026'],**trace(sub)))
    for r in rows(X/'P4_jobs_410.csv'):
        sub=[p4[r['job_id']]] if r['job_id'] in p4 else []
        assert bool(sub)==r['kind'].startswith('native_')
        plans.append(dict(source='P4',legacy_id=r['job_id'],kind=r['kind'],original_state=r['dispatch_state'],
            original_gate=r['acceptance'],old_dependencies=r['depends_on'],if_no_deck='' if sub else r['purpose'],**trace(sub)))
    assert len(plans)==752
    cwrite('source/angle_plans_752.csv',plans)
    distinct={r['active_task']:r for r in out}
    summary=dict(utc=utc(),verified=manifest,role_count=len(out),role_actions=Counter(r['revised_via']for r in out),
        by_source=Counter(r['source']for r in out),physical_inputs=len(distinct),corrected_qualified_as_science=False,
        by_method=Counter(r['engine']for r in distinct.values()),status_at_snapshot=Counter(r['state']for r in distinct.values()),
        target_root_counts=Counter(r['active_deck'].split('/')[1]for r in distinct.values()),
        launch_revision_roles=len(fw),source_only_or_exact_alias=sum(r['comparison']=='source_scope_only'for r in out),
        plan_count=Counter(r['source']for r in plans),plan_with_native_roles=Counter(r['source']for r in plans if r['mapped_role_count']),
        deferred_auxiliaries=sum(not r['linked_at_solver']for r in distinct.values()),
        note='Original IDs can point to revised specs. Distinguish source and physical identity by digest. 225 um cut checks time-domain monitors only. No scientific gate follows from an input match.')
    jwrite('source/ANGLE_REVISION.json',summary)
    print({k:v for k,v in summary.items()if k not in ('verified','note')})
if __name__=='__main__':main()
