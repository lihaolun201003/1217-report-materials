"""Promote unstarted P1/H FullWAVE inputs to fully declared WGMODE.
Original source bytes, registration manifests and mapping tables stay available.
The authoritative input is the physical hash with the applied monitor overrides.
"""
from p1h_measure import *
import sqlite3
from angle_revision import HEADER,physical
Y=X/'p1h_declared';FREEZE=Y/'frozen'
RAW=['p1h.queue.jsonl','p1h_integer.queue.jsonl']
TABLES=['p1h_all_native.csv','p1h_all_input_references.csv','p1h_all_pairs.csv']
def once(path,body):
    if isinstance(body,str):body=body.encode()
    if not path.exists():commit(path,body)
    assert path.read_bytes()==body,path
def load_jobs(db):
    return {k:(st,p,json.loads(s))for k,st,p,s in db.execute("select id,state,priority,spec from jobs where id glob 'p1h_*' or id glob 'ang*' or id glob 'fw_*'")}
def revise(raw):
    li=[s.strip()for s in raw.splitlines()if re.match(rb'^\s*launch_\w+\s*=',s)]
    assert li[-3:-1]==[b'launch_pathway = 1',b'launch_type = LAUNCH_WGMODE'] and li[-1].startswith(b'launch_position_z = ')
    assert li[:-3] in ([],li[-2:])
    insert=li[-3:]if len(li)==3 else li[-3:-2]
    out=b'\n'.join(insert)+b'\n'+raw
    gl=[s.strip()for s in out.split(b'launch_field 1')[0].splitlines()if re.match(rb'^\s*launch_\w+\s*=',s)]
    assert gl==li[-3:]
    return out,'add_pathway_only'if len(insert)==1 else 'add_type_position_pathway'
def same(folder,source):
    for p in source.glob('mode_*.m??'):
        dest=folder/p.name
        if not dest.exists():
            try:os.link(p,dest)
            except OSError as exc:
                if getattr(exc,'winerror',None)!=1142:raise
                # Windows limits NTFS hard links per inode. Start a verified new copy.
                seed=Y/'basis'/sha(p)/p.name
                if not seed.exists():once(seed,p.read_bytes())
                os.link(seed,dest)
        assert dest.samefile(p) or sha(dest)==sha(p)
known={}
def field_group(folder):
    def identify(f):
        st=f.stat();k=(st.st_dev,st.st_ino,st.st_mtime_ns,st.st_size)
        if not st.st_ino:return sha(f)
        if k not in known:known[k]=sha(f)
        return known[k]
    z={p.name:identify(p)for p in folder.glob('mode_*.m??')}
    return uid(z),len(z)
def migration(commit_now=False):
    Y.mkdir(exist_ok=True);FREEZE.mkdir(exist_ok=True)
    for f in RAW:once(FREEZE/(f+'.before'),(A/f).read_bytes())
    originals={f:sha(X/f) for f in TABLES}
    before={f:[json.loads(x)for x in (FREEZE/(f+'.before')).read_text(encoding='utf-8-sig').splitlines()if x]for f in RAW}
    orig={j['id']:j for group in before.values() for j in group}
    assert len(orig)==363
    revisions=cread(A/'launch_revision.csv')
    gl={r['physical_key']:r for r in revisions}
    db=sqlite3.connect(ROOT/'17_AUTOMATION/jobs.sqlite',timeout=35)
    current=load_jobs(db)
    native=cread(X/TABLES[0]);references=cread(X/TABLES[1]);pairs=cread(X/TABLES[2])
    role={(v['family'],v['case_id'],v['role']):v for v in references}
    patched={};registry={};reasons=Counter();out=[]
    for v in native:
        old=v['id'];r=role[v['family'],v['case_id'],v['role']]
        if v['engine']=='beamprop':
            assert current[old][2]['cwd']==v['cwd']
            registry[old]=dict(task=old,cwd=v['cwd'],design_2026_sha256=v['design_2026_sha256'],group_input=v['input_group'],
                  launch_scope='local_only',change='separate_global_BPM_experiment')
            continue
        raw=(X/r['relative_ind']).read_bytes();modified,change=revise(raw)
        assert sha(raw)==v['original_design_sha256']==r['sha256'] and sha(HEADER+raw)==v['design_2026_sha256']
        binary=HEADER+modified
        aux=v['auxiliary_set_sha256'];physical_id=physical('fullwave',modified,aux)
        if old.startswith('p1h_f_'):
            state,p,j=current[old]
            assert state=='NOT_STARTED' and j['cwd']==v['cwd'] and j['physical_input_key']==v['input_group']
            assert not (ROOT/j['cwd']/'task.json').exists()
            assert physical_id not in gl
            target=old;folder=Y/target;old_folder=ROOT/v['cwd']
            assert (old_folder/'design.ind').read_bytes()==HEADER+raw
            once(folder/'design.ind',binary);same(folder,old_folder)
            meta=jread(old_folder/'meta.json')
            meta.update(source_registration=old,prior_registered_directory=v['cwd'],prior_registered_sha256=v['design_2026_sha256'],
                prior_input_group=v['input_group'],intended_design_sha256=sha(binary),group_input=physical_id,
                changed_controls=change,launch_scope='global_and_local',position_validation='Observe incidence and monitor times. Source shift witness at 60 degrees only.')
            once(folder/'meta.json',json.dumps(meta,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
            patched[old]=dict(j,cwd=folder.relative_to(ROOT).as_posix(),physical_input_key=physical_id,source_plan_key=j['physical_input_key'],
                         launch_scope='global_and_local',priority=p)
        else:
            q=gl[physical_id];target=q['task'];st,p,j=current[target];folder=ROOT/j['cwd']
            assert j['physical_input_key']==physical_id and q['original_sha']==sha(raw)
            change='borrow_declared_'+target.split('_')[0]
        assert (folder/'design.ind').read_bytes()==binary
        assert field_group(folder)==(aux,int(v['n_mode_files']))
        registry[old]=dict(task=target,cwd=folder.relative_to(ROOT).as_posix(),design_2026_sha256=sha(binary),
                      group_input=physical_id,launch_scope='global_and_local',change=change)
        reasons[change]+=1
        out.append(dict(old_task=old,family=v['family'],case_id=v['case_id'],role=v['role'],old_cwd=v['cwd'],
                  old_original_sha256=sha(raw),old_registered_sha256=v['design_2026_sha256'],old_input_group=v['input_group'],
                  **registry[old],auxiliary_set_sha256=aux,n_mode_files=v['n_mode_files']))
    assert len(out)==287 and len(patched)==239 and len(set(r['group_input']for r in out))==287
    assert len(set(q['task']for q in registry.values()))==len(registry)==411
    for v in native:
        old=v['id'];q=registry[old]
        v.update(old_task=old,id=q['task'],input_group=q['group_input'],design_2026_sha256=q['design_2026_sha256'],
                 cwd=q['cwd'],launch_scope=q['launch_scope'],source_intervention=q['change'])
    for r in references:
        old=r['task'];q=registry[old]
        assert r['sha256']==sha(X/r['relative_ind'])
        r.update(old_task=old,task=q['task'],group_input=q['group_input'],intended_design_sha256=q['design_2026_sha256'],
              launch_scope=q['launch_scope'],current_design=q['cwd']+'/design.ind',source_intervention=q['change'])
    for r in pairs:
        for label in ('control','pair'):
            old=r[label];q=registry[old];r['original_'+label]=old;r[label]=q['task']
            assert role[r['family'],r['case_id'],label]['task']==r[label]
            assert q['launch_scope']==('global_and_local'if r['engine']=='fullwave'else'local_only')
        r['launch_scope']=q['launch_scope']
    output(Y/'registration_287.csv',out)
    for name,data in zip(TABLES,(native,references,pairs)):output(Y/name,data)
    print('verified',len(out),'roles',len(references),'patches',len(patched),reasons,flush=True)
    if not commit_now:
        db.close();return
    # All filesystem work precedes the lock. Recheck scheduler state and spec under the lock.
    db.execute('begin immediate')
    try:
        live=load_jobs(db)
        for k,j in patched.items():
            assert live[k][0]=='NOT_STARTED' and live[k]==current[k],k
            op=db.execute("update jobs set spec=? where id=? and state='NOT_STARTED'",(json.dumps(j),k))
            assert op.rowcount==1,k
        db.commit()
    except BaseException:
        db.rollback();raise
    updated=load_jobs(db);db.close()
    for k,j in patched.items():assert updated[k][2]==j
    for f,z in before.items():
        commit(A/f,''.join(json.dumps(patched.get(v['id'],v),separators=(',',':'))+'\n'for v in z))
    info=dict(utc=utc(),unstarted_revised=len(patched),reference_count=len(references),
        planned_logical_pairs=len(pairs),base_references=originals,commit_script_sha=sha(Path(__file__)),
        prior_manifests={k:sha(FREEZE/(k+'.before'))for k in RAW},updated_manifests={k:sha(A/k)for k in RAW},
        active_tables={k:sha(Y/k)for k in TABLES},revisions=reasons,external_references=len(out)-len(patched),
        source_witness='08_CROSSING_ANGLE_RESEARCH/p1h_launch_z_effect.csv',mapping_sha=sha(Y/'registration_287.csv'))
    save(Y/'commit.json',info)
def verify():
    meta=jread(Y/'commit.json')
    for k,v in meta['base_references'].items():assert sha(X/k)==v
    for k,v in meta['active_tables'].items():assert sha(Y/k)==v
    for k,v in meta['prior_manifests'].items():assert sha(FREEZE/(k+'.before'))==v
    for k,v in meta['updated_manifests'].items():assert sha(A/k)==v
    db=sqlite3.connect('file:'+(ROOT/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    current=load_jobs(db);db.close()
    specs={r['id']:r for k in RAW for r in (json.loads(x)for x in (A/k).read_text().splitlines())}
    active=cread(Y/'registration_287.csv');states=Counter()
    for r in active:
        task=r['task'];state,_,j=current[task];states[state]+=1
        assert j['cwd']==r['cwd'] and j['physical_input_key']==r['group_input']
        if task.startswith('p1h_f_'):
            assert j['cmd']==specs[task]['cmd'] and j['physical_input_key']==specs[task]['physical_input_key']
            assert j['cwd']==specs[task]['cwd']
        folder=ROOT/j['cwd'];source=ROOT/r['old_cwd']/'design.ind'
        assert sha(source)==r['old_registered_sha256']
        original=source.read_bytes()
        assert original.startswith(HEADER)
        expected=HEADER+revise(original.removeprefix(HEADER))[0]
        assert (folder/'design.ind').read_bytes()==expected and sha(expected)==r['design_2026_sha256']
        assert field_group(folder)==(r['auxiliary_set_sha256'],int(r['n_mode_files']))
        if state=='COMPLETED':
            receipt=jread(folder/'task.json')
            assert receipt['inputs']['design.ind']==sha(expected)
    status=dict(utc=utc(),inputs_verified=len(active),stages=states,physical_decks=len(set(v['group_input']for v in active)),
               registered_paths_match=True,commit_sha=sha(Y/'commit.json'))
    save(Y/'verified.json',status);print(status)
if __name__=='__main__':
    if '--verify'in sys.argv or (Y/'commit.json').exists():verify()
    else:
        migration('--commit'in sys.argv)
        if '--commit'in sys.argv:verify()
