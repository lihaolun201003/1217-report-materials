"""Recover each inert RSoft 2020.03 Phase 3 pause/checkpoint command into decks.
Only isolated text generators from archived SHA-verified scripts are loaded.
No solver function, launcher, seat code or process operation is called.
"""
from audit_common import *
from types import SimpleNamespace
import argparse,shlex,ast
T=PHASES[3];OUT=D/'legacy_phase3'
def allowed_sources():
    names={'run_rsoft','crossing','crossing_runs','convergence_runs','phase3_runs'}
    want={f'scripts/{k}.py' for k in names}
    hashes={r['relative_path']:r['observed_sha256']for r in rows(D/'readback/P1-4.csv.gz')if r['source_id']=='3'and r['relative_path']in want}
    assert set(hashes)==want
    for p,h in hashes.items():assert sha(T/p)==h
    return hashes
def generator():
    hashes=allowed_sources()
    g=dict(math=math,re=re,ROOT=T,hashlib=hashlib)
    bodies={};trees={}
    for label in ['run_rsoft','crossing','crossing_runs','convergence_runs','phase3_runs']:
        p=T/'scripts'/(label+'.py');s=p.read_text(encoding='utf8')
        group=ast.parse(s);trees[label]=group
        for n in group.body:
            if isinstance(n,ast.FunctionDef):bodies[label,n.name]=ast.get_source_segment(s,n)
    selected={ 'run_rsoft':('base','segment','render','arc','bpm_design'),
              'crossing':('fdtd_cross',),'crossing_runs':('fdtd_design',),'convergence_runs':('symbols',)}
    fields=('WAVELENGTH','CORE','NCLAD','DELTA','RADIUS','ALPHA_DB_CM','IMAG_INDEX')
    for n in trees['run_rsoft'].body:
        if isinstance(n,ast.Assign)and len(n.targets)==1 and getattr(n.targets[0],'id','')in fields:
            exec(compile(ast.Module([n],[]),'<archived physical constants>','exec'),g)
    assert all(k in g for k in fields)
    for label,names in selected.items():
        for n in names:
            src=bodies[label,n]
            assert not re.search(r'\b(?:exec|eval|open|import|write_bytes|subprocess|remove|unlink|read_bytes|run)\b',src)
            exec(compile(src,f'<{label}.{n}>','exec'),g)
    # The call collector terminates each generator immediately after deck creation.
    g['rs']=SimpleNamespace(RADIUS=g['RADIUS'],bpm_design=g['bpm_design'],HEIGHTS=())
    func=bodies['convergence_runs','sb_case'].split('        result=rs.run(',1)[0]
    assert 'rs.run('not in func
    exec(func+'        collect(tag+("_bend" if bend else "_straight"),design,data,None)\n',g)
    func=bodies['phase3_runs','fullwave'].split('        with seat(',1)[0]
    assert 'seat('not in func and '.run('not in func
    exec(func+'        collect(name,design,data,cells)\n',g)
    def parser(label):
        opts=argparse.ArgumentParser()
        x=bodies[label,'main']
        text=x[x.index('    p.add_argument'):x.index('    a=p.parse_args()')]
        for line in text.strip().splitlines():
            assert line.strip().startswith('p.add_argument(')
            exec(line.strip(),dict(p=opts,rs=g['rs']))
        return opts
    opts={k:parser(k)for k in ('phase3_runs','convergence_runs')}
    return hashes,g,opts
def original_inputs():
    hashes,g,opts=generator()
    j=jread(T/'logs/pause_checkpoint.json')
    pending={r['command']:r['state'] for r in j['pending_batches']}
    commands=j['pending_and_interrupted_batch_replay_commands']
    assert all(c in {r['command'] for r in commands}for c in pending)
    data={f'basis{i}.dat':(T/f'00_baseline_audit/reference_fields/basis{i}.dat').read_bytes()for i in range(3)}
    roles={};decks={};batches=[];expanded=[]
    for i,x in enumerate(commands,1):
        c=x['command'];argv=shlex.split(c);key=Path(argv[1]).stem
        opt=opts[key].parse_args(argv[2:]);engine='beamprop'if key=='convergence_runs'else'fullwave'
        seen=[]
        def collect(name,design,aux,cells):
            h=sha(design);modes={k:sha(b)for k,b in (aux or{}).items()}
            if name in roles:assert roles[name]['design_sha256']==h and roles[name]['auxiliary_hashes']==modes
            grid=float(re.search(r'_g([0-9.]+)_',name)[1])
            case,role=name.rsplit('_',1)
            row=roles.setdefault(name,dict(name=name,case=case,role=role,engine=engine,grid_um=grid,options=vars(opt),design_sha256=h,
                             auxiliary_hashes=modes,original_cells_estimated=cells,batches=[],pending_batches=[]))
            row['batches'].append(i)
            if c in pending:row['pending_batches'].append(i)
            seen.append(name);decks[name]=(design,aux)
            expanded.append(dict(batch=i,name=name,role=role,engine=engine,sha256=h,listed_pending=c in pending))
        g['collect']=collect
        if engine=='beamprop':
            for height in opt.heights:
                for grid in opt.grid:g['sb_case'](None,data,height,grid,opt.step,opt.pad,opt.offset,opt.boundary,opt.timeout)
        else:
            assert opt.kind=='fw'
            for a in opt.angles:
                for grid in opt.grid:
                    g['fullwave'](None,a,grid,opt.pad,opt.ypad,opt.pml,opt.stop,opt.ports,opt.half,opt.modal,opt.mpi,opt.only,opt.shift,opt.dt,xpad=opt.xpad,ortho=opt.ortho,retries=opt.retries,pilot_slot=opt.pilot_slot)
        batches.append(dict(batch=i,engine=engine,command=c,profile=pending.get(c,'OTHER_REPLAY_COMMAND'),was_dispatching=x['was_dispatching'],pids_at_pause=x['pids'],roles=seen))
    return hashes,j,batches,roles,expanded,decks
def audit():
    hashes,j,batches,roles,expanded,decks=original_inputs()
    logs=cread(T/'logs/execution_index.csv');resume=cread(T/'logs/resumed_attempts.csv')
    completed=cread(T/'logs/completed_at_pause.csv')
    at_pause={r['execution_record']for r in completed};later={r['record']for r in resume}
    assert len(completed)==511 and len(logs)==578 and len(resume)==52 and not at_pause&later
    indices={r['record']:r for r in logs};paused={r['record'] for r in j['interrupted_attempts']}
    actual=defaultdict(list)
    for rec,r in indices.items():actual[Path(rec).parts[1]].append(r)
    decks2026=defaultdict(set)
    for q in rows(D/'source/current_source_declarations.csv'):decks2026[q['input_sha256']].add(q['id'])
    direct=[]
    for k,r in roles.items():
        history=[];headers=[];witness=[]
        for entry in actual[k]:
            p=T/entry['record'];data=jread(p);folder=p.parent;ind=folder/'design.ind'
            state='INTERRUPTED'if entry['record']in paused else 'SUCCESS_AT_PAUSE'if entry['record']in at_pause else 'RESUMED_SUCCESS'if entry['record']in later and asbool(entry['success'])else 'FAILED'
            phash=data['parameters']['input_sha256'];actual_hash=sha(ind)
            bind=actual_hash==phash==r['design_sha256'];aux=data['parameters']['auxiliary_sha256']==r['auxiliary_hashes']
            monitor=folder/('out.mon'if r['engine']=='beamprop'else'out.tmn')
            valid=state in ('SUCCESS_AT_PAUSE','RESUMED_SUCCESS')and bind and aux and monitor.is_file()
            check=dict(name=k,record=entry['record'],state=state,design_hash=actual_hash,design_identical=bind,auxiliary_identical=aux,
                         has_monitor=monitor.is_file(),monitor_hash=sha(monitor)if monitor.is_file()else None,successful_exact_request=valid)
            direct.append(check);history.append(state);headers.append(bind)
            if valid:witness.append(entry['record'])
        if 'RESUMED_SUCCESS'in history and witness:status='COMPLETED_AFTER_PAUSE'
        elif witness:status='COMPLETED_BEFORE_PAUSE'
        elif 'INTERRUPTED'in history:status='INTERRUPTED_NO_EXACT_RECOVERY'
        elif actual[k]:status='REVIEW_HISTORICAL_INPUT'
        else:status='NO_EXACT_EXECUTION'
        r.update(status=status,history=history,exact_verified_receipts=witness,reconstructed_matches_all_attempts=all(headers)if headers else None,
          registered_2026_exact_designs=sorted(decks2026[r['design_sha256']]))
        if not witness:
            folder=OUT/'decks'/k;folder.mkdir(exist_ok=True,parents=True)
            target=folder/'design.ind';target.write_bytes(decks[k][0])
            assert sha(target)==r['design_sha256']
            r['reconstructed_deck']=target.relative_to(D).as_posix()
            aux_dir='reference_fields'if r['engine']=='beamprop'or not r['options'].get('ortho')else'orthogonal_reference_fields'
            r['source_auxiliary_root']=str(T/'00_baseline_audit'/aux_dir)
    for b in batches:
        b['available']=[k for k in b['roles']if roles[k]['exact_verified_receipts']]
        b['missing']=[k for k in b['roles']if not roles[k]['exact_verified_receipts']]
    cwrite('legacy_phase3/paused_batch_list.csv',batches)
    cwrite('legacy_phase3/expanded_batch_roles.csv',expanded)
    cwrite('legacy_phase3/unique_roles.csv',roles.values())
    cwrite('legacy_phase3/receipts.csv',direct)
    meta=dict(utc=utc(),archived_generators=hashes,checkpoint_sha=sha(T/'logs/pause_checkpoint.json'),
       resume_sha=sha(T/'logs/resume_checkpoint.json'),original_attempts=len(logs),original_success=len(completed),added_after_pause=len(resume),
       batches=len(batches),pending_batch_lines=len(j['pending_batches']),expanded_references=len(expanded),unique_requests=len(roles),
       reconstructed_inputs=Counter(r['engine']for r in roles.values()),actual_source_receipts=len(direct),mismatched_inputs=sum(not x['design_identical']or not x['auxiliary_identical']for x in direct),
       by_status=Counter(r['status']for r in roles.values()),missing_roles=[k for k,r in roles.items()if not r['exact_verified_receipts']],
       previously_interrupted=[t['case']for t in j['interrupted_attempts']],interrupted_without_exact_recovery=[k for k,r in roles.items()if r['status']=='INTERRUPTED_NO_EXACT_RECOVERY'])
    jwrite('legacy_phase3/PAUSE_REPLAY.json',meta)
    print({k:v for k,v in meta.items()if k not in ('archived_generators','previously_interrupted')})
if __name__=='__main__':audit()
