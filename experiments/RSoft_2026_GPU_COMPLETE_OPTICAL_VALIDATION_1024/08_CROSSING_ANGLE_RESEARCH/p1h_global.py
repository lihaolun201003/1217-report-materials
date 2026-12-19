"""After a failed local odd-launch test, pair every corresponding global-mode source.
Preserve all prior controls. Reuse all already submitted global tests byte-for-byte.
"""
from p1h_plan import *
from p1h_measure import output,save,commit
def extend():
    refs=cread(X/'p1h_all_input_references.csv')
    earlier={r['group_input']:r for r in rows(X/'p1h_launch_refs.csv')if r['scope']=='global'and r['requested_mode']=='0'}
    prior={(r['case_id'],r['role']):r for r in rows(A/'migration_ledger.csv')if r['engine']=='beamprop'}
    queues={v['id']:v for x in A.glob('*.queue.jsonl')for v in map(json.loads,x.read_text(encoding='utf-8-sig').splitlines())}
    assert len(earlier)==28 and len(prior)==18
    for p in rows(X/'P4_roles.csv'):
        if p['engine']!='beamprop':continue
        v=prior[p['case_id'],p['role']];task=v['task']
        assert task.startswith('angb_')and queues[task]['physical_input_key']==p['physical_input_key']
        assert 'monitor_step_size=1'in queues[task]['cmd']
        refs.append(dict(p,family='P4',task=task,scope=p['condition_scope'],monitor_step_size=1,grid_um=p['dx_um']))
    own=[];producers={};pairs={};table_idx={};borrowed={};jobs=[]
    lib=X/'decks/beamprop';a,count=fields(lib);assert count==3
    base=b'launch_field 1\n\tlaunch_pathway = 1\n\tlaunch_type = LAUNCH_FILE\n\tlaunch_file = basis0.dat\nend launch_field\n'
    declaration=b'launch_pathway = 1\nlaunch_type = LAUNCH_FILE\nlaunch_file = basis0.dat\n'
    for ref in refs:
        if ref['engine']!='beamprop':continue
        old=ref['task'];role=ref['role'];fam=ref['family'];cid=ref['case_id']
        previous=queues[old];prior_dir=ROOT/previous['cwd'];raw=(prior_dir/'design.ind').read_bytes()
        assert raw.count(base)==1 and sha(raw)==ref['sha256']and a==ref['auxiliary_set_sha256']
        step=float(ref['monitor_step_size'])
        assert step==(1 if fam=='P4'else 4)
        new=declaration+raw.replace(base,b'');key=group('beamprop',sha(new),a,step)
        task=producers.get(key) or (earlier[key]['task']if key in earlier else ('p1h_w_'if fam=='P4'else'p1h_g_')+key[:15])
        patch=dict(id=old,engine='beamprop',family=fam,case_id=cid,role=role,design_2026_sha256=sha(raw),auxiliary_set_sha256=a,n_mode_files=3,
                      monitor_step_size=step,cwd=previous['cwd'],original_design_sha256=sha(raw))
        borrowed.setdefault(old,patch)
        pack=pairs.setdefault((fam,cid),dict(case_id=cid,family=fam,engine='beamprop',scope='global_mode0',angle_deg=ref['angle_deg'],grid_um=ref['grid_um'],
             monitor_step_size=step,launch_proof='global definition plus first sample modal checks'))
        pack[role]=task;pack['local_'+role]=old
        r=dict(ref);r.update(scope='global_mode0',task=task,source_task=old,source_case_id=cid,source_sha256=sha(raw),
           sha256=sha(new),group_input=key,intended_design_sha256=sha(new),relative_ind=f'p1h/{task}/design.ind',alias=key in producers or key in earlier,
           raw_dir='',legacy_monitor_sha='',input_role_note='Global fundamental correction. Identical geometry, normal-width and monitor sampling.')
        own.append(r)
        if key in producers:continue
        producers[key]=task
        if key in earlier:
            job=queues[task]
            assert (ROOT/job['cwd']/'design.ind').read_bytes()==new
            assert step==4 and 'monitor_step_size=4'in job['cmd']
        else:
            folder=X/'p1h'/task;put(f'p1h/{task}/design.ind',new,True)
            for p in lib.glob('basis*.dat'):
                t=folder/p.name
                if not t.exists():
                    try:os.link(p,t)
                    except OSError:shutil.copyfile(p,t)
            assert fields(folder)==(a,count)
            put(f'p1h/{task}/meta.json',json.dumps(r,indent=2,ensure_ascii=False)+'\n',True)
            priority=19.35 if fam=='P4'else 23.2 if fam=='H'else 35.1 if float(r['grid_um'])>=.125 else 38.4
            job=dict(id=task,lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1',f'monitor_step_size={step:g}'],
                 cwd=folder.relative_to(ROOT).as_posix(),expects=['log.txt','out.mon','out.fld'],priority=priority+len(jobs)*.0001,threads=1,native_threads=1,
                 profile='home',ram=int(r['ram_mib']),vram=0,timeout=5400,deps=[],physical_input_key=key,precision_requested='default',group='p1h_bp',limit=2)
            assert job['ram']<=5550
            jobs.append(job)
        table_idx[task]=dict(id=task,engine='beamprop',family=fam,case_id=cid,role=role,input_group=key,original_design_sha256=sha(raw),
                  design_2026_sha256=sha(new),auxiliary_set_sha256=a,n_mode_files=3,monitor_step_size=step,
                  cwd=job['cwd'],priority=job['priority'],ram_mib=job['ram'])
    assert len(jobs)==114 and len(producers)==142 and len(pairs)==73 and len(own)==146
    assert len(set(r['task']for r in own if r['family']=='P4'))==18
    output(X/'p1h_global_refs.csv',own)
    output(X/'p1h_global_native.csv',table_idx.values())
    output(X/'p1h_global_pairs.csv',pairs.values())
    output(X/'p1h_global_original_native.csv',borrowed.values())
    save(X/'P1H_GLOBAL_PLAN.json',dict(updated=utc(),additional=114,existing_global_reused=28,total_distinct=142,
            logical_pairs=Counter(t['family']for t in pairs.values()),actual_pairs=71,reason='Local basis1.dat requested at 7.5 degrees returned a fundamental source in the old block style. The global option isolated odd X. Keep the old cases solely for comparisons.'))
    if '--register'in sys.argv:
        f=A/'p1h_global.queue.jsonl';data=''.join(json.dumps(j,separators=(',',':'))+'\n'for j in jobs).encode()
        if f.exists():assert f.read_bytes()==data
        else:commit(f,data)
    print(len(jobs),Counter(j['id'][:6]for j in jobs),max(j['ram']for j in jobs))
if __name__=='__main__':extend()
