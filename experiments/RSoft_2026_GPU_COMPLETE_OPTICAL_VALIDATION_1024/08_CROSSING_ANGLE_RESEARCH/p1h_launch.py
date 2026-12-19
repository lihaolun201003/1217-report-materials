"""Only change launch scope for 7 matched forward angle sets. Never submit optics directly."""
from p1h_plan import *
from p1h_measure import output,save,commit
ANGLES_L=(5.,7.5,10.,15.,20.,30.,40.)
def controls():
    src=cread(X/'p1h_all_input_references.csv')
    jobs=[];plan=[];index=[]
    fields0=X/'decks/beamprop'
    aux,count=fields(fields0);assert count==3
    local=b'launch_field 1\n\tlaunch_pathway = 1\n\tlaunch_type = LAUNCH_FILE\n\tlaunch_file = basis0.dat\nend launch_field\n'
    for angle in ANGLES_L:
        for h in (.25,.125):
            original=f'P2_a{angle:g}_g{h:g}_z0.35'
            rows0={r['role']:r for r in src if r['family']=='P2'and r['case_id']==original}
            assert set(rows0)=={'pair','control'}
            for mode,scope in ([(0,'global'),(1,'local'),(1,'global')]if angle==7.5 and h==.25 else [(0,'global')]):
                cid=original+'_'+scope+'_mode'+str(mode)
                q=dict(case_id=cid,family='P2_launch',engine='beamprop',scope=scope,requested_mode=mode,grid_um=h,angle_deg=angle,
                   original_case=original,original_pair=rows0['pair']['task'],original_control=rows0['control']['task'])
                for role in ('control','pair'):
                    ref=rows0[role];assert aux==ref['auxiliary_set_sha256']
                    raw=(X/ref['relative_ind']).read_bytes();assert raw.count(local)==1 and sha(raw)==ref['sha256']
                    if scope=='global':
                        directive=f'launch_pathway = 1\nlaunch_type = LAUNCH_FILE\nlaunch_file = basis{mode}.dat\n'.encode()
                        new=directive+raw.replace(local,b'')
                    else:
                        directive=local.replace(b'basis0.dat',f'basis{mode}.dat'.encode())
                        new=raw.replace(local,directive)
                    assert new.replace(directive,b'')==raw.replace(local,b'')
                    k=group('beamprop',sha(new),aux,4.);task='p1h_l_'+k[:15]
                    dest=X/'p1h'/task
                    put(f'p1h/{task}/design.ind',new,True)
                    for f in fields0.glob('basis*.dat'):
                        t=dest/f.name
                        if not t.exists():
                            try:os.link(f,t)
                            except OSError:shutil.copyfile(f,t)
                    assert fields(dest)==(aux,3)
                    r=dict(ref);r.update(case_id=cid,family='P2_launch',scope=scope,requested_mode=mode,grid_um=h,angle_deg=angle,
                      task=task,source_task=ref['task'],source_case_id=original,source_sha256=ref['sha256'],sha256=sha(new),group_input=k,
                      intended_design_sha256=sha(new),relative_ind=f'p1h/{task}/design.ind',alias=False,
                      raw_dir='',legacy_monitor_sha='',source_roles='',input_role_note='single-variable launch test')
                    put(f'p1h/{task}/meta.json',json.dumps(r,indent=2,ensure_ascii=False)+'\n',True)
                    priority=16.95 if angle==7.5 and h==.25 else 24.7
                    job=dict(id=task,lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1','monitor_step_size=4'],
                       cwd=dest.relative_to(ROOT).as_posix(),expects=['log.txt','out.mon','out.fld'],priority=priority+len(jobs)*.0001,threads=1,native_threads=1,
                       profile='home',ram=int(r['ram_mib']),vram=0,timeout=4800,deps=[],physical_input_key=k,precision_requested='default',
                       group='p1h_bp',limit=2)
                    jobs.append(job);q[role]=task
                    index.append(dict(id=task,engine='beamprop',family='P2_launch',case_id=cid,role=role,input_group=k,original_design_sha256=ref['sha256'],
                     design_2026_sha256=sha(new),auxiliary_set_sha256=aux,n_mode_files=3,monitor_step_size=4,cwd=job['cwd'],priority=job['priority'],ram_mib=job['ram']))
                    plan.append(r)
                if role=='pair':yield q,plan,index,jobs
def main():
    combined=[]
    for q,plan,index,jobs in controls():combined.append(q)
    assert len(combined)==16 and len(set(j['id']for j in jobs))==len(jobs)==32
    assert not set(j['id']for j in jobs).intersection(r['id']for r in rows(X/'p1h_all_native.csv'))
    output(X/'p1h_launch_refs.csv',plan);output(X/'p1h_launch_native.csv',index);output(X/'p1h_launch_pairs.csv',combined)
    save(X/'P1H_LAUNCH_PLAN.json',dict(angles=ANGLES_L,h_um=[.25,.125],step_um=.35,monitor_step_um=4,settings_count=16,additional_native=32,
         principle='Keep every byte outside the single launch block fixed, including receiver coordinates and mode files. Switch the scope of excitation. At 7.5 degrees and 0.25 um request an odd file independently in each scope. The local fundamental controls were already scheduled.'))
    if '--register'in sys.argv:
        f=A/'p1h_launch.queue.jsonl';data=''.join(json.dumps(j,ensure_ascii=False,separators=(',',':'))+'\n'for j in jobs).encode('utf-8')
        if f.exists():assert f.read_bytes()==data
        else:commit(f,data)
    print(len(jobs),len(combined),max(t['ram']for t in jobs))
if __name__=='__main__':main()
