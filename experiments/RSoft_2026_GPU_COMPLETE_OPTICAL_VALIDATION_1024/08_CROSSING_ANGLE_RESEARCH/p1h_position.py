"""Paired launch-position test for 60 degrees, with separate shifted-straight controls."""
from p1h_plan import *
from p1h_measure import output,save,commit
def build_checks():
    refs={(r['case_id'],r['role']):r for r in rows(X/'p1h_all_input_references.csv')if r['family']=='P1'}
    main={t['id']:t for t in rows(X/'p1h_all_native.csv')}
    jobs=[];index=[];catalog=[]
    for h in (.18,.24):
        cid=f'a60_g{h:.2f}'
        for declaration,z in [('L',-14),('GL',-14),('L',-13),('GL',-13)]:
            for role in (('control','pair')if z==-14 else ('control',)):
                supplied=refs[cid,role];base=main[supplied['task']]
                src=X/supplied['relative_ind'];raw=src.read_bytes()
                assert sha(raw)==supplied['sha256']==base['original_design_sha256']
                assert raw.count(b'launch_position_z = -14.0')==1
                body=raw.replace(b'launch_position_z = -14.0',f'launch_position_z = {z:.1f}'.encode())
                if declaration=='GL':
                    body=(f'launch_pathway = 1\nlaunch_type = LAUNCH_WGMODE\nlaunch_position_z = {z:.1f}\n').encode()+body
                data=HEADER+body;aux,count=fields(src.parent)
                assert count==36 and aux==base['auxiliary_set_sha256']
                k=group('fullwave',sha(body),aux,None)
                borrowed=declaration=='L'and z==-14
                name=f'a60_g{h:.2f}_{declaration}_z{abs(z)}'
                task=base['id'] if borrowed else 'p1h_z_'+k[:15]
                row=dict(supplied);row.update(family='P1_position',case_id=name,scope=declaration,task=task,
                        group_input=k,source_case_id=cid,source_task=base['id'],declared_z=z,source_role=role,alias=borrowed,
                        source_sha256=base['original_design_sha256'],sha256=sha(body),intended_design_sha256=sha(data))
                if borrowed:
                    assert base['design_2026_sha256']==sha(data)
                    index.append(dict(base))
                else:
                    folder=X/'p1h'/task;put(f'p1h/{task}/design.ind',data,True)
                    for f in sorted(src.parent.glob('mode_*.m??')):
                        t=folder/f.name
                        if not t.exists():
                            try:os.link(f,t)
                            except OSError:shutil.copyfile(f,t)
                    assert fields(folder)==(aux,count)
                    row.update(relative_ind=f'p1h/{task}/design.ind',launch_position_request_um=z)
                    put(f'p1h/{task}/meta.json',json.dumps(row,ensure_ascii=False,indent=2)+'\n',True)
                    n=int(row['cells']);ram=max(180+math.ceil(n*75/2**20),int(row['ram_mib']));vram=max(260+math.ceil(n*91/2**20),int(row['vram_mib']))
                    assert ram<5550 and vram<7050
                    j=dict(id=task,lane='gpu',cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],
                       cwd=folder.relative_to(ROOT).as_posix(),expects=['log.txt','out.txt','out.tmn'],priority=16.1+len(jobs)*.0002,
                       threads=1,native_threads=1,profile='home',ram=ram,vram=vram,timeout=16000,deps=[],
                       physical_input_key=k,precision_requested='single',group='p1h_gpu',limit=4,gpu_limit=4)
                    jobs.append(j)
                    index.append(dict(id=task,engine='fullwave',family='P1_position',case_id=name,role=role,input_group=k,
                       original_design_sha256=base['original_design_sha256'],design_2026_sha256=sha(data),auxiliary_set_sha256=aux,n_mode_files=count,
                       monitor_step_size=None,cwd=j['cwd'],priority=j['priority'],ram_mib=j['ram'],vram_mib=j['vram']))
                catalog.append(row)
    assert len(jobs)==8 and len(catalog)==12 and len({t['id']for t in index})==12
    assert not set(t['design_2026_sha256']for t in index if t['id'].startswith('p1h_z_')).intersection(q['design_2026_sha256']for q in main.values())
    output(X/'p1h_position_refs.csv',catalog);output(X/'p1h_position_native.csv',index)
    f=A/'p1h_position.queue.jsonl';raw=''.join(json.dumps(j,separators=(',',':'))+'\n'for j in jobs).encode()
    if '--register'in sys.argv:
        if f.exists():assert f.read_bytes()==raw
        else:commit(f,raw)
    print(len(index),len(jobs),max(j['ram']for j in jobs),max(j['vram']for j in jobs))
if __name__=='__main__':build_checks()
