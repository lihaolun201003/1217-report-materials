"""Fill exactly the historical P1 .24 and .18 integer controls lacking 2026 copies.
Link the current 20 P1 anchor pairs and four P0 .08 pairs without resubmission.
"""
from p1h_plan import *
def main():
    native=cread(X/'p1h_native_plan.csv')
    pairs=cread(X/'p1h_pairs.csv');refs=cread(X/'p1h_input_references.csv')
    registered={x['id']:x for f in A.glob('*.queue.jsonl') for x in map(json.loads,f.read_text(encoding='utf-8-sig').splitlines())}
    inputs={(r['series'],r['case_id'],r['role']):r for r in rows(X/'input_reuse_all.csv')}
    add={};jobs=[];existing=[]
    source=[r for r in rows(X/'P1_all_890_roles.csv')if r['class_at_close']=='retained_verified']
    for row in rows(X/'P3_roles.csv'):
        if row['legacy_disposition']=='pending_anchor':
            source.append(dict(row,case_id=row['case_id'].removesuffix('_baseline'),grid_um=row['dx_um'],class_at_close='P0_008_anchor'))
    for r in source:
        cid=r['case_id'];role=r['role'];h=float(r['grid_um']);angle=float(r['angle_deg'])
        family='P0' if h==.08 else 'P1'
        record=inputs[family,cid,role]
        key=record['input_group'];aliases=[t for t in json.loads(record['current_scheduler_ids'])if not t.startswith('p1h_')]
        if not aliases and (h not in (.24,.18) or not angle.is_integer()):continue
        task=aliases[0] if aliases else 'p1h_f_'+key[:15]
        src=X/r['relative_ind'];plain=src.read_bytes();data=HEADER+plain
        assert sha(plain)==r['sha256']==record['design_sha256']
        aux,n=fields(src.parent)
        assert aux==r['auxiliary_set_sha256'] and n==36 and group('fullwave',sha(plain),aux,None)==key
        scope='P0_008_anchor'if family=='P0'else'current_anchor_shared'if aliases else'integer_version_anchor'
        item=add.setdefault(cid,dict(family='P1',case_id=cid,angle_deg=angle,grid_um=h,engine='fullwave',scope=scope,source_roles=[family+'/'+cid]))
        item[role]=task
        m=dict(r);m.update(family='P1',engine='fullwave',task=task,group_input=key,monitor_step_size=None,scope=scope,alias=bool(aliases),
              intended_design_sha256=sha(data),precision='single',modes=36,relative_mode_set=src.parent.relative_to(X).as_posix())
        refs.append(m)
        if aliases:
            j=registered[task];folder=ROOT/j['cwd'];assert (folder/'design.ind').read_bytes()==data and len(aliases)==1
            assert fields(folder)==(aux,36)
            existing.append(task)
        else:
            folder=J/task;put(f'p1h/{task}/design.ind',data,True)
            for p in src.parent.glob('mode_*.m??'):
                dest=folder/p.name
                if not dest.exists():
                    try:os.link(p,dest)
                    except OSError:shutil.copyfile(p,dest)
            assert fields(folder)==(aux,36)
            put(f'p1h/{task}/meta.json',json.dumps(m,ensure_ascii=False,indent=2,allow_nan=False)+'\n',True)
            npts=int(r['cells'])
            ram=max(int(r['ram_mib']),math.ceil(135+npts*75/2**20))
            vram=max(int(r['vram_mib']),math.ceil(240+npts*91/2**20))
            assert vram<=7050 and ram<=5550
            j=dict(id=task,lane='gpu',cmd=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],
              cwd=folder.relative_to(ROOT).as_posix(),expects=['log.txt','out.txt','out.tmn'],priority=round((18.4 if angle==40 else 32.0)+len(jobs)*.0005,5),
              threads=1,native_threads=1,profile='home',ram=ram,vram=vram,timeout=32000,deps=[],physical_input_key=key,
              precision_requested='single',group='p1h_gpu',limit=4,gpu_limit=4)
            jobs.append(j)
        native.append(dict(id=task,family='P1',case_id=cid,role=role,input_group=key,original_design_sha256=sha(plain),
            auxiliary_set_sha256=aux,n_mode_files=n,design_2026_sha256=sha(data),engine='fullwave',monitor_step_size=None,
            cwd=j['cwd'],priority=j['priority'],ram_mib=j['ram'],vram_mib=j['vram']))
    pairs+=list(add.values())
    assert len(jobs)==28 and len(existing)==48 and len(pairs)==218 and len(native)==len({t['id']for t in native})==411
    assert len(refs)==436 and len(set(t['group_input']for t in refs))==411
    integer=[t for t in pairs if t['family']=='P1' and float(t['angle_deg']).is_integer()and float(t['grid_um']) in (.18,.24)]
    assert len(integer)==102 and all({float(t['angle_deg'])for t in integer if float(t['grid_um'])==h}==set(range(40,91))for h in (.18,.24))
    table('p1h_all_input_references.csv',refs);table('p1h_all_pairs.csv',pairs);table('p1h_all_native.csv',native)
    table('p1h_integer_pairs.csv',sorted(integer,key=lambda t:(float(t['angle_deg']),-float(t['grid_um']))))
    report=dict(registered_new=363,additional_fullwave=28,borrowed_inputs=48,seen_physical_tasks=411,roles=436,pairs=218,integer_pairs=102,
        current_scope=Counter(p['scope']for p in pairs),warning='Pairs are logical cross-references. H and P2 share two complete sets of controls and pairs, H also reuses identical control inputs. The 48 borrowed inputs are registered separately by the P0 or P3 producer.')
    write('P1H_ALL_PLAN.json',report);print(report)
    if '--register'in sys.argv:
        f=A/'p1h_integer.queue.jsonl';data=''.join(json.dumps(j,ensure_ascii=False,separators=(',',':'))+'\n'for j in jobs).encode('utf-8')
        if f.exists():assert f.read_bytes()==data
        else:tmp=f.with_suffix('.tmp');tmp.write_bytes(data);tmp.replace(f)
if __name__=='__main__':main()
