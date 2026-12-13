"""Content-addressed, relative inventory for every solver attempt and retained raw
file. The launcher's success flag is not an optical qualification. In particular,
diagnostic, old-excitation and failed-exit runs remain visible in this ledger.
No raw solver stdout, credentials, absolute paths or licensing data are copied.
"""
from common import *
from collections import Counter,defaultdict
import argparse,gzip,io,psutil,re
E=ROOT/'evidence'
AUX={'opt_log_raw','phase_split','junction4','turn_modes','orientation','modal_proxy','partial','provisional_figures','phase_cases','pairs','spectral','field','fab_B','common_ref','planar','planar_sign','extended_modes','expanded_pair','modal_xt','gaps','native_compat','queues','previews','viewer_preview','ledger_cache','tmp'}
SKIP={'partial','provisional_figures','previews','viewer_preview','ledger_cache','tmp'}
IGNORE={'.exe','.dll','.lic','.pem','.key','.ini','.cfg','.msi','.sys','.bat','.ps1','.cmd','.pfx','.cer'}
def safe(p):
    path=p.relative_to(S).as_posix()
    if p.suffix.lower() in IGNORE or re.search('credential|password|secret|token|license\\.dat',path,re.I):raise ValueError('Unexpected scratch material, inspect in person')
    if '/' not in path and p.suffix.lower() not in ('.log','.csv','.json'):return False
    return p.name!='lock' and not re.search(r'\.part\d*$|\.tmp$|\.lock$',path)
def files(root):
    for base,sub,ff in os.walk(root):
        sub.sort()
        for f in sorted(ff):
            p=Path(base)/f
            if safe(p):yield p
def compressed(rel,cols,records):
    path=E/rel
    path.parent.mkdir(exist_ok=True,parents=True)
    tmp=path.with_suffix('.part'+str(os.getpid()))
    try:
        with tmp.open('wb') as fout,gzip.GzipFile(fileobj=fout,mode='wb',filename='',mtime=0,compresslevel=6) as gf,io.TextIOWrapper(gf,encoding='utf-8',newline='') as fh:
            w=csv.writer(fh,lineterminator='\n');w.writerow(cols)
            for row in records:w.writerow(row)
        replace_ready(tmp,path)
    except Exception:
        if tmp.exists():tmp.unlink()
        raise
from functools import lru_cache
@lru_cache(maxsize=1)
def rejects():
    out={}
    f=ROOT/'03_real_geometry_simulations/planar_crossing/curved/unaligned_rejected.csv'
    if f.exists():
        for r in cread(f):
            for a in ['raw','control']:out[r[a]]='alignment_rejected'
    f=ROOT/'10_crosstalk_validation/actual_arcs/rejected_index.csv'
    if f.exists():
        for r in cread(f):out[Path(r['path']).parent.as_posix()]='index_rejected'
    return out
def disposition(q,p,m):
    if p.relative_to(S).as_posix() in rejects():return rejects()[p.relative_to(S).as_posix()]
    if m.get('timeout'):return 'solver_timeout'
    if m['rc']:
        if m['rc']==3221225477:return 'failed_exit_payload_diagnostic'
        if m['rc']==15:return 'interrupted'
        return 'solver_error'
    if (p/'reject.json').exists():return 'port_rejected'
    if not m['success']:
        d=p.parent/'requalification.json'
        if d.is_file() and jread(d).get('attempt')==p.name:return 'rechecked_vector_payload'
        return 'failed_gate'
    if q=='bpm_low' and p.parent.parent.name.startswith('e581_'):return 'curved_or_control_check_result_table'
    if q in {'beam','bpm_cross','bpm_low','xt_native'}:return 'pre_gate_or_method_control'
    if q in {'checks','speed','launch_verify','slices','probe','diagnostic'}:return 'method_control'
    if any(f.endswith('.ipf') for f in m['outputs']):return 'index_control'
    return 'completed_check_result_table'
def kind(q,p,m):
    d=m.get('data') or {};out=m['outputs']
    if m['exe'].lower()=='femsim.exe':return 'mode'
    if m['exe'].lower()=='fullwave.exe':return 'fdtd'
    if any(k.endswith('.ipf') for k in out) or 'index_profile=1' in m['args']:return 'index'
    return d.get('kind','beam')
def source_signature(m,d):
    raw=(d/'design.ind').read_text(errors='replace')
    cmd=m['args']
    def token(k):
        v=[s.split('=',1)[-1].strip() for s in cmd if s.startswith(k+'=')]
        if v:return v[-1]
        tokens=re.findall('^'+k+r'[ \t]*=[ \t]*(\S+)',raw,flags=re.M)
        return tokens[-1] if tokens else None
    typ=token('launch_type')
    src=token('launch_file') if typ=='LAUNCH_FILE' else None
    if src and not re.fullmatch(r'[A-Za-z0-9_.\-]+',src):src=None
    files={**m.get('basis_sha256',{}),**m.get('auxiliary_sha256',{})}
    return dict(global_launch_type=typ,global_launch_file=src,
           incident_sha256=files.get(src),linked_basis0_sha256=files.get('basis0.dat'),
           aux_inputs_sha256=uid(m['auxiliary_sha256']) if m.get('auxiliary_sha256') else None)
def native(verify=False,final=False):
    roots=sorted(x for x in S.iterdir() if x.is_dir() and x.name not in AUX)
    counts=Counter();vol=Counter();meta={};issues=[];working=[]
    for root in roots:
        for p in sorted(root.rglob('running.json')):
            if not (p.parent/'execution.json').is_file():working.append(p.parent)
        for p in sorted(root.rglob('execution.json')):
            m=jread(p);d=p.parent;rel=d.relative_to(S);q=rel.parts[0]
            key=rel.as_posix();case=rel.parts[1] if len(rel.parts)>2 else rel.name
            exsha=sha(p);s=m.get('data') or {};a=s.get('settings') or {}
            z={**a,**s}
            stats=d/'resources.json'
            perf=jread(stats) if stats.exists() else []
            st=disposition(q,d,m)
            field=next((z for z in ['out.fld','out_ex.fld','out_ey.fld'] if z in m['outputs']),None)
            row=dict(attempt_dir=key,series=q,case=case,solver=m['exe'],job_kind=kind(q,p,m),
                tier=z.get('tier'),mode=z.get('mode'),ref=z.get('ref'),dx_um=z.get('dx',z.get('grid')),
                dz_um=z.get('dz'),pad_um=z.get('pad'),length_um=z.get('length_um'),start_utc=m['start_utc'],
                end_utc=m['end_utc'],elapsed_s=m['elapsed_s'],timeout_s=m['timeout_s'],threads=m.get('thread_limit',1),
                peak_RSS_B=m.get('rss_max'),resource_samples=len(perf),rc=m['rc'],launcher_success=m['success'],
                disposition=st,missing=m.get('missing') or None,error_count=len(m['errors']),solver_sha256=m['solver_sha256'],
                design_sha256=m['design_sha256'],parameters_sha256=uid([s,m['args']]),
                **source_signature(m,d),execution_sha256=exsha,
                raw_outputs_sha256=uid(m['outputs']),monitor_sha256=m['outputs'].get('out.mon'),
                final_field=field,final_field_sha256=m['outputs'].get(field),index_sha256=m['outputs'].get('out.ipf'),
                transient_sha256=m['outputs'].get('out.tmn'),
                neff_sha256=m['outputs'].get('out.nef'))
            expected={'execution.json':exsha,'design.ind':m['design_sha256'],**m['outputs'],**m.get('basis_sha256',{}),**m.get('auxiliary_sha256',{})}
            assert expected['design.ind']==m['design_sha256']
            meta[d]=(row,expected)
    if final and working:raise ValueError(('unsealed attempts',len(working)))
    ledger=[]
    def entries():
        from digest_pool import stream
        def paths():
            running=set(working)
            for root in roots:
                for p in files(root):
                    if p.parent in running:continue
                    if not final and p.parent not in meta and (p.parent.name.startswith('attempt-') or (p.parent/'running.json').exists()):continue
                    if verify:yield p,None
                    else:yield p,meta.get(p.parent,(None,{}))[1].get(p.name)
        t0=last=time.monotonic()
        for p,size,val,changed in stream(paths()):
            key=p.relative_to(S).parts[0]
            row,expected=meta.get(p.parent,(None,{}))
            old=expected.pop(p.name,None)
            if changed:issues.append([p.relative_to(S).as_posix(),'changed_during_read',old,val])
            if old and old!=val:issues.append([p.relative_to(S).as_posix(),'content_changed',old,val])
            counts[key]+=1;vol[key]+=size
            if row:
                row['n_files']=row.get('n_files',0)+1;row['n_bytes']=row.get('n_bytes',0)+size
            yield p.relative_to(S).as_posix(),size,val
            if time.monotonic()-last>45:
                last=time.monotonic()
                print('native readback',key,sum(counts.values()),round(sum(vol.values())/2**30,2),'GiB',round(last-t0,1),'s',flush=True)
    compressed('native_files.csv.gz',['path','bytes','sha256'],entries())
    for d,(row,expected) in meta.items():
        for k,val in expected.items():issues.append([(d/k).relative_to(S).as_posix(),'missing',val,''])
        ledger.append(row)
    ledger.sort(key=lambda r:(r['start_utc'],r['attempt_dir']))
    cwrite(ROOT/'native_simulation_ledger.csv',ledger)
    cwrite(E/'native_failures.csv',[r for r in ledger if not r['launcher_success'] or r['disposition'].endswith('_rejected')])
    cwrite(E/'native_hash_issues.csv',[dict(zip(['path','issue','expected','observed'],r)) for r in issues],['path','issue','expected','observed'])
    by=defaultdict(list)
    for r in ledger:by[r['series'],r['solver'],r['job_kind'],r['disposition']].append(r)
    cwrite(E/'workload.csv',[dict(series=a,executable=b,kind=c,disposition=d,n=len(rows),
          first_start=min(r['start_utc'] for r in rows),last_end=max(r['end_utc'] for r in rows),
          aggregate_process_h=sum(r['elapsed_s'] for r in rows)/3600,
          median_s=np.median([r['elapsed_s'] for r in rows]),maximum_s=max(r['elapsed_s'] for r in rows),
          peak_RSS_B=max(r.get('peak_RSS_B') or 0 for r in rows)) for (a,b,c,d),rows in sorted(by.items())])
    jwrite(E/'native_inventory.json',dict(final_snapshot=final,full_hash_readback=verify,when=utc(),attempts=len(ledger),
           by_disposition=Counter(r['disposition'] for r in ledger),logical_size_B=dict(vol),n_files=dict(counts),
           unsealed=len(working),hash_issues=len(issues),local_root_variable='SP3D',scope='local native deck, linked inputs, record and raw outputs; logical sizes count hardlinks'))
    print('solver attempts',len(ledger),Counter(r['disposition'] for r in ledger),'issues',len(issues),'in flight',len(working),'files',sum(counts.values()),'logical GiB',round(sum(vol.values())/2**30,3),flush=True)
    assert not issues

def auxiliary(final=False):
    counts=Counter();vol=Counter();changed=[]
    def entries():
        def each():
            for base in sorted(S.iterdir()):
                if base.is_file():
                    if safe(base):yield base
                elif base.name in AUX-SKIP:yield from files(base)
        t0=time.perf_counter();prev=0
        from digest_pool import stream
        for p,size,val,during in stream((p,None) for p in each()):
            k=p.relative_to(S).parts[0] if p.parent!=S else '_logs'
            if during:changed.append(p.relative_to(S).as_posix())
            counts[k]+=1;vol[k]+=size
            yield p.relative_to(S).as_posix(),size,val
            if time.perf_counter()-prev>45:
                prev=time.perf_counter()
                print('readback',k,sum(counts.values()),round(sum(vol.values())/2**30,2),'GiB',round(prev-t0,1),'s',flush=True)
    compressed('auxiliary_files.csv.gz',['path','bytes','sha256'],entries())
    info=dict(final_snapshot=final,when=utc(),logical_size_B=dict(vol),n_files=dict(counts),changed_during_read=changed,
              local_root_variable='SP3D',scope='auxiliary data, regenerable caches, progress, resource and calculation logs. Excludes manuals, locks, drafts and figure previews.')
    jwrite(E/'auxiliary_inventory.json',info)
    if final:assert not changed
    print('aux files',sum(counts.values()),'logical GiB',round(sum(vol.values())/2**30,3),flush=True)
def layout(q,n):
    name=q.name
    if name in ('calibrated_paths','junction4','variable_reference','event_joints','radiation_exit','open_pair') or name.startswith('material_xt_'):return 'completed total job'.split()
    if name in ('cluster_refine','neighbor_tail','modal_pair'):return ['job']
    if name.startswith('phase_split_'):return 'completed total job'.split()
    if name.startswith('phase_window_'):return 'completed total'.split()
    if name=='wave_stress':return 'job completed total starting'.split()
    if name=='fw_checked':return 'beamprop fullwave need_gib job'.split()
    if name in ['planar','common_ref']:return 'cap active completed pending'.split()
    if name=='fab_B':return 'active cap completed pending'.split()
    if name.startswith('sem_'):return 'operators completed total'.split()
    if name.startswith('isolated_'):return 'completed total cached'.split()
    return {10:'active cap solver_count completed pending failures',
            9:'solver_count cap completed pending failures',
            8:'solver_count completed total failures',
            6:'solver_count job'}[n].split()
def progress():
    # Publish only measured process counters and aggregate queue progress.
    table=[]
    for q in sorted((S/'queues').rglob('*')):
        if not q.is_dir() or q.name=='turn_modes':continue
        group=q.relative_to(S/'queues').as_posix().replace('/','_')
        cp=q/'checkpoint.json';p=q/'plan.json';r=q/'resource.csv'
        data=jread(cp) if cp.exists() else {}
        active=data.get('active',[])
        if group.startswith('phase_split_'):
            data['completed']=data.get('last')
            active=[] if data.get('last')==data.get('total') else [active]
        c=dict(queue=group,utc=data.get('utc'),total=data.get('total'),completed=data.get('completed'),
            active=len(active),failure_count=len(data.get('failed',[])),plan_sha256=sha(p) if p.is_file() else None,
            last_checkpoint_sha256=sha(cp) if cp.exists() else None)
        if r.is_file() and r.stat().st_size>0:
            with r.open(encoding='utf-8-sig') as f:
                rows=[x for x in csv.reader(f) if x and x[0].startswith('20')]
            if rows:
                custom={'orientation':['completed','level','job','step_um'],'modal_proxy':['completed','level','job']}
                if group.startswith('turn_modes_'):custom[group]=['job']
                if group in ('fem_cli','fem_ok','fem_sites','lab_timing'):custom[group]=['solver_count','job']
                if group=='affinity_balance':
                    custom[group]=['solver_count','free_slots']
                    # This monitor logs bytes, rather than GiB.
                    for rr in rows:rr[2]=str(int(rr[2])/2**30)
                head=['utc','cpu_pct','available_gib']
                if group in custom:cols=custom[group]
                else:
                    head+=['free_gib']
                    cols=layout(q,len(rows[0]))
                assert all(len(row)==len(head)+len(cols) for row in rows),(group,len(rows[0]),cols)
                for col,values in zip(head+cols,zip(*rows)):
                    if col in ('job','level'):
                        assert all(re.fullmatch(r'[A-Za-z0-9_.\-]+',v) for v in values),(group,col)
                    elif col=='utc':
                        assert all(re.fullmatch(r'[0-9eE.,+:\-TZ ]+',v) for v in values)
                    else:assert np.isfinite([float(v) for v in values]).all(),(group,col)
                z=np.array([list(map(float,row[1:len(head)])) for row in rows])
                c.update(first_sample=rows[0][0],last_sample=rows[-1][0],n_samples=len(rows),
                    host_cpu_median_pct=np.median(z[:,0]),host_cpu_p95_pct=np.quantile(z[:,0],.95),
                    available_min_GiB=np.min(z[:,1]),disk_min_GiB=np.min(z[:,2]) if len(head)>3 else None,resource_sha256=sha(r))
                compressed('resources/'+group+'.csv.gz',head+cols,rows)
        table.append(c)
    cwrite(E/'queue_progress.csv',table)
    print('queues',len(table),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true')
    p.add_argument('--aux',action='store_true');p.add_argument('--final',action='store_true')
    p.add_argument('--aux-only',action='store_true');p.add_argument('--progress-only',action='store_true')
    a=p.parse_args()
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    if a.progress_only:
        progress()
        raise SystemExit(0)
    if not a.aux_only:native(a.verify or a.final,a.final)
    if a.aux or a.final or a.aux_only:auxiliary(a.final)
    progress()

