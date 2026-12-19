"""New Phase3 recovery jobs. This program only registers jobs with the parent dispatcher.
Rerun without --register for a read-only comparison with the current scheduler.
"""
from phase3_pause import *
from source_scope import summarize,LOCAL
import sqlite3,decimal,shutil
A=next(D.parent.glob('08_*'));X=A/'reconstructed'
HEADER=b'fdtd_gpu = 1\nfdtd_gpu_device = 0\nfdtd_mpi_enable = 0\nfdtd_float = 1\n'
def dbjobs():
    db=sqlite3.connect('file:'+(D.parent/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    try:return {k:json.loads(v)for k,v in db.execute("select id,spec from jobs where lane in ('gpu','cpu') and id not like 'audit_phase3%'")}
    finally:db.close()
def nval(v):
    if re.fullmatch(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?',v):
        z=decimal.Decimal(v)
        return '0' if not z else str(z.normalize())
    return v
def signature(data,launch=True):
    # Canonicalize assignment order and numeric tokens within each IND block,
    # preserving segment/path/monitor order and all optical control settings.
    s=data.decode('ascii',errors='replace')
    if not launch:s=LOCAL.sub('',s)
    buf=[];items={}
    def emit():
        if items:buf.append(sorted(items.items()));items.clear()
    for line in s.splitlines():
        line=line.strip()
        if not line or line.startswith(('!','#',';')):continue
        if '='not in line:emit();buf.append(' '.join(line.split()));continue
        name,v=[q.strip()for q in line.split('=',1)]
        if name in ('fdtd_gpu','fdtd_gpu_device','fdtd_mpi_enable','fdtd_float','num_threads'):continue
        if not launch and name.startswith('launch_'):continue
        if name in items:emit()
        items[name]=nval(v)
    emit()
    return uid(buf)
def provision(folder,body,aux):
    folder.mkdir(parents=True,exist_ok=True)
    p=folder/'design.ind'
    if p.exists():assert p.read_bytes()==body,p
    else:p.write_bytes(body)
    key=uid({k:sha(v)for k,v in aux.items()});cache=OUT/'basis'/key[:20];cache.mkdir(parents=True,exist_ok=True)
    for name,b in aux.items():
        f=cache/name;dst=folder/name
        if not f.exists():f.write_bytes(b)
        assert sha(f)==sha(b)
        if not dst.exists():
            try:os.link(f,dst)
            except OSError:shutil.copyfile(f,dst)
        assert sha(dst)==sha(b)
    return key
def listed():
    hashes,j,batches,roles,expanded,decks=original_inputs()
    old={r['name']:r for r in rows(OUT/'unique_roles.csv')}
    for k,r in roles.items():assert old[k]['design_sha256']==r['design_sha256']
    for name,t in old.items():
        if t['engine']!='fullwave' or t['exact_verified_receipts']!='[]':continue
        q=roles[name];raw,aux=decks[name]
        src=summarize(raw,[])
        assert src['launch_type']=='LAUNCH_WGMODE'and src['declaration']=='local_only'and len(aux)==36
        lift=('launch_pathway = 1\nlaunch_type = LAUNCH_WGMODE\nlaunch_position_z = '+src['local_position_z']+'\n').encode()
        arg=q['options'];angle=arg['angles'][0]
        body=HEADER+lift+raw
        assert signature(body,False)==signature(raw,False)
        assert summarize(body,[])['declaration']=='global_and_local'
        priority=12.15 if angle==20 else 12.22 if angle==30 else 18.67 if float(t['grid_um'])==.18 else 21.9 if angle==90 else 24.83
        yield dict(**q,variant='GL',input_legacy_sha=sha(raw),variant_type='explicit_global_and_local_position',
          priority=priority,source_z_um=float(src['local_position_z']),angle_deg=angle,case_label=q['case'],monitor_step_size=None),body,aux
    _,g,_=generator()
    cfg=[('legacy_TBC',.125,1,24,0,'BC_TBC','L',22.1),('TBC',.125,1,24,0,'BC_TBC','G',22.4),
         ('reference',.125,1,24,0,'BC_STBC','G',22.45),('offset',.125,1,24,.5,'BC_STBC','G',24.15),
         ('steps',.125,.5,24,0,'BC_STBC','G',28.4),('window',.125,1,30,0,'BC_STBC','G',29.1),
         ('coarser',.175,1,24,0,'BC_STBC','G',28.5),('finer',.1,1,24,0,'BC_STBC','G',35.2)]
    base=T/'00_baseline_audit/reference_fields'
    basis={q.name:q.read_bytes()for q in base.glob('basis?.dat')};assert len(basis)==3
    for tag,h,dz,pad,shift,bc,kind,priority in cfg:
        got=[];g['collect']=lambda name,data,a,n:got.append((name,data,a))
        g['sb_case'](None,basis,700,h,dz,pad,shift,bc,0)
        for name,raw,aux in got:
            role=name.split('_')[-1]
            if name in roles:assert sha(raw)==roles[name]['design_sha256']
            opts=dict(height=700,step=dz,pad=pad,offset=shift,boundary=bc)
            width=700+2*pad if role=='bend'else 2*pad
            body=raw
            if kind=='G':
                body=b'launch_pathway = 1\nlaunch_type = LAUNCH_FILE\nlaunch_file = basis0.dat\n'+LOCAL.sub('',raw.decode('ascii')).encode()
                assert signature(raw,False)==signature(body,False)
                assert summarize(body,[])['declaration']=='global_only'
            yield dict(name=name,case=name.rsplit('_',1)[0],case_label='H700_'+tag,role=role,engine='beamprop',grid_um=h,options=opts,
                variant=kind,input_legacy_sha=sha(raw),variant_type='historical_local'if kind=='L'else'explicit_global_fundamental',priority=priority,
                original_cells_estimated=(math.ceil(width/h)+2)*(math.ceil(2*pad/h)+2),monitor_step_size=25 if kind=='L'else 1,
                auxiliary_hashes={k:sha(v)for k,v in aux.items()},batches=roles.get(name,{}).get('batches',[])),body,aux
def catalog(jobs):
    signatures=defaultdict(list);optics=defaultdict(list);checked=Counter()
    current=[(k,j)for k,j in jobs.items()if j['cwd'].startswith(('08_','06_'))]
    parent={r['task']for r in rows(A/'migration_ledger.csv')}
    recorded=set()
    p1h={r['id']for r in rows(X/'p1h_all_native.csv')}
    for k,j in current:
        files=[p for p in j['cmd'] if p.lower().endswith('.ind')]
        if len(files)!=1:continue
        p=D.parent/j['cwd']/files[0]
        if not p.is_file():continue
        data=p.read_bytes()
        signatures[signature(data)].append(k);optics[signature(data,False)].append(k)
        checked['08'if j['cwd'].startswith('08_')else'06']+=1
        if k in parent:checked['migration_ledger']+=1;recorded.add(k)
        if k in p1h:checked['p1h']+=1
    # Include original large, conditional and retained historical angle inputs,
    # even when a newer role is linked under another task name.
    for t in rows(A/'migration_ledger.csv'):
        k=t['task']
        if k in recorded:continue
        candidates=list((X/'decks'/t['engine']).glob(t['design_sha']+'*.ind'))
        assert len(candidates)==1,(t['task'],t['design_sha'])
        data=candidates[0].read_bytes();assert sha(data)==t['design_sha']
        otherkey=signature(data,False)
        optics[otherkey].append('archive:'+k)
        checked['migration_ledger_offline']+=1;recorded.add(k)
    assert recorded==parent
    checked['migration_ledger_unique']=len(parent);checked['p1h_all_unique']=len(p1h)
    return signatures,optics,checked
def register():
    existing=dbjobs();sigs,other,checked=catalog(existing)
    roles=[];jobs=[];pairs=defaultdict(list)
    for i,(t,data,aux)in enumerate(listed()):
        raw=sha(data);key=signature(data);mode={k:sha(v)for k,v in aux.items()};hs=uid(mode)
        match=sigs.get(key,[]);cand=other.get(signature(data,False),[])
        fw=t['engine']=='fullwave';use=[]
        for k in match:
            z=existing[k];folder=D.parent/z['cwd']
            good=all((folder/u).is_file() and sha(folder/u)==v for u,v in mode.items())
            if good and fw:
                test=(folder/'design.ind').read_bytes()
                good=b'fdtd_float = 1'in test and z['lane']=='gpu'
            if good and not fw:
                step=next((float(o.split('=')[1])for o in z['cmd']if o.startswith('monitor_step_size=')),None)
                good=step==t['monitor_step_size']
            if good:use.append(k)
        role=t['role'];label=t['case_label']
        if use:
            k=sorted(use)[0];job=existing[k];folder=D.parent/job['cwd']
            assert signature((folder/'design.ind').read_bytes())==key
        else:
            k='audit_phase3_'+label+'_'+role
            folder=OUT/'runs'/k
            assert provision(folder,data,aux)==hs
            c=t['original_cells_estimated']
            opts=[] if fw else [f"monitor_step_size={t['monitor_step_size']}"]
            priority=round(t['priority']+i*.0004,5)
            if fw:ram=math.ceil(185+c*94/2**20);vram=math.ceil(360+c*125/2**20)
            else:ram=math.ceil(95+c*105/2**20);vram=0
            assert ram<=5550 and vram<=7050
            job=dict(id=k,lane='gpu'if fw else'cpu',cmd=['fullwave.exe'if fw else'bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']+opts,
                cwd=folder.relative_to(D.parent).as_posix(),expects=['log.txt','out.txt','out.tmn']if fw else['out.mon','out.fld'],
                priority=priority,ram=ram,vram=vram,threads=1,native_threads=1,profile='home',timeout=36000,
                group='audit_phase3fw'if fw else'audit_phase3b',limit=3 if fw else 2,deps=[])
            if fw:job.update(precision_requested='single',gpu_limit=4)
            jobs.append(job)
        roleinfo={k:v for k,v in t.items()if k not in ('auxiliary_hashes','priority','design_sha256')}
        roleinfo.update(task=k,cwd=job['cwd'],input_2026_sha=sha(folder/'design.ind'),nominal_design_sha=raw,aux_sha=hs,
                       precision_requested='single'if fw else'native default',canonical_ind_key=key,design_matches_06_08=match,matched_without_launch_scope=cand,
                       borrowed=bool(use),job_ram_mib=job['ram'],job_vram_mib=job.get('vram',0),priority=job['priority'])
        roles.append(roleinfo);pairs[label].append(roleinfo)
    assert len(roles)==30 and len(pairs)==15
    assert set(x['task']for x in roles if x['borrowed'])=={'bpm_vertical_V700_plus_A_LAB','bpm_vertical_V700_plus_D_LAB'}
    assert all(not t['matched_without_launch_scope']for t in roles if t['engine']=='fullwave')
    for label,two in pairs.items():
        assert len(two)==2 and len({t['task']for t in two})==2
        fw=two[0]['engine']=='fullwave'
        sub=OUT/'results'/label;sub.mkdir(parents=True,exist_ok=True)
        jobs.append(dict(id='audit_phase3_read_'+label,lane='post',cmd=['python','-B','../../../phase3_measure.py','--case',label],
                cwd=sub.relative_to(D.parent).as_posix(),expects=['pair.json','metrics.csv'],priority=9.2 if fw else 15.6,
                ram=140 if fw else 470,threads=1,timeout=1800,deps=[t['task']for t in two]))
    counts=Counter(j['lane']for j in jobs)
    summary=dict(utc=utc(),compared_current_decks=checked,roles=len(roles),pairs=len(pairs),lanes=counts,
        borrowed=[r['task']for r in roles if r['borrowed']],generated_inputs=len(jobs)-counts['post'],
        comparisons='Canonical numeric controls within block. Preserve launch, ports, position, geometry, ordering, mesh, boundary and time. Modal binaries checked against full SHA set before reuse.',
        resource_max_vram_mib=max(j.get('vram',0)for j in jobs),resource_max_host_mib=max(j['ram']for j in jobs))
    assert len(set(j['id']for j in jobs))==len(jobs)
    cwrite('legacy_phase3/role_map_2026.csv',roles)
    jwrite('legacy_phase3/PLAN.json',summary)
    print(summary)
    raw=''.join(json.dumps(j,separators=(',',':'))+'\n' for j in jobs).encode()
    out=D/'phase3.queue.jsonl'
    if '--register'in sys.argv:
        assert (D/'phase3_measure.py').is_file()
        if out.exists():assert out.read_bytes()==raw
        else:
            tmp=out.with_suffix('.tmp');tmp.write_bytes(raw);os.replace(tmp,out)
if __name__=='__main__':register()
