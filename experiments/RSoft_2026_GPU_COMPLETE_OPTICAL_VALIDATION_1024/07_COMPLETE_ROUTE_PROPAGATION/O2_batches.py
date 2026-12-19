"""Partition untouched native reserve lines, reconcile changed source names, resume without repeating a case.
No solver can be started here. All queue objects remain byte-identical to the frozen input.
"""
from pathlib import Path
import sys,os,time,hashlib,sqlite3,shutil,json,math,collections
B=Path(__file__).resolve().parent;R=B.parent;P=R/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import read,load,sha,save,table,atomic
D=B/'resume_O2'; PLAN=D/'protocol.json'
BRIDGE=('bpm_whole_O2_643_M','bpm_whole_O2_614_M')
PEAK='51_O2_00_peak'
PAIR='51_O2_00_pair'
REV=B/'contrast_O1_O2'
def digest(b):return hashlib.sha256(b).hexdigest()
def uid(q):return digest(json.dumps(q,sort_keys=True,separators=(',',':'),allow_nan=False).encode())
def check_case(j,cache,expected=None):
    d=R/j['cwd'];meta=load(d/'case.json')
    a=meta['settings']
    assert d.resolve().is_relative_to(B/'jobs')
    assert meta['id']==j['id'] and meta['tier']=='M' and meta['group']=='whole'
    assert meta['reference']=='bpm_ruler_route_M' and meta['expected']==j['expects']
    assert j['cmd']==meta['cmd'] and sha(d/'design.ind')==meta['design_sha256']
    assert uid(meta['sequence'])==meta['sequence_sha256']
    assert (a['dx'],a['dz'],a['pad'])==(.25,1.,24.) and a['length_um']<=211225.001
    assert abs(a['length_um']-200.-sum(t[0] for t in meta['sequence']))<1e-7
    for name,v in meta['basis_sha256'].items():
        f=d/name;s=f.stat();key=(s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns)
        if key not in cache:cache[key]=sha(f)
        assert cache[key]==v
    if expected:
        assert sha(d/'case.json')==expected['case_sha256']
        assert uid(j)==expected['spec_sha256']
    return meta
def panelpath(p):return B/(p+'_index.csv')
def prepare():
    if PLAN.exists():
        print('Protocol frozen',sha(PLAN));return
    D.mkdir(parents=True,exist_ok=True)
    inventory=read(B/'O2_route_inventory.csv');old=read(B/'O2_reserve.csv')
    assert sha(B/'O2_selection.csv')==load(B/'O2_selection_lock.json')['sha256']
    assert len(inventory)==1024 and len({q['route_hash'] for q in inventory})==1024
    assert len({q['sequence_sha256'] for q in inventory})==982
    units=collections.defaultdict(list)
    for q in inventory:units[q['task_id']].append(q)
    assert len(units)==len({q['design_sha256'] for q in inventory})==973
    specs={};lines={};panels={};registry={};inputs={};original={}
    for part in old:
        p=part['panel'];src=B/(p+'.reserve.jsonl')
        assert not (B/(p+'.queue.jsonl')).exists()
        assert sha(src)==part['sha256'] and sha(panelpath(p))==part['inputs']
        data=src.read_bytes().splitlines(keepends=True)
        idx=read(panelpath(p))
        assert len(idx)==len(data)==int(part['n'])
        original[p]=[]
        for r,b in zip(idx,data):
            j=json.loads(b);k=j['id']
            assert r['id']==k and k in units and k not in specs
            assert j['lane']=='cpu' and j['priority']>=99 and len(b.strip())>0 and b.endswith(b'\n')
            original[p].append(k)
            specs[k]=j;lines[k]=b;inputs[k]=r;panels[k]=p
    assert len(specs)==949 and all(k in specs for k in BRIDGE)
    with sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').as_uri()+'?mode=ro',uri=True,timeout=12) as db:
        for k,j in db.execute("select id,spec from jobs where id glob 'bpm_whole_*'"):
            if k not in units:continue
            assert k not in specs
            registry[k]=json.loads(j)
    assert len(registry)==24 and set(specs)|set(registry)==set(units)
    idxs={};parts=[];forward={};touched={panels[k] for k in BRIDGE}
    assert len(touched)==2
    for p,keys in [(PEAK,list(BRIDGE))]+[(p+'_tail' if p in touched else p,[k for k in a if k not in BRIDGE]) for p,a in original.items()]:
        assert keys
        if p in original:
            part=next(q for q in old if q['panel']==p)
        else:
            target=D/(p+'.hold.jsonl')
            atomic(target,lambda f:f.write_bytes(b''.join(lines[k] for k in keys)))
            table(panelpath(p),[inputs[k] for k in keys])
            part=dict(panel=p,n=len(keys),sha256=sha(target),inputs=sha(panelpath(p)),
                nsteps=sum(float(inputs[k]['m_equivalent_steps']) for k in keys),first=keys[0],last=keys[-1])
        parts.append(part)
        for k in keys:
            assert k not in forward
            forward[k]=p
    assert len(forward)==949 and abs(sum(float(r['nsteps']) for r in old)-sum(float(r['nsteps']) for r in parts))<1.e-5
    evidence=[];linked=[];basis={};cmds=set();profiles=set()
    route={r['route_id']:r for r in read(B/'reference_audit/sequences.csv') if r['board']=='O2'}
    for k,group in units.items():
        j=specs.get(k,registry.get(k));m=check_case(j,basis)
        cmds.add(uid(j['cmd']));profiles.add(uid(m['basis_sha256']))
        for q in group:
            assert q['design_sha256']==m['design_sha256']
            assert abs(float(q['length_mm'])-m['details']['stats']['length_mm'])<1.e-8
            a=route[q['route_id']]
            assert q['route_hash']==a['geometry_sha'] and q['sequence_sha256']==a['seq_key']
            linked.append(dict(route_id=q['route_id'],task_id=k,stage=q['stage'],panel=forward.get(k,'previous'),
                reference=m['reference'],same_geometry=q['route_hash']==m['details']['route_sha256'],
                same_sequence=q['sequence_sha256']==m['sequence_sha256'],same_deck=True,
                geometry_sha256=q['route_hash'],sequence_sha256=q['sequence_sha256'],
                design_sha256=m['design_sha256'],canonical_geometry=m['details']['route_sha256'],
                canonical_sequence=m['sequence_sha256'],length_difference_um=1000*(float(q['length_mm'])-m['details']['stats']['length_mm'])))
        evidence.append(dict(id=k,original_panel=panels.get(k,'previous'),panel=forward.get(k,'previous'),
            priority=j['priority'],cwd=j['cwd'],routes=' '.join(q['route_id'] for q in group),route_count=len(group),
            geometry_count=len({q['route_hash'] for q in group}),sequence_count=len({q['sequence_sha256'] for q in group}),
            design_sha256=m['design_sha256'],sequence_sha256=m['sequence_sha256'],spec_sha256=uid(j),
            original_line_sha256=digest(lines[k]) if k in lines else None,case_sha256=sha(R/j['cwd']/'case.json'),
            basis_sha256=uid(m['basis_sha256']),m_steps=math.ceil(m['settings']['length_um'])+1,
            reference=m['reference'],z_um=m['settings']['length_um']))
    assert len(cmds)==len(profiles)==1
    table(D/'dispatch.csv',parts);table(D/'tasks.csv',evidence)
    table(D/'routes.csv',sorted(linked,key=lambda q:int(q['route_id'])))
    save(PLAN,dict(created=time.time(),dispatch=sha(D/'dispatch.csv'),inventory=sha(B/'O2_route_inventory.csv'),
        tasks=sha(D/'tasks.csv'),routes=sha(D/'routes.csv'),original_plan=sha(B/'O2_reserve.csv'),
        touched=sorted(touched),bridge=list(BRIDGE),unique_decks=len(units),unique_analytic_sequences=982,
        route_count=len(linked),identical_deck_aliases=len(linked)-len(units),
        identical_deck_different_sequence=sum(not q['same_sequence'] for q in linked),
        peak_candidates_reason='O2 643 and 614 stress the conditional guided and fundamental tails. Both are outside the 22 frozen sample routes.',
        priority='Use untouched priority 99+ after the primary 69+ and the historical cohorts. Count the bridge separately.',
        eligibility='The independent straight, at least one accepted primary readout, and output space precede bridge admission. All 22 must have started or reached a terminal state before further release.',
        reserve_m_steps=sum(q['m_steps'] for q in evidence if q['panel']!='previous'),
        basis_sha256=list(profiles)[0],command_sha256=list(cmds)[0],profile='BeamPROP scalar M, dx=dy=0.25 um, dz=1 um, padded half-width 24 um, two 100 um leads, shared equal-coordinate M ruler.'))
    print(load(PLAN))
def install(meta):
    assert sha(D/'dispatch.csv')==meta['dispatch'] and sha(B/'O2_reserve.csv')==meta['original_plan']
    assert sha(D/'tasks.csv')==meta['tasks'] and sha(D/'routes.csv')==meta['routes']
    assert sha(B/'O2_route_inventory.csv')==meta['inventory']
    parts=read(D/'dispatch.csv');proof={q['id']:q for q in read(D/'tasks.csv')}
    if not (D/'installed.json').is_file():
        originals={r['panel']:r for r in read(B/'O2_reserve.csv')}
        for q in parts:
            p=q['panel'];target=B/(p+'.reserve.jsonl')
            if not target.exists():
                assert not (B/(p+'.queue.jsonl')).exists()
                src=D/(p+'.hold.jsonl')
                assert sha(src)==q['sha256']
                atomic(target,lambda f:f.write_bytes(src.read_bytes()))
            assert sha(target)==q['sha256'] and sha(panelpath(p))==q['inputs']
        for p in meta['touched']:
            src=B/(p+'.reserve.jsonl');target=D/(p+'.frozen.jsonl')
            if src.exists():
                assert sha(src)==originals[p]['sha256'] and not target.exists()
                src.replace(target)
            assert sha(target)==originals[p]['sha256']
        save(D/'installed.json',dict(epoch=time.time(),protocol=sha(PLAN),source_mode='lossless_partition'))
    return parts,proof
def revision(parts,proof):
    # Keep the first split and its ledger intact. Every second split is of a still
    # dormant, complete source file and each queued line retains its prior SHA256.
    protocol=REV/'protocol.json'
    if not protocol.is_file():return parts,proof
    m=load(protocol)
    assert m['source']==sha(PLAN) and sha(REV/'dispatch.csv')==m['dispatch']
    assert m['plan']==sha(REV/'plan.csv') and sha(REV/'tasks.csv')==m['tasks']
    new=read(REV/'dispatch.csv');by={r['id']:r for r in read(REV/'tasks.csv')}
    assert set(by)==set(proof)
    if not (REV/'installed.json').is_file():
        orig={r['panel']:r for r in parts}
        for k,r in by.items():
            assert all(proof[k][v]==r[v] for v in proof[k] if v!='panel')
        for q in new:
            p=q['panel'];target=B/(p+'.reserve.jsonl');active=B/(p+'.queue.jsonl')
            if not target.exists() and not active.exists():
                assert p not in orig
                src=REV/(p+'.hold.jsonl')
                assert sha(src)==q['sha256']
                atomic(target,lambda f:f.write_bytes(src.read_bytes()))
            assert sha(target if target.exists() else active)==q['sha256'] and sha(panelpath(p))==q['inputs']
        for p in m['touched']:
            src=B/(p+'.reserve.jsonl');target=REV/(p+'.frozen.jsonl')
            if src.exists():
                assert sha(src)==orig[p]['sha256'] and not target.exists()
                src.replace(target)
            assert sha(target)==orig[p]['sha256']
        save(REV/'installed.json',dict(epoch=time.time(),protocol=sha(protocol),source_mode='lossless_partition'))
    return new,by
def reconcile(parts,proof,active):
    # Source changes, computational inputs and estimated work do not.
    f=P/'dispatcher_costs.csv';d=read(f);touched=False
    for a in d:
        k=a['id']
        if k not in proof or proof[k]['panel']=='previous':continue
        p=proof[k]['panel'];suffix='queue' if p in active else 'reserve'
        target=(B/(p+'.'+suffix+'.jsonl')).relative_to(R).as_posix()
        if a['source']!=target:
            assert float(a['m_equivalent_steps'])==float(proof[k]['m_steps'])
            a.update(source=target,stage='READY' if p in active else 'RESERVE')
            touched=True
    if touched:table(f,d)
    f=P/'dispatcher_panels.csv';old=read(f);result=[v for v in old if not v['source'].startswith(B.name+'/51_O2_')]
    buckets=collections.defaultdict(list)
    for q in d:
        if q['source'].startswith(B.name+'/51_O2_'):buckets[q['source']].append(q)
    assert sum(len(w) for w in buckets.values())==949 and len(buckets)==len(parts)
    for source,w in sorted(buckets.items()):
        result.append(dict(source=source,stage=w[0]['stage'],n=len(w),native_m_steps=sum(float(q['m_equivalent_steps']) for q in w),independent_fft_m_steps=0))
    if touched or len(result)!=len(old) or {(r['source'],r['stage']) for r in old}!={(r['source'],r['stage']) for r in result}:table(f,result)
def release(entries,states,gate):
    meta=load(PLAN);parts,proof=install(meta)
    parts,proof=revision(parts,proof)
    active={};remaining=[];by=collections.defaultdict(list)
    for k,q in proof.items():by[q['panel']].append(k)
    for q in parts:
        p=q['panel'];src=B/(p+'.reserve.jsonl');dst=B/(p+'.queue.jsonl')
        assert src.exists()!=dst.exists()
        assert sha(src if src.exists() else dst)==q['sha256']
        if src.exists():remaining.append(q)
        else:active[p]=q
    group={r['task_id'] for r in entries if r['stage']=='selection'}
    assert len(group)==22
    terminal={'COMPLETED','FAILED','BLOCKED'}
    waiting=[k for k in group if states.get(k) not in terminal]
    unstarted=[k for k in group if states.get(k) not in terminal|{'RUNNING'}]
    active_refs=states.get('bpm_ruler_route_M')=='COMPLETED' and gate['reference_usable']
    inqueue=[k for p in active for k in by[p] if states.get(k) not in terminal]
    free=shutil.disk_usage(str(R)).free
    stage='no_pending_panels';cut=None;needed=None
    if remaining:
        nxt=remaining[0];p=nxt['panel'];bridge=p in (PEAK,PAIR)
        needed=40*2**30+int(float(nxt['nsteps'])*200)+len(inqueue)*36*1024*1024
        if not active_refs or not gate['primary_both_pass']:stage='primary_or_reference_check'
        elif not bridge and unstarted:stage='priority_sample_dispatch_pending'
        elif gate['awaiting_finished_readout']:stage='priority_sample_readout_pending'
        elif len(inqueue)>20:stage='prior_reserve_block_active'
        elif free<=needed:stage='insufficient_output_headroom'
        else:
            src=B/(p+'.reserve.jsonl');dst=B/(p+'.queue.jsonl')
            assert sha(panelpath(p))==nxt['inputs'] and not dst.exists()
            jobs=src.read_bytes().splitlines(keepends=True)
            assert len(jobs)==int(nxt['n'])==len(by[p])
            cache={}
            for line in jobs:
                j=json.loads(line);k=j['id']
                assert k in by[p] and k not in states
                assert digest(line)==proof[k]['original_line_sha256']
                assert not (R/j['cwd']/'task.json').exists()
                check_case(j,cache,proof[k])
            src.replace(dst)
            stage='panel_released';cut=p;active[p]=nxt;remaining=remaining[1:]
    reconcile(parts,proof,active)
    board=[]
    for q in parts:
        p=q['panel'];keys=by[p]
        counts=collections.Counter(states.get(k,'REGISTERING' if p in active else 'RESERVE') for k in keys)
        board.append(dict(panel=p,cohort='tail_check' if p==PEAK else 'changed_pairs' if p==PAIR else 'seeded',n=len(keys),active=p in active,
            queued=counts['NOT_STARTED'],running=counts['RUNNING'],completed=counts['COMPLETED'],
            failed=counts['FAILED'],blocked=counts['BLOCKED'],reserve=counts['RESERVE'],registering=counts['REGISTERING'],
            routes=sum(int(proof[k]['route_count']) for k in keys),m_steps=sum(int(proof[k]['m_steps']) for k in keys),
            pending_m_steps=sum(int(proof[k]['m_steps']) for k in keys if states.get(k) not in terminal),
            source_sha256=q['sha256']))
    table(D/'progress.csv',board)
    rec=dict(phase=stage,priority_jobs=len(group),waiting=len(waiting),primary_yet_to_launch=len(unstarted),
        released_panels=len(active),pending_panels=len(remaining),pending_tasks=sum(int(r['n']) for r in remaining),
        last_release=cut,reference_ready=active_refs,disk_free_GiB=round(free/2**30,2),
        required_headroom_GiB=round(needed/2**30,2) if needed else None,
        failed_sample_ids=[k for k in group if states.get(k)=='FAILED'],
        readout_received=gate['primary_readouts'],readout_both_pass=gate['primary_both_pass'],
        awaiting_finished_readout=gate['awaiting_finished_readout'],manifest=sha((REV if (REV/'installed.json').exists() else D)/'dispatch.csv'),
        released_counts={k:sum(a[k] for a in board) for k in ('queued','running','completed','failed','blocked','registering')})
    save(B/'O2_release_status.json',rec)
    if cut:
        with (B/'O2_release_history.jsonl').open('a',encoding='utf8') as f:
            f.write(json.dumps(dict(epoch=time.time(),**rec))+'\n')
    return rec
if __name__=='__main__' and '--prepare' in sys.argv:prepare()
