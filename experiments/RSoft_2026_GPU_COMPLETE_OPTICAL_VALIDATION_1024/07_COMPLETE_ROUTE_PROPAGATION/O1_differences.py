"""Prove isolated O1-minus-O2 cancellation and stage only changed, unregistered inputs.
No propagation is executed by this preparation script.
"""
import sys,json,math,collections,sqlite3,time
from pathlib import Path
B=Path(__file__).resolve().parent;P=B.parent/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(P))
import bpm_plan as bp
from O2_batches import D,R,REV,PLAN,PAIR,PEAK,sha,load,save,table,atomic,read,panelpath,check_case,uid,digest
LEFT='85_O1_pair'
SRC=REV/'protocol.json'
def split(keys):
    old=read(D/'dispatch.csv');prior={r['id']:r for r in read(D/'tasks.csv')}
    touched={prior[k]['panel'] for k in keys}
    assert PEAK not in touched and 'previous' not in touched
    untouched=[];bank={};index={}
    for q in old:
        p=q['panel']
        if p not in touched:continue
        src=B/(p+'.reserve.jsonl');idx=panelpath(p)
        assert src.exists() and sha(src)==q['sha256'] and sha(idx)==q['inputs']
        objects=src.read_bytes().splitlines(keepends=True);lines=read(idx)
        assert len(objects)==len(lines)==int(q['n'])
        for line,b in zip(lines,objects):
            k=line['id'];item=json.loads(b);assert item['id']==k
            assert prior[k]['original_line_sha256']==digest(b) and prior[k]['panel']==p
            bank[k]=b;index[k]=line
    def part(p,ids):
        src=REV/(p+'.hold.jsonl')
        atomic(src,lambda t:t.write_bytes(b''.join(bank[k] for k in ids)))
        table(panelpath(p),[index[k] for k in ids])
        for k in ids:prior[k]['panel']=p
        return dict(panel=p,n=len(ids),sha256=sha(src),inputs=sha(panelpath(p)),
           nsteps=sum(float(index[k]['m_equivalent_steps']) for k in ids),first=ids[0],last=ids[-1])
    assert all(k in bank for k in keys)
    merged=part(PAIR,keys)
    parts=[]
    for q in old:
        p=q['panel']
        if p in touched:
            remain=[k for k in bank if prior[k]['panel']==p]
            assert len(remain)>0
            parts.append(part(p+'_rest',remain))
        else:parts.append(q)
        if p==PEAK:parts.append(merged)
    assert len(parts)==17 and sum(int(q['n']) for q in parts)==949
    for q in parts:assert sum(k['panel']==q['panel'] for k in prior.values())==int(q['n'])
    assert abs(sum(float(r['nsteps']) for r in old)-sum(float(r['nsteps']) for r in parts))<1e-5
    table(REV/'tasks.csv',prior.values());table(REV/'dispatch.csv',parts)
    return sorted(touched)
def stage():
    if SRC.exists():
        print('Protocol frozen',sha(SRC));return
    REV.mkdir(parents=True,exist_ok=True)
    g={};paths={};hashes={}
    for b in ('O1','O2'):
        paths[b]=bp.O/b/'routes_ramp.json';hashes[b]=sha(paths[b]);g[b]=bp.sp.routes(paths[b])
        assert len(g[b])==1024
    seq={(q['board'],int(q['route_id'])):q for q in read(B/'reference_audit/sequences.csv') if q['board'] in g}
    roster={int(q['route_id']):q for q in read(D/'routes.csv')}
    tasks={q['id']:q for q in read(D/'tasks.csv')};previous={}
    for q in read(P/'dispatcher_costs.csv'):
        if q['category']=='whole' and q['tier']=='M':
            a=load(R/q['cwd']/'case.json')
            assert a['reference']=='bpm_ruler_route_M'
            previous[a['design_sha256']]=(a['id'],q['cwd'])
    rows=[];new=[];peak=[];plan=[];cache={}
    for i in range(1,1025):
        x,y=g['O1'][i-1],g['O2'][i-1]
        assert x['route_id']==y['route_id']==i
        assert uid(x)==seq['O1',i]['geometry_sha'] and uid(y)==seq['O2',i]['geometry_sha']==roster[i]['geometry_sha256']
        same=uid(x)==uid(y)
        assert same==(seq['O1',i]['seq_key']==seq['O2',i]['seq_key'])
        k=roster[i]['task_id'];old=tasks[k]
        if same:
            assert x==y and seq['O1',i]['length_um']==seq['O2',i]['length_um']
            # The isolated solver is deterministic under this shared physical input and reference.
            # Establish input equality from geometry bytes, sequence bytes, and the certified O2 deck.
            rows.append(dict(route_id=i,common=True,O1_geometry=uid(x),O2_geometry=uid(y),
                    O1_sequence=seq['O1',i]['seq_key'],O2_sequence=seq['O2',i]['seq_key'],
                    O1_task=k,O2_task=k,O1_deck=old['design_sha256'],O2_deck=old['design_sha256'],
                    O1_um=seq['O1',i]['length_um'],O2_um=seq['O2',i]['length_um'],dlength_um=0.))
            continue
        item={}
        for board,z in [('O1',x),('O2',y)]:
            arc,details=bp.from_geom(board,i,z,paths[board],hashes[board])
            a=seq[board,i]
            assert uid(arc)==a['seq_key'] and abs(float(a['length_um'])-sum(t[0] for t in arc))<1.e-7
            name=board+'_'+str(i);raw=bp.frame(name,arc,'M');h=bp.digest(raw['design'])
            if h in previous:
                label,cwd=previous[h]
                deck=load(R/cwd/'case.json')
                assert deck['design_sha256']==h and deck['sequence_sha256']==a['seq_key']
                assert deck['settings']==raw['settings'] and sha(R/cwd/'design.ind')==h
                if board=='O2':
                    assert label==k
                    if old['panel'] not in (PEAK,'previous'):peak.append(k)
                origin='registered_or_frozen'
            else:
                assert board=='O1' and i!=610
                priority=round(float(old['priority'])+.000025,8)
                details.update(contrast='O2 minus O1',peer=k,source_protocol=sha(PLAN))
                j=bp.normal_case(B,'whole',name,'M',arc,priority,refid='bpm_ruler_route_M',details=details,raw=raw)
                label=j['id'];cwd=j['cwd'];deck=check_case(j,cache)
                assert deck['design_sha256']==h and deck['sequence_sha256']==a['seq_key']
                new.append(j);origin='added_O1'
                previous[h]=(label,cwd)
            assert uid(deck['basis_sha256'])==old['basis_sha256'] and uid(deck['cmd'])==load(PLAN)['command_sha256']
            item[board]=dict(board=board,route_id=i,task_id=label,source=origin,peer=None,cwd=cwd,
                 deck=h,case_sha=sha(R/cwd/'case.json'),sequence=a['seq_key'],geometry=uid(z),grid='M',
                 length_um=a['length_um'],ruler=deck['reference'],propagation_db=float(a['length_um'])*.000005,
                 m_steps=math.ceil(float(a['length_um'])+200)+1)
        left,right=item['O2'],item['O1']
        left['peer']=right['task_id'];right['peer']=left['task_id']
        plan.extend([left,right])
        rows.append(dict(route_id=i,common=False,O1_geometry=uid(x),O2_geometry=uid(y),O1_sequence=right['sequence'],O2_sequence=left['sequence'],
               O1_task=right['task_id'],O2_task=left['task_id'],O1_deck=right['deck'],O2_deck=left['deck'],
               O1_um=right['length_um'],O2_um=left['length_um'],dlength_um=float(left['length_um'])-float(right['length_um'])))
    assert sum(q['common'] for q in rows)==1012 and len(plan)==len({q['deck'] for q in plan})==24
    assert len(new)==11 and len(set(peak))==len(peak)==10
    with sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').as_uri()+'?mode=ro',uri=True,timeout=10) as db:
        known={k for k, in db.execute("select id from jobs where id glob 'bpm_whole_*'")}
    assert not set(peak)&known and not {j['id'] for j in new}&known
    bp.archive_panel(B,LEFT,new)
    table(REV/'plan.csv',plan);table(REV/'mapping.csv',rows)
    touched=split(peak)
    changed=[r['route_id'] for r in rows if not r['common']]
    save(SRC,dict(source=sha(PLAN),created=time.time(),script=sha(Path(__file__)),geom_sources=hashes,
        plan=sha(REV/'plan.csv'),mapping=sha(REV/'mapping.csv'),dispatch=sha(REV/'dispatch.csv'),
        tasks=sha(REV/'tasks.csv'),touched=touched,source_O1=sha(B/(LEFT+'.pending.jsonl')),
        n_geometries=1024,unchanged=1012,changed=changed,changed_unchanged_length=[r['route_id'] for r in rows if not r['common'] and abs(r['dlength_um'])<1.e-7],
        new_cases=[v['id'] for v in new],prior_frozen_activated=peak,reference='bpm_ruler_route_M',
        total_added_m_steps=sum(t['m_steps'] for t in plan if t['source']=='added_O1'),
        mean_propagation_delta_db=math.fsum(x['dlength_um'] for x in rows)*.000005/1024,
        sign='O2 minus O1',rule='Equal weighting of the 1024 isolated route losses in dB. Only identical geometry, marked arc sequence and physical length cancel. Do not infer mean linear power, board maximum or a joint electromagnetic result from cancelled routes.',
        scope='RSoft 2026 BeamPROP scalar nominal M at 1.31 um, 0.25 um transverse pitch, 1 um maximum longitudinal step. Common reference sampled at each recorded plane. Retain excess, geometric propagation and both readings separately.'))
    print('changed',changed,'new O1',len(new),'retained O2',len(peak))
def activate():
    from O2_progress import update
    from aggregate import native
    update(native())
    meta=load(SRC)
    assert sha(REV/'mapping.csv')==meta['mapping'] and sha(B/(PAIR+'.queue.jsonl'))==next(q['sha256'] for q in read(REV/'dispatch.csv') if q['panel']==PAIR)
    pending=B/(LEFT+'.pending.jsonl');dst=B/(LEFT+'.queue.jsonl')
    if not dst.exists():
        assert sha(pending)==meta['source_O1'] and (REV/'installed.json').exists()
        pending.replace(dst)
    assert sha(dst)==meta['source_O1']
    import dispatcher_costs
    dispatcher_costs.gather()
if __name__=='__main__':
    if '--prepare' in sys.argv:stage()
    if '--activate' in sys.argv:activate()
