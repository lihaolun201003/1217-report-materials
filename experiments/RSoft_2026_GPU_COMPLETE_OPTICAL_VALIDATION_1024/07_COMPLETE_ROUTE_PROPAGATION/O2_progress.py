"""Checked release of the low-priority O2 M-grid reserve and explicit exact-deck alias ledger."""
from pathlib import Path
import sys,os,json,time,sqlite3,shutil,math
B=Path(__file__).resolve().parent
R=B.parent;P=R/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import read,load,sha,table,save
from collections import Counter
def state_map():
    with sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').resolve().as_uri()+'?mode=ro',uri=True,timeout=10) as db:
        return dict(db.execute("select id,state from jobs where id glob 'bpm_whole_*' or id='bpm_ruler_route_M'"))
def phase_status(stage,task,states,checked):
    if task in checked:return 'REVIEWED'
    if task in states:return states[task]
    return 'RESERVE' if stage=='reserve' else 'PENDING_REGISTRATION'
def release(entries,states,gate):
    if (B/'resume_O2/protocol.json').is_file():
        import O2_batches
        return O2_batches.release(entries,states,gate)
    active_refs=states.get('bpm_ruler_route_M')=='COMPLETED' and gate['reference_usable']
    subset={q['task_id'] for q in entries if q['stage']=='selection'}
    terminal={'COMPLETED','FAILED','BLOCKED'}
    waiting=[k for k in subset if states.get(k) not in terminal]
    panel=read(B/'O2_reserve.csv')
    active=[r for r in panel if (B/(r['panel']+'.queue.jsonl')).exists()]
    remaining=[r for r in panel if (B/(r['panel']+'.reserve.jsonl')).exists()]
    assert len(active)+len(remaining)==len(panel)
    free=shutil.disk_usage(str(R)).free
    stage='no_pending_panels'
    cut=None
    if remaining:
        if not active_refs or waiting:
            stage='priority_sample_or_reference_pending'
        elif gate['awaiting_finished_readout']:
            stage='priority_sample_readout_pending'
        else:
            # Keep at least one panel in flight while avoiding a large pending queue.
            current=[q['id'] for r in active for q in read(B/(r['panel']+'_index.csv'))]
            running=[k for k in current if states.get(k) not in terminal]
            nxt=remaining[0];stem=nxt['panel']
            needed=40*2**30+int(float(nxt['nsteps'])*200)+len(running)*36*1024*1024
            if len(running)>20:stage='prior_reserve_block_active'
            elif free<=needed:stage='insufficient_output_headroom'
            else:
                src=B/(stem+'.reserve.jsonl');dst=B/(stem+'.queue.jsonl')
                assert sha(src)==nxt['sha256'] and sha(B/(stem+'_index.csv'))==nxt['inputs']
                assert not dst.exists()
                src.replace(dst)
                cut=stem;stage='panel_released'
                active.append(nxt);remaining=remaining[1:]
    rec=dict(phase=stage,priority_jobs=len(subset),waiting=len(waiting),released_panels=len(active),pending_panels=len(remaining),
        pending_tasks=sum(int(r['n']) for r in remaining),last_release=cut,reference_ready=active_refs,
        disk_free_GiB=round(free/2**30,2),failed_sample_ids=[k for k in subset if states.get(k)=='FAILED'],
        readout_received=gate['primary_readouts'],readout_both_pass=gate['primary_both_pass'],
        awaiting_finished_readout=gate['awaiting_finished_readout'])
    save(B/'O2_release_status.json',rec)
    if cut:
        with (B/'O2_release_history.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(dict(epoch=time.time(),**rec))+'\n')
        for file in [P/'dispatcher_costs.csv',P/'dispatcher_panels.csv']:
            if not file.exists():continue
            records=read(file)
            for q in records:
                if q['source'].endswith('/'+cut+'.reserve.jsonl'):
                    q['source']=q['source'].replace('.reserve.', '.queue.')
                    q['stage']='READY'
            table(file,records)
    return rec
def update(native):
    if not (B/'O2_reserve.csv').is_file():return
    rows=read(B/'O2_route_inventory.csv')
    assert len(rows)==1024 and len({q['route_id'] for q in rows})==1024
    states=state_map()
    import sample_review
    gate=sample_review.review(rows,native,states)
    release(rows,states,gate)
    checked={a['id']:a for a in native if a['group']=='whole' and a['tier']=='M'}
    overview=[];evidence=[]
    for q in sorted(rows,key=lambda p:int(p['route_id'])):
        task=q['task_id']
        status=phase_status(q['stage'],task,states,checked)
        first=checked.get(task)
        eq=task=='bpm_whole_O2_'+q['route_id']+'_M'
        current=dict(route_id=q['route_id'],task_id=task,stage=q['stage'],selection_reason=q['reason'],process=status,
            observed=bool(first),canonical_case=eq,route_hash=q['route_hash'],design_sha256=q['design_sha256'],
            length_mm=q['length_mm'],native_readout_status=first.get('status') if first else None,
            evidence=first.get('evidence_path') if first else None)
        if first:
            assert q['design_sha256']==first['input_sha256']
            assert abs(float(first['length_mm'])-float(q['length_mm']))<1.e-8
            meta=load(R/first['path']/'case.json')
            original=meta['details']['route_sha256']
            geom_same=q['route_hash']==original
            seq_same=first['sequence_sha256']==q['sequence_sha256']
            alias='direct' if eq else 'same_3D_geometry' if geom_same else 'same_sequence' if seq_same else 'same_BeamPROP_deck_only'
            current.update(support=alias,source_board=first['board'],source_route=first['route_id'],source_geometry_sha256=original)
            assert first['reference']=='bpm_ruler_route_M'
            for sc in ('fund','guided'):
                d=float(first[sc+'_db']);loss=d+.005*float(q['length_mm'])
                current.update({sc+'_excess_db':d,sc+'_plus_alpha_db':loss})
                evidence.append(dict(route_id=q['route_id'],scope=sc,task_id=task,support=alias,
                    status=first['status'],continuous_db=d,native_plus_propagation_db=loss,
                    v3_sum_db=q['v3_'+sc+'_loss_db'],difference_db=loss-float(q['v3_'+sc+'_loss_db']),
                    near_sources=q['near_sources'],monitor_sha256=first['monitor_sha256'],evidence=first['evidence_path']))
        overview.append(current)
    table(B/'O2_native_coverage.csv',overview)
    table(B/'O2_measured_routes.csv',evidence)
    save(B/'O2_progress.json',dict(geometries=len(rows),unique_decks=len({q['design_sha256'] for q in rows}),
      reviewed_routes=sum(q['observed'] for q in overview),reviewed_independent_jobs=len({q['task_id'] for q in overview if q['observed']}),
      primary_sample=sum(q['stage']=='selection' for q in overview),
      measured_primary=sum(q['stage']=='selection' and q['observed'] for q in overview),
      counter=dict(Counter(q['process'] for q in overview)),
      support=dict(Counter(q['support'] for q in overview if q['observed']))))
if __name__=='__main__':
    sys.path.insert(0,str(P));from aggregate import native
    update(native())
