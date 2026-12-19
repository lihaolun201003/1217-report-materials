"""Freeze the representative O2 sample and a deterministic full-board extension.
No optical solver is launched by this module.
"""
from pathlib import Path
import sys,random
B=Path(__file__).resolve().parent;R=B.parent;P=R/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(P))
from bpm_plan import *
GEOM=O/'O2/routes_ramp.json'
NEAR=R/'11_BOARD_EVALUATION/jobs/matrix_O2/receivers.csv'
MULTI=R/'11_BOARD_EVALUATION/jobs/class_O2/examples.csv'
SEED=13101024
def selection():
    budget=cread(B/'frozen_route_budgets.csv')
    rows={int(r['route_id']):r for r in budget if r['board']=='O2' and r['scope']=='fund'}
    guided={int(r['route_id']):r for r in budget if r['board']=='O2' and r['scope']=='guided'}
    near={int(r['receiver']):r for r in cread(NEAR)}
    multiple=[r for r in cread(MULTI) if r['board']=='O2' and float(r['screen_um'])==100.]
    related=defaultdict(int)
    for r in multiple:
        i=int(r['central_guide'])
        related[i]=max(related[i],int(r['different_neighbours']))
    assert len(rows)==len(guided)==len(near)==1024 and rows.keys()==near.keys()
    assert all(rows[i]['route_hash']==guided[i]['route_hash']==near[i]['route_hash'] for i in rows)
    m=defaultdict(list)
    def keep(i,k):m[i].append(k)
    for i in [178,391,323,197,741,713,387,396]:keep(i,'target_pair_member')
    for i in [209,421,833,974]:keep(i,'critical_budget_element')
    for r in (rows,guided):
        sc=r[1]['scope']
        quantile=np.quantile([float(x['total_db']) for x in r.values()],.95)
        keep(max(r,key=lambda i:float(r[i]['total_db'])),'max_'+sc)
        keep(min(r,key=lambda i:abs(float(r[i]['total_db'])-quantile)),'p95_'+sc)
    keep(max(rows,key=lambda i:float(rows[i]['length_mm'])),'longest')
    for key in ('lifts','spatial_parts'):
        top=max(int(r[key]) for r in rows.values())
        for i in list(m):
            if int(rows[i][key])==top:keep(i,'max_'+key)
        if not any('max_'+key in kinds for kinds in m.values()):
            keep(max(rows,key=lambda i:(int(rows[i][key]),float(rows[i]['total_db']))),'max_'+key)
    keep(max(near,key=lambda i:int(near[i]['near_sources'])),'max_near_sources')
    keep(max(near,key=lambda i:float(near[i]['stress_1pct_rx_db'])),'max_one_percent_stress')
    keep(min(related,key=lambda i:(-related[i],i)),'max_simultaneous_100um')
    rng=random.Random(SEED)
    order=sorted(rows,key=lambda i:(float(rows[i]['length_mm']),i))
    for j in range(4):
        candidates=[i for i in order[j*256:(j+1)*256] if i not in m]
        keep(rng.choice(candidates),'stratified_length_Q'+str(j+1))
    # Protect the geometry and selection record from subsequent optical changes.
    reserve=[i for i in rows if i not in m];rng.shuffle(reserve)
    ranking=list(m)+reserve
    frozen=[]
    for rank,i in enumerate(ranking):
        x=rows[i];y=guided[i];u=near[i]
        frozen.append(dict(route_id=i,rank=rank+1,stage='selection' if i in m else 'reserve',
           reason=' '.join(m[i]) if i in m else 'seeded_full_board',route_hash=x['route_hash'],
           length_mm=x['length_mm'],lifts=x['lifts'],spatial_parts=x['spatial_parts'],v3_fund_loss_db=x['total_db'],
           v3_guided_loss_db=y['total_db'],near_sources=u['near_sources'],concurrent_100um_example=related.get(i),
           pressure_1pct_db=u['stress_1pct_rx_db'],route_hash_near=u['route_hash']))
    assert len(frozen)==1024 and len({q['route_id'] for q in frozen})==1024
    return frozen
def make():
    # Already frozen and partitioned. Never recreate 03 and 14 on a resumed run.
    if (B/'resume_O2/protocol.json').exists():
        frozen=jread(B/'resume_O2/protocol.json')
        assert sha(B/'O2_route_inventory.csv')==frozen['inventory']
        assert sha(B/'resume_O2/dispatch.csv')==frozen['dispatch']
        assert sha(GEOM)==jread(B/'O2_selection_lock.json')['routes']
        print('Full board frozen. Use resume_O2/dispatch.csv and O2_progress.py for registered tasks.')
        return
    selectionfile=B/'O2_selection.csv';lockfile=B/'O2_selection_lock.json'
    if not selectionfile.exists():
        rows=selection()
        cwrite(selectionfile,rows)
        jwrite(lockfile,dict(sha256=sha(selectionfile),routes=sha(GEOM),nominal=sha(B/'frozen_route_budgets.csv'),
             sources=sha(NEAR),concurrent=sha(MULTI),seed=SEED))
    lock=jread(lockfile);assert sha(selectionfile)==lock['sha256'] and sha(GEOM)==lock['routes']
    ordered=cread(selectionfile)
    routes=sp.routes(GEOM);digestfile=sha(GEOM)
    present={}
    for ix in list(B.glob('*_index.csv')):
        if ix.name.startswith(('50_','51_')):continue
        for r in cread(ix):
            if r['category']!='whole' or r['tier']!='M':continue
            present[r['design_sha256']]=r['id']
    selected=[];reserve=[];ledger=[];index={}
    for q in ordered:
        i=int(q['route_id']);r=routes[i-1]
        assert i==r['route_id'] and uid(r)==q['route_hash']
        seq,g=from_geom('O2',i,r,GEOM,digestfile)
        assert abs(g['stats']['length_mm']-float(q['length_mm']))<1.e-7
        assert sum(p[0] for p in seq)<211025.
        name=f'O2_{i}'
        cert=frame(name,seq,'M')
        h=digest(cert['design'])
        chosen=q['stage']=='selection'
        if h in present:
            job=present[h];link='existing_or_exact_deck'
        else:
            pri=(69. if chosen else 99.)+int(q['rank'])*.00025
            g.update(sampling=q['reason'],selection_sha=lock['sha256'])
            item=normal_case(B,'whole',name,'M',seq,pri,refid='bpm_ruler_route_M',
                 details=g,raw=cert)
            job=item['id'];link='new'
            present[h]=job
            if chosen:selected.append(item)
            else:reserve.append(item)
        ledger.append(dict(**q,task_id=job,link=link,sequence_sha256=uid(seq),design_sha256=h))
        if len(ledger)%128==0:print('validated O2',len(ledger),flush=True)
    cwrite(B/'O2_route_inventory.csv',ledger)
    archive_panel(B,'50_O2_priority',selected)
    # Expose one sample panel now. Each later panel stays inert until the first cohort
    # has been reviewed and output headroom has been checked.
    p=B/'50_O2_priority.pending.jsonl'
    if p.exists():p.replace(B/'50_O2_priority.queue.jsonl')
    summary=[]
    for j in range(0,len(reserve),64):
        batch=reserve[j:j+64];stem='51_O2_'+str(1+j//64).zfill(2)
        active=B/(stem+'.queue.jsonl');future=B/(stem+'.reserve.jsonl')
        if not active.exists() and not future.exists():
            archive_panel(B,stem,batch)
            (B/(stem+'.pending.jsonl')).replace(future)
        file=active if active.exists() else future
        summary.append(dict(panel=stem,n=len(batch),sha256=sha(file),inputs=sha(B/(stem+'_index.csv')),
           nsteps=sum(float(x['m_equivalent_steps']) for x in cread(B/(stem+'_index.csv'))),
           first=batch[0]['id'],last=batch[-1]['id']))
    cwrite(B/'O2_reserve.csv',summary)
    print('scheduled sample',len(selected),'reserve',len(reserve),'aliases',1024-len(selected)-len(reserve))
if __name__=='__main__':make()
