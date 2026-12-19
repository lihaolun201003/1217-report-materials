"""Create immutable grouping and prerequisite lists for the 20 by 10 historical local process matrix."""
import sys,os,csv,collections,json
from prepare_migration import S,V,P,R,sha,queue
sys.dont_write_bytecode=True
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import save,read,load,table
D=V/'12_robustness';LAST=D/'board'
def make():
    old=read(LAST/'process_coverage.csv')
    assert len(old)==200
    lookup={(q['scenario'],q['name']):q for q in read(P/'numeric_schedule.csv') if q['family'] in ('process_3d','process_planar')}
    assert len(lookup)==439+4418
    plans=collections.defaultdict(list);path=P/'process';path.mkdir(exist_ok=True)
    for q in old:
        tags=set(json.loads(q['missing_ids']))
        op=q['scenario'];tag=q['board']
        if tags:
            key='restore_'+op+('_primary' if tag in ('O1','O2','O3','O6') else '_others')
        else:key='reproduce_81'
        plans[key].append(dict(board=tag,scenario=op,missing=sorted(tags)))
    signs={f.relative_to(V).as_posix():sha(f) for f in [D/'planar_response.csv.gz',D/'change_in_blocks.csv',
        D/'excluded.csv',V/'03_real_geometry_simulations/planar_blocks.csv',LAST/'process_coverage.csv',LAST/'process_board_summary.csv',
        *[V/'scripts'/s for s in ['frozen_fab.py','engineer.py','board.py','process_stress.py']]]}
    ledger=[];specs=[]
    for k,requested in sorted(plans.items()):
        complete=k=='reproduce_81'
        tag='fab_'+k
        folder=path/k;folder.mkdir(exist_ok=True)
        refs=sorted({(q['scenario'],n) for q in requested for n in q['missing']})
        dependencies=sorted({lookup[p]['id'] for p in refs})
        data=dict(task=tag,rows=requested,sources=signs,observations=[lookup[p] for p in refs])
        f=folder/'input.json'
        if f.exists():assert load(f)==data
        else:save(f,data)
        for r in requested:ledger.append(dict(task=tag,board=r['board'],scenario=r['scenario'],count_missing=len(r['missing']),predecessors=len(dependencies),cwd=folder.relative_to(R).as_posix()))
        specs.append(dict(id=tag,lane='post',cmd=['python','-B','../../process_worker.py'],
             cwd=folder.relative_to(R).as_posix(),expects=['verified.json','summary.csv','routes.csv.gz'],priority=6.35 if complete else 5.7,
             ram=460,threads=1,group='fab_budget',limit=1,timeout=7200,deps=dependencies))
    assert len(ledger)==200 and sum(not r['count_missing'] for r in ledger)==81
    table(P/'process_schedule.csv',ledger)
    queue(P/'48_local_process.queue.jsonl',specs)
    print(len(specs),'groups for',len(ledger),'boards x scenarios')
if __name__=='__main__':make()
