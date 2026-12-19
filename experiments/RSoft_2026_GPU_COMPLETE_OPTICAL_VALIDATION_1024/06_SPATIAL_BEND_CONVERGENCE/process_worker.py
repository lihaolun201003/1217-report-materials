"""Post-processing only. Apply measured independent M-grid fabrication shifts to exact route recipes."""
import sys,os,csv,json,math,gzip,collections
from pathlib import Path
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
sys.dont_write_bytecode=True
from prepare_migration import S,V,P,R,sha
sys.path.insert(0,str(V/'scripts'))
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import save,table,read,load
import frozen_fab as model
def materialize(new,missing,changed):
    checkpoints={}
    for item in new:
        d=(R/item['raw_path']).parent
        if d not in checkpoints:
            task=load(d/'task.json')
            assert task['state']=='COMPLETED' and task['outputs']['complete.json']==sha(d/'complete.json')
            checkpoints[d]={q['key']:q for q in load(d/'complete.json')['items']}
        p=R/item['raw_path'];record=checkpoints[d][item['key']]
        assert record['path']==p.name and sha(p)==record['sha256']
        data=load(p);assert data['verified'] and data['scenario']==item['scenario'] and data['key']==item['key']
        key=(item['scenario'],item['name'])
        assert key in missing and key not in changed
        values=data['values'][item['name']]
        assert len(values)==2 and all(math.isfinite(w) for w in values)
        changed[key]=tuple(values);missing.remove(key)
def run():
    d=Path.cwd().resolve()
    assert d.is_relative_to(P/'process')
    # read_available writes a coverage ledger only. Redirect that ledger within this run.
    model.DEST=d
    assert model.read_available.__globals__['DEST']==d
    plan=load(d/'input.json')
    assert all(sha(V/f)==h for f,h in plan['sources'].items())
    accepted=model.require_accepted()
    geo,design=model.geometry()
    nominal,changed,missing=model.read_available()
    assert len(missing)==4418+439
    materialize(plan['observations'],missing,changed)
    names=sorted({x['board'] for x in plan['rows']})
    lib,sets=model.selected(names)
    reference={(a['board'],a['scenario'],a['scope']):a for a in read(V/'12_robustness/board/process_board_summary.csv')}
    summaries=[];checks=[];total=0;maxerror=0.;prev={}
    tmp=d/'routes.temporary.csv.gz'
    with gzip.open(tmp,'wt',encoding='utf-8-sig',newline='',compresslevel=4) as fp:
        writer=None
        for req in plan['rows']:
            tag=req['board'];scenario=req['scenario']
            block=[]
            for q in sets[tag]:
                h=q['route_hash'];z=lib[h]
                assert q['route_id']==z['route_id']
                keys=sum((list(g) for g in model.groups(z)),[])
                assert all((scenario,k) not in missing for k in keys)
                trial=model.compute(z,scenario,geo,design,nominal,changed)
                for u in trial:
                    sc=u['scope'];key=h,sc
                    if key not in prev:prev[key]=model.budget(z,sc)['total_db']
                    x=prev[key]
                    row=dict(board=tag,**u,nominal_v3_db=x,v3_plus_delta_db=x+u['change_M_db'])
                    if writer is None:
                        writer=csv.DictWriter(fp,fieldnames=list(row));writer.writeheader()
                    writer.writerow(row);block.append(row)
                    total+=1
            assert len(block)==2048
            summary=model.summary(block)
            assert len(summary)==2
            for item in summary:
                old=reference.get((tag,scenario,item['scope']))
                if old:
                    assert not req['missing']
                    gaps={name:abs(float(item[name])-float(v)) for name,v in old.items() if name not in ('board','scope','scenario')}
                    err=max(gaps.values())
                    maxerror=max(err,maxerror)
                    assert err<1.e-8,(tag,scenario,item['scope'],max(gaps,key=gaps.get),err)
                    checks.append(dict(board=tag,scenario=scenario,scope=item['scope'],n_equal=len(gaps),max_abs_error=err))
                else:
                    assert req['missing']
                summaries.append(dict(**item,previously_reported=bool(old),n_recovered_inputs=len(req['missing']),
                    source='independent_local_scalar_M',scientific_status='PARTIALLY_VALIDATED',v3_change_is_scenario=True))
            print(tag,scenario,'verified',flush=True)
    tmp.replace(d/'routes.csv.gz')
    table(d/'summary.csv',summaries)
    if checks:table(d/'crosschecks.csv',checks)
    save(d/'verified.json',dict(task=plan['task'],inputs=sha(d/'input.json'),worker_sha=sha(Path(__file__)),materials_verified=bool(accepted),
        observations=len(plan['observations']),legacy_checks=len(checks),largest_replay_difference=maxerror,
        rows=total,board_scenarios=len(summaries)//2,summary_sha=sha(d/'summary.csv'),routes_sha=sha(d/'routes.csv.gz')))
if __name__=='__main__':run()
