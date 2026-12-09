import argparse, shutil, subprocess, time
from study import *
AUDIT=ROOT/'00_baseline_audit'
def git(repo,*args):
    return subprocess.check_output(['git','-C',str(repo),*args])
def run(replay=False):
    if replay or not (REPLAY/'board_comparison.csv').exists():
        REPLAY.mkdir(exist_ok=True)
        historical.HERE=REPLAY
        historical.evaluate()
        for filename in ('event_model_overlay.csv','route_budgets.csv'):
            target=REPLAY/filename
            compressed=target.with_suffix('.csv.gz')
            if compressed.is_file():
                with gzip.open(compressed,'rb') as source, target.open('wb') as output:
                    shutil.copyfileobj(source,output)
                compressed.unlink()
    records=[]
    for label,repo,rev in [('1217',REPO,'a1577233'),('1130',OLD,'8c753955'),('1109',PROJECT/'work/11.9-second-report-all-work','833a009b')]:
        (AUDIT/(label+'_tree.txt')).write_bytes(git(repo,'-c','core.quotepath=false','ls-tree','-rl',rev))
        (AUDIT/(label+'_README.md')).write_bytes(git(repo,'show',rev+':README.md'))
    replay={r['scheme']:r for r in rows(REPLAY/'board_comparison.csv') if r['scope']=='fund' and r['variant']=='v2_candidate_hybrid'}
    for info in evidence():
        name=info['scheme']
        base=OLD if info['repository']=='1130' else REPO
        dest=geom_path(name)
        dest.parent.mkdir(exist_ok=True)
        for loc,has in [('routes_source','routes_sha256'),('count_source','count_source_sha256')]:
            source=base/info[loc]
            data=source.read_bytes() if source.is_file() else b''
            if hashlib.sha256(data).hexdigest()!=info[has]:
                data=git(base,'show',info['commit']+':'+info[loc])
            assert hashlib.sha256(data).hexdigest()==info[has]
            (dest.parent/source.name).write_bytes(data)
            records.append(dict(role=name+' '+loc,path=str(source),commit=info['commit'],sha256=info[has]))
        route_list=read(dest)['routes']
        assert sorted(int(r['route_id']) for r in route_list)==list(range(1,1025))
        budget,events=full_board(route_list,name)
        report=summary(budget,events)
        assert report['events']==int(info['crossings'])
        for k in ['mean_db','p95_db','max_db','median_db','p99_db']:
            assert abs(report[k]-float(replay[name][k]))<2e-6,(name,k,report[k],replay[name][k])
        np.save(dest.parent/'budget.npy',budget)
        table(dest.parent/'crossing_events.csv',events)
        save(dest.parent/'raw_replay.json',report)
        print(name,report['mean_db'],report['events'],flush=True)
    g4=read(geom_path('G4').parent/'raw_replay.json')
    assert all(abs(g4[k]-ref)<tol for k,ref,tol in [('propagation_db',.7646,.00005),('lift_db',.1516,.00005),('crossing_db',.1344,.00005),('planar_db',.0000117,5e-8)])
    for path in [*FROZEN.glob('*.json'),FROZEN/'assignment_1024.csv',VAR/'experiment_config.json',VAR/'04_validation/validate_candidate.py',*list((ANGLE/'09_curve_fitting').glob('*.*')),*db.MODEL_FILE.parents[1].glob('10_optical_database/*/*.*'),historical.FROZEN.parent/'api/optical_model.py',ANGLE/'11_board_evaluation/evaluate_frozen_boards.py',*P4.glob('*geometry*.py'),*list((historical.FROZEN.parent/'optical_database').glob('*.*'))]:
        if path.is_file(): records.append(dict(role='model/geometry/contract',path=str(path),sha256=sha(path)))
    table(AUDIT/'input_sha256.csv',records)
    save(AUDIT/'gate.json',dict(passed=True,raw_geometry_boards=5,raw_geometry_routes=5120,mean_tolerance_db=2e-6,replay_sha256=sha(REPLAY/'board_comparison.csv')))
if __name__=='__main__':
    run('--replay' in sys.argv)

