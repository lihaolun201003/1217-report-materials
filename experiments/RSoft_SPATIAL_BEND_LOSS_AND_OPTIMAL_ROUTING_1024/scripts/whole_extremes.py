"""Targeted, preregistered follow-up to the first 26 full-route observations.
Select the largest M/F/U spread using *predictions*, not later native data.
Reuse M/F straight references and prior 610 runs. Keep data separate from the
model-fit and the two earlier locked endpoint tests, including their counts.
"""
from study_jobs import *
import native_queue as nq
from collections import defaultdict
from postbeam import read_monitor,compare,powers,ME
from sem_routes import load
import gzip
A=ROOT/'07_loss_model_fitting/propagator/full_route/variable_reference'
O=ME/'whole'/'extremes'
LOCK=O/'commitment.json'
LABEL='whole_extremes'
def challenge():
    O.mkdir(exist_ok=True,parents=True)
    p=A/'coherent_paths.csv.gz'
    assert sha(p)==jread(A/'model.json')['sha256']
    with gzip.open(p,'rt') as f:db={v['seq_key']:v for v in csv.DictReader(f)}
    geom=load('Z1778')
    spread=[];stats=[]
    for s in ['fund','guided']:
        x=np.array([[float(db[row['seq_key']][t+'_'+s+'_db'])+.005*row['length_mm'] for t in 'MFU'] for row in geom])
        assert x.shape==(1024,3)
        diff=np.ptp(x,axis=1)
        i=1+int(np.argmax(diff))
        assert i==118 and (s!='fund' or np.argmax(x,axis=0).tolist()==[609]*3)
        stats.append(dict(board='Z1778',scope=s,n=1024,over_005=int(sum(diff>.005)),over_05=int(sum(diff>.05)),
            median_db=np.median(diff),p95_db=np.quantile(diff,.95),maximum_db=diff.max(),max_route=i))
        for j,g in enumerate(geom):
            assert int(g['id'])==j+1
            spread.append(dict(board='Z1778',route_id=j+1,scope=s,length_mm=g['length_mm'],route_sha=g['route_hash'],sequence_sha=g['seq_key'],
                           M_db=x[j,0],F_db=x[j,1],U_db=x[j,2],range_db=diff[j]))
    cwrite(O/'screen.csv',spread);cwrite(O/'spread.csv',stats)
    cases={i:geom[i-1] for i in [118,610]}
    for k in 'MFU':CONFIGS['extreme'+k]=CONFIGS[k]
    jobname=lambda i:f'LZ1778_{i}'
    jobs=matched_panel({jobname(i):g['sequence'] for i,g in cases.items()},'extremeU',kind='whole_extreme')
    jobs.insert(1,job(jobname(118),cases[118]['sequence'],'extremeM',kind='whole_extreme'))
    jobs.append(job(jobname(118),cases[118]['sequence'],'extremeF',kind='whole_extreme'))
    for a in jobs:
        assert a['settings']['length_um']<212000 and len(a['sequence'])<=16
    declaration=dict(select='argmax predicted M/F/U spread and worst M/F/U fundamental on Z1778 only',
       development='610 M native already inspected. Stress selection, no new independent model training.',
       input_predictions=sha(p),screen_sha256=sha(O/'screen.csv'),designs=uid(jobs),
       new_designs=[dict(name=r['name'],tier=r['tier'],design_sha256=sha(r['design'].encode('ascii'))) for r in jobs],
       reuse=['historyM and historyF 610', 'historyM and historyF common straight'],
       device_predictions=[v for v in spread if v['route_id'] in cases])
    if not LOCK.is_file():
        assert not any((S/'extremes').glob('*/*/*/attempt-*/execution.json'))
        jwrite(LOCK,dict(utc=utc(),commitment=declaration))
    assert jread(LOCK)['commitment']==declaration
    print(utc(),'registered',len(jobs),'jobs',round(sum(v['settings']['length_um']/v['settings']['dz']*(.25/v['settings']['dx']*v['settings']['pad']/24)**2 for v in jobs)/1.e6,3),'M equivalent metres',flush=True)
    return jobs,cases
def locate(name,t):
    base=S/('beam_mode' if t.startswith('history') else 'extremes')
    files=list((base/name/t).glob('*/success.json'))
    if not files:return None
    p,=files
    folder=p.parent/jread(p)['attempt']
    meta=jread(folder/'execution.json');a=jread(p.parent/'input.json')
    assert meta['success'] and meta['rc']==0 and a['name']==name and a['tier']==t
    assert meta['design_sha256']==sha(folder/'design.ind')==sha(a['design'].encode('ascii'))
    assert all(sha(folder/u)==meta['outputs'][u] for u in ['out.mon','out.fld'])
    return folder,meta,a
def collect(cases,strict):
    from history_report import route_bundle
    cp=jread(LOCK);out=[];cuts=[]
    pred={(r['route_id'],r['scope']):r for r in cp['commitment']['device_predictions']}
    board=routes(BOARDS['Z1778'])
    for t in 'MFU':
        rs='extremeU' if t=='U' else 'history'+t
        ref=locate('A',rs)
        for i,g in cases.items():
            tier='extreme'+t if i==118 or t=='U' else rs
            dev=locate(f'LZ1778_{i}',tier)
            if not ref or not dev:
                if strict:raise KeyError((t,i))
                continue
            dr,tr,ar=ref;d,t0,a=dev
            if tier.startswith('extreme'):assert cp['utc']<t0['start_utc']
            assert a['sequence']==g['sequence']
            assert tr['solver_sha256']==t0['solver_sha256'] and tr['basis_sha256']==t0['basis_sha256']
            s=a['settings'];L=s['length_um']
            assert abs(L-200-g['length_mm']*1000)<1.e-6
            assert ar['ref'] and ar['settings']['length_um']>=L
            assert {k:v for k,v in ar['settings'].items() if k!='length_um'}=={k:v for k,v in s.items() if k!='length_um'}==CONFIGS[t]
            obs=compare(d,dr,100.,L,s['dz'])
            info=dict(path=d.relative_to(S).as_posix(),ref_path=dr.relative_to(S).as_posix(),monitor_sha256=t0['outputs']['out.mon'],
                 field_sha256=t0['outputs']['out.fld'],lead_um=100.,dz_um=s['dz'],tier=tier)
            if tier.startswith('extreme'):
                path,records=route_bundle(a,info,'Z1778',i,board[i-1])
                cuts+=records
            for ss in ['fund','guided']:
                y=obs[ss+'_db']+.005*g['length_mm'];x=pred[i,ss][t+'_db']
                out.append(dict(board='Z1778',route_id=i,scope=ss,grid=t,trigger='range' if i==118 else 'worst',
                          native_db=y,model_db=x,model_minus_native_db=x-y,with_propagation=True,
                          dx_um=s['dx'],pad_um=s['pad'],length_mm=g['length_mm'],input_fund=obs['input_fund'],
                          monitor_span_db=obs['monitor_shift_'+ss+'_db'],fraction_projection_delta_db=obs['normalized_shape_'+ss+'_db'],
                          ref_sha256=tr['outputs']['out.mon'],registered=cp['utc'],started=t0['start_utc'],finished=t0['end_utc'],**info))
                print(i,t,ss,round(y,6),round(x-y,6))
            read_monitor.cache_clear()
    if strict:
        assert len(out)==12
        cwrite(O/'validation.csv',out);cwrite(O/'interfaces.csv',cuts)
if __name__=='__main__':
    jobs,cases=challenge()
    if '--run' in sys.argv:
        # Never change the original queue's reference mapping.
        nq.NROOT=S/'extremes'
        q=S/'queues'/LABEL;q.mkdir(exist_ok=True,parents=True)
        if not (q/'limit.txt').exists():(q/'limit.txt').write_text('1')
        with (q/'lock').open('a+b') as f:
            if not f.tell():f.write(b'X');f.flush()
            f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            nq.run(jobs,LABEL,15)
    if '--check' in sys.argv or '--final' in sys.argv:collect(cases,'--final' in sys.argv)
