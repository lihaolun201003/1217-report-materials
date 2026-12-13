"""Lock full-route predictions before reading the remaining native endpoints.
Pre-existing #610 M and previously inspected parts are marked separately.
"""
from common import *
from sem_routes import load
from modal_proxy import calibrate,compiled,propagate,OUT
from postbeam import ME,NR
import gzip,psutil
from collections import Counter,defaultdict
LEVEL='s24w'
TIERS=['M','F','U']
BASE=OUT/'full_route'
WORK=BASE/'locked_routes.csv'
def routes_to_test():
    core={'Z2177':[637,897],'Z2188':[637,897],'Z1778':[741,117,637,897,1,1024]}
    fine={('Z2177',637),('Z2188',637),('Z2177',897),('Z2188',897),('Z1778',741)}
    extra=cread(ME/'history_selection.csv')
    for name,ids in core.items():
        rows=load(name)
        for i in ids:
            e=rows[i-1]
            assert e['id']==i
            yield e,{'M':'route','F':'routeF' if (name,i) in fine else ''}
        if name=='Z1778':
            for i in dict.fromkeys(int(r['route_id']) for r in extra):
                yield rows[i-1],{r['tier'][-1]:r['tier'] for r in extra if int(r['route_id'])==i}

def stable():
    files=[Path(__file__),Path(__file__).with_name('modal_proxy.py'),Path(__file__).with_name('sem.py'),
           OUT/'s24w_calibration.csv',OUT.parent/'splits.json',OUT.parent/'real_priority/model_validation.csv',
           ME/'history_selection.csv']
    return {f.relative_to(ROOT).as_posix():sha(f) for f in files}
def predict():
    lock=BASE/'declaration.json';base=stable()
    if lock.exists():
        r=jread(lock)
        assert r['model']==base and sha(WORK)==r['predictions']
        return
    cal=calibrate(TIERS)
    z,fn=compiled(cal,LEVEL)
    records=[];requested=0;seen=[]
    for e,tests in routes_to_test():
        ans=propagate(z,fn,e['sequence'])
        for g,b in ans.items():
            tier=tests.get(g,'')
            name='L'+e['tag']+'_'+str(e['id'])
            if tier:
                requested+=1
                if list((S/'beam_mode'/name/tier).glob('*/success.json')):seen.append([name,tier])
            records.append(dict(board=e['tag'],route_id=e['id'],route_hash=e['route_hash'],seq_key=e['seq_key'],
              level=LEVEL,tier=g,requested_native=tier,**b,propagation_db=e['length_mm']*.005))
    assert len(records)==51 and requested==26
    cwrite(WORK,records)
    jwrite(lock,dict(utc=utc(),model=base,predictions=sha(WORK),already_complete=seen,
       selection='Comparator chosen after inspecting part errors. Fixed before scoring new whole-route endpoints.',
       scope='Straight guide beat only. Numerical emulation, not independent physical device measurements.'))
    print(utc(),'fixed',len(records),'records;',requested,'planned comparisons, already complete',seen)
def score():
    predict()
    proof=jread(BASE/'declaration.json')
    native={(v['id'],v['tier']):v for v in cread(NR/'beam_pairs.csv')}
    result=[]
    for pred in cread(WORK):
        t=pred['requested_native']
        if not t:continue
        name='L'+pred['board']+'_'+pred['route_id']
        r=native[name,t]
        m=jread(S/r['path']/'execution.json')
        assert abs(float(pred['length_um'])-float(r['length_um']))<1e-4
        timing=('preexisting' if m['end_utc']<=proof['utc'] else 'in_progress' if m['start_utc']<=proof['utc'] else 'subsequent')
        for s in ['fund','guided']:
            y=float(r[s+'_db']);e=float(pred[s+'_db'])
            result.append(dict(board=pred['board'],route_id=pred['route_id'],route_hash=pred['route_hash'],tier=pred['tier'],
                  scope=s,solver_group=t,timing=timing,start=m['start_utc'],end=m['end_utc'],native_excess_db=y,
                  prediction_db=e,prediction_minus_native_db=e-y,monitor=sha(S/r['path']/'out.mon')))
    assert len(result)==52
    cwrite(BASE/'evaluation.csv',result)
    out=[]
    for group in ['all','preexisting','before_endpoint','subsequent']:
        for sc in ['fund','guided']:
            for g in ['M','F','both']:
                p=[r for r in result if r['scope']==sc and g in ['both',r['tier']] and (group in ['all',r['timing']] or group=='before_endpoint' and r['timing']!='preexisting')]
                if not p:continue
                err=np.array([q['prediction_minus_native_db'] for q in p])
                out.append(dict(group=group,scope=sc,tier=g,n=len(p),bias_db=mean(err),rmse_db=float(np.linalg.norm(err)/len(p)**.5),
                        mae_db=mean(abs(err)),max_abs_db=max(abs(err)),within_005=int(np.sum(abs(err)<=.005))))
    cwrite(BASE/'summary.csv',out)
    print('timing',Counter(r['timing'] for r in result))
    for r in out:
        if r['group']=='before_endpoint' and r['tier']=='both':print(r)
if __name__=='__main__':
    if '--score' in sys.argv:score()
    else:predict()

