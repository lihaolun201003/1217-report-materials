"""Compare the original emulation and the separate adaptive algorithm lock."""
from dynamic_comparator import *
from postbeam import NR,read_monitor,powers
from collections import Counter
def aggregate(data):
    records=[]
    for group in ('all','development','prospective','subsequent'):
        for scope in ('fund','guided'):
            for level in ('M','F','all'):
                q=[r for r in data if r['scope']==scope and level in ('all',r['tier']) and
                    (group in ('all',r['timing']) or (group=='prospective' and r['timing']!='development'))]
                if not q:continue
                a=np.array([r['old_error_db'] for r in q]);b=np.array([r['new_error_db'] for r in q])
                e=dict(group=group,tier=level,scope=scope,n=len(q),improved=int(np.sum(abs(b)<abs(a))),updates_within_005=int(np.sum(abs(b)<=.005)))
                for name,u in [('old',a),('new',b)]:
                    k=q[int(np.argmax(abs(u)))]
                    e.update({name+'_bias_db':u.mean(),name+'_mae_db':mean(abs(u)),name+'_rmse_db':np.sqrt(mean(u*u)),
                              name+'_max_db':max(abs(u)),name+'_worst':k['board']+'_'+str(k['route_id'])+'_'+k['tier']})
                records.append(e)
                if level=='all' and group=='prospective':print(scope,group,len(q),np.round([e['old_mae_db'],e['new_mae_db'],e['new_max_db']],6),flush=True)
    return records
def score(final):
    lock()
    proof=jread(DECL)
    initial={(r['board'],r['route_id'],r['tier']):r for r in cread(WORK)}
    output=[]
    # Use the exact raw native labels, independent of rounded report tables.
    for p in cread(PRED):
        t=p['requested_native']
        if not t:continue
        n='L'+p['board']+'_'+p['route_id']
        x=next((S/'beam_mode'/n/t).glob('*/success.json'),None)
        y=next((S/'beam_mode'/'A'/t).glob('*/success.json'),None)
        if not x or not y:
            if final:raise FileNotFoundError((n,t))
            continue
        dev=x.parent/jread(x)['attempt']
        ref=y.parent/jread(y)['attempt']
        a=jread(dev/'execution.json');b=jread(ref/'execution.json')
        assert sha(dev/'out.mon')==a['outputs']['out.mon'] and sha(ref/'out.mon')==b['outputs']['out.mon']
        u=read_monitor(dev);w=read_monitor(ref)
        assert np.array_equal(w[:len(u),0],u[:,0]) and u[0,1]>.9999
        obs=-10*np.log10(powers(u)[-1]/powers(w)[len(u)-1])
        timing='development' if a['end_utc']<=proof['utc'] else 'in_progress' if a['start_utc']<=proof['utc'] else 'subsequent'
        assert (timing=='development')==([n,t] in proof['preexisting'])
        old=initial[p['board'],p['route_id'],p['tier']]
        for i,s in enumerate(['fund','guided']):
            c=float(old[s+'_db']);d=float(p[s+'_db'])
            assert c==float(p['old_'+s+'_db'])
            output.append(dict(board=p['board'],route_id=int(p['route_id']),tier=p['tier'],native=t,scope=s,timing=timing,
               start_time=a['start_utc'],native_end=a['end_utc'],prediction_lock=proof['utc'],
               native_excess_db=obs[i],old_db=c,new_db=d,old_error_db=c-obs[i],new_error_db=d-obs[i],
               raw_sha256=a['outputs']['out.mon'],reference_sha256=b['outputs']['out.mon']))
        print(t,n,np.round([float(p['fund_db'])-obs[0],float(p['guided_db'])-obs[1]],6),timing,flush=True)
        read_monitor.cache_clear()
    if final:assert len(output)==52
    records=aggregate(output)
    if output:cwrite(TARGET/'evaluation.csv',output);cwrite(TARGET/'score.csv',records)
def local():
    from dynamic_paths import TARGET
    m={r['id']:r for r in cread(TARGET/'parts.csv')}
    tags=[('M','M'),('F','F'),('U','U'),('sweep','M'),('adaptive','M'),('sweepF','F')]
    rows=[]
    for r in cread(NR/'beam_pairs.csv'):
        if r['id'] not in m or r['tier'] not in dict(tags):continue
        t=dict(tags)[r['tier']];e=m[r['id']]
        for sc in ['fund','guided']:
            y=float(r[sc+'_db']);z=float(e[t+'_'+sc+'_db'])
            rows.append(dict(id=r['id'],group=r['tier'],tier=t,scope=sc,observed_db=y,predicted_db=z,diff_db=z-y,
                 observed_sha=r['monitor_sha256'],selection='secondary diagnostic, full-route model choice followed local study'))
    cwrite(TARGET/'part_evaluation.csv',rows)
    stats=[]
    for t,k in tags:
        for sc in ['fund','guided']:
            q=[r for r in rows if r['group']==t and r['scope']==sc]
            if not q:continue
            x=np.array([r['diff_db'] for r in q])
            stats.append(dict(group=t,scope=sc,n=len(x),bias_db=mean(x),mae_db=mean(abs(x)),rmse_db=np.sqrt(mean(x*x)),max_abs_db=max(abs(x)),
               worst_id=q[int(np.argmax(abs(x)))]['id'],within_005=int(sum(abs(x)<=.005))))
    cwrite(TARGET/'part_summary.csv',stats)
if __name__=='__main__':
    score('--final' in sys.argv)
    if '--parts' in sys.argv:local()
