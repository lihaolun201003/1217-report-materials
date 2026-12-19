"""Decompose errors after matching each arm to its own native ruler at the same recorded row."""
from aggregate import *
from recover_straights import T
from itertools import islice
import json,hashlib
def db(x,y=1):return -10*math.log10(float(x)/float(y))
def start(f):
    while True:
        line=f.readline()
        if not line:raise ValueError('missing numeric monitor line')
        try:r=list(map(float,line.split()))
        except ValueError:continue
        if len(r)==8:return r
def power(z,sc):return z[1] if sc=='fund' else z[1]+z[3]+z[4]
def native_row(r,a):
    cur=r['version']=='2026';base=R if cur else S;d=base/a['path'];u=base/a['ref_path']
    assert r['native_path']==a['path']
    if cur:
        m=load(d/'task.json');n=load(u/'task.json')
        assert n['state']==m['state']=='COMPLETED' and n['outputs']['out.mon']==a['reference_sha256']
        assert m['argv'][0].lower()==n['argv'][0].lower()
    else:
        m=load(d/'execution.json');n=load(u/'execution.json')
        assert m['success'] and n['success'] and m['solver_sha256']==n['solver_sha256']
        assert m['basis_sha256']==n['basis_sha256']
    h=n['outputs']['out.mon']
    assert a['monitor_sha256']==m['outputs']['out.mon']==r['monitor_sha256']
    file=T/'cached'/(hashlib.sha256((sha(Path(__file__))+r['monitor_sha256']+h+str(d)).encode()).hexdigest()+'.json')
    if file.is_file():return load(file)
    assert sha(d/'out.mon')==r['monitor_sha256'] and sha(u/'out.mon')==h
    row=int(a['ref_row'])
    with (d/'out.mon').open('rb') as f:x0=start(f);x=list(map(float,next(islice(f,row-1,row)).split()))
    with (u/'out.mon').open('rb') as f:y0=start(f);y=list(map(float,next(islice(f,row-1,row)).split()))
    assert len(x)==len(y)==8 and x0[0]==y0[0]==0 and x[0]==y[0]==float(a['z_end_um'])
    assert max(abs(x0[i]-y0[i]) for i in range(1,5))<1e-6
    raw={}
    for sc in SC:
        assert abs(float(a['ref_'+sc])-power(y,sc))<1e-9 and abs(float(a['end_'+sc])-power(x,sc))<1e-9
        raw[sc]=dict(input_power=power(x0,sc),output_power=power(x,sc),reference_input=power(y0,sc),reference_output=power(y,sc),
              raw_db=db(power(x,sc),power(x0,sc)),straight_db=db(power(y,sc),power(y0,sc)),normalization_db=db(power(x0,sc),power(y0,sc)),
              native_row=row,native_z_um=x[0],ruler_path=str(u),ruler_sha=h)
    file.parent.mkdir(exist_ok=True);save(file,raw);return raw
def components(err,raw,ruler,norm):
    assert abs(err-raw-ruler-norm)<1e-8
    return dict(model_minus_native_db=err,raw_contribution_db=raw,ruler_contribution_db=ruler,
          normalization_contribution_db=norm,residual_after_removing_ruler_db=err-ruler,
          reference_can_close_tolerance=abs(err)>EPS and abs(err-ruler)<=EPS,
          same_sign_reference_exceeds_half=err*ruler>0 and abs(ruler)>.5*abs(err),
          within_005=abs(err)<=EPS)
def summarize(data,tags):
    out=[]
    for label,test in tags:
        for sc in SC:
            for model in ('fixed','variable'):
                rows=[r for r in data if r['scope']==sc and r['model']==model and test(r)]
                if not rows:continue
                out.append(dict(subset=label,scope=sc,model=model,measurements=len(rows),failed_readout=sum(not r['metering_ok'] for r in rows),
                     max_abs_error_db=max(abs(r['model_minus_native_db']) for r in rows),
                     max_abs_ruler_contribution_db=max(abs(r['ruler_contribution_db']) for r in rows),
                     max_abs_normalization_db=max(abs(r['normalization_contribution_db']) for r in rows),
                     over_005=sum(not r['within_005'] for r in rows),reference_closes=sum(r['reference_can_close_tolerance'] for r in rows),
                     still_over_005_without_ruler=sum(abs(r['residual_after_removing_ruler_db'])>EPS for r in rows)))
    return out
def update(n,done):
    k='bfit_ruler_recovery'
    if k not in done:return
    d,m=done[k];proof=load(T/'proof.json')
    assert d==T and m['rc']==0 and sha(d/'proof.json')==m['outputs']['proof.json']
    assert proof['program']==sha(P/'recover_straights.py') and proof['max_prediction_change_db']<=1.e-8
    observations=[r for r in readq(B/'continuous_observations.csv') if r['installed']=='True' and r['tier'] in ('M','F','U')]
    key=dict(readings=[(r['board'],r['route_id'],r['scope'],r['version'],r['tier'],r['monitor_sha256'],r['measurement_status']) for r in observations])
    stamp=dict(observations=hashlib.sha256(json.dumps(key).encode()).hexdigest(),post=sha(Path(__file__)),job=m['outputs'])
    f=T/'processed.json'
    if f.is_file() and load(f)==stamp and (T/'pairs.csv').is_file():return
    assert all(sha(d/name)==h for name,h in m['outputs'].items() if name!='console.log')
    lookup={(a['board'],a['route_id']):a for a in read(T/'sequences.csv')}
    pred={(a['seq_key'],a['grid'],a['model']):a for a in read(T/'predictions.csv')}
    pre={(r['board'],r['route_id'],r['model'],r['grid']) for r in read(B/'locked_predictions_52.csv')}
    source={(version,x['path']):x for version,arr in [('2020.03',old().values()),('2026',n)] for x in arr}
    allrows=[];groups=defaultdict(list)
    for r in observations:
        name,i,grid,sc,ver=[r[x] for x in ('board','route_id','tier','scope','version')]
        if (name,i) not in lookup:continue
        u=lookup[name,i]
        assert u['geometry_sha']==r['geometry_sha256']
        obs=source[ver,r['native_path']]
        actual=native_row(r,obs)[sc]
        loss=float(r['native_excess_db'])
        assert abs(loss-actual['raw_db']+actual['straight_db']-actual['normalization_db'])<1e-8
        for model in ['fixed','variable']:
            p=pred[u['seq_key'],grid,model]
            z=float(p['total_z_um']);assert abs(z-float(u['length_um'])-200)<1e-7
            dist=z-actual['native_z_um'];assert abs(dist)<=float(grid=='M')*.5+.65
            ruler=db(p['ref_'+sc],p['input_'+sc])
            predloss=float(p[sc+'_db'])
            labels=dict(board=name,route_id=i,grid=grid,version=ver,scope=sc,model=model,
                      locked_52=(name,i,model,grid) in pre,metering_ok=r['measurement_status']=='PARTIALLY_VALIDATED',
                      seq_key=u['seq_key'],geometry_sha=u['geometry_sha'],monitor_sha=r['monitor_sha256'])
            o=dict(**labels,**actual,native_excess_db=loss,model_excess_db=predloss,model_ruler_db=ruler,model_raw_db=predloss+ruler,
                  model_minus_native_z_um=dist,model_reference_power=p['ref_'+sc],source=r['evidence'],
                  **components(predloss-loss,predloss+ruler-actual['raw_db'],actual['straight_db']-ruler,-actual['normalization_db']))
            allrows.append(o);groups[name,i,grid,sc,model].append(o)
    pairs=[]
    def compare(description,left,right):
        for a in groups.get(left,[]):
            for b in groups.get(right,[]):
                assert a['scope']==b['scope'] and a['model']==b['model']
                diff=lambda name:a[name]-b[name]
                native=diff('native_excess_db');prediction=diff('model_excess_db')
                pairs.append(dict(contrast=description,route_id=a['route_id'],scope=a['scope'],model=a['model'],
                    left_board=a['board'],right_board=b['board'],left_grid=a['grid'],right_grid=b['grid'],
                    left_version=a['version'],right_version=b['version'],pairing=('same_'+a['version']) if a['version']==b['version'] else 'mixed',
                    same_ruler_file=a['ruler_sha']==b['ruler_sha'],metering_ok=a['metering_ok'] and b['metering_ok'],
                    left_monitor_sha=a['monitor_sha'],right_monitor_sha=b['monitor_sha'],left_ruler_sha=a['ruler_sha'],right_ruler_sha=b['ruler_sha'],
                    model_delta_db=prediction,native_delta_db=native,native_ruler_delta_db=diff('straight_db'),
                    model_ruler_delta_db=diff('model_ruler_db'),**components(prediction-native,diff('raw_contribution_db'),
                    diff('ruler_contribution_db'),diff('normalization_contribution_db'))))
    for (tag,i,t,sc,mod) in groups:
        if tag=='Z2177':compare('Z2177-Z2188',(tag,i,t,sc,mod),('Z2188',i,t,sc,mod))
        if tag in ('O1','O2') and i=='610':
            compare(tag+'-O0',(tag,i,t,sc,mod),('Z1778',i,t,sc,mod))
            if tag=='O2':compare('O2-O1',(tag,i,t,sc,mod),('O1',i,t,sc,mod))
        if tag=='Z1778' and i=='118' and t=='U':compare('U-M',(tag,i,t,sc,mod),(tag,i,'M',sc,mod))
    table(T/'observations.csv',allrows);table(T/'pairs.csv',pairs)
    table(T/'summary.csv',summarize(allrows,[('all',lambda r:True),('locked_52',lambda r:r['locked_52']),
             ('legacy',lambda r:r['version']=='2020.03'),('native2026',lambda r:r['version']=='2026')]))
    table(T/'pair_summary.csv',summarize(pairs,[(name,lambda r,n=name:r['pairing']==n) for name in ['same_2020.03','same_2026','mixed']]))
    table(B/'ruler_recovery.science.csv',[dict(id=k,status='PARTIALLY_VALIDATED',evidence=(T/'pairs.csv').relative_to(R).as_posix(),
                    reason='配对误差分解，已复算冻结模型的直导项，逐次检查同面原生直导，区分同版和跨版。该差值不能界定共同的数值偏差。')])
    save(f,stamp)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
