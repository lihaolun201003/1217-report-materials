"""Score completed prospective comparisons, preserving both original locks."""
from common import *
from collections import Counter
BASE=ROOT/'07_loss_model_fitting'/'propagator'/'full_route'
NR=ROOT/'03_real_geometry_simulations'
def observe():
    records=cread(NR/'beam_pairs.csv')+cread(NR/'supplement/monitor_pairs.csv')
    data={(r['id'],r['tier']):r for r in records}
    assert len(data)==len(records)
    targets={r['attempt_dir']:r for r in cread(ROOT/'native_simulation_ledger.csv')}
    series={};claims=[];work=[]
    for name,path,file,key,k2 in [('fixed',BASE,'declaration.json','locked_routes.csv','model'),
                       ('variable',BASE/'variable_reference','lock.json','predictions.csv','frozen_inputs')]:
        lock=jread(path/file)
        assert sha(path/key)==lock['predictions']
        for k,h in lock[k2].items():assert sha(ROOT/k)==h,k
        known=lock.get('already_complete',lock.get('preexisting'))
        seen=[]
        for p in cread(path/key):
            t=p['requested_native'];case='L'+p['board']+'_'+p['route_id']
            if not t:continue
            old=data.get((case,t))
            hint=dict(model=name,board=p['board'],route_id=p['route_id'],grid=p['tier'],attempt_tier=t,
                      registered=lock['utc'],route_hash=p['route_hash'],prediction_sha=lock['predictions'])
            if old is None:
                claims.append(dict(**hint,timing='not_observed'))
                continue
            if old['path'] in targets:
                h=targets[old['path']]
                assert h['monitor_sha256']==old['monitor_sha256'] and h['case']==case and h['tier']==t
                start,end=h['start_utc'],h['end_utc']
            else:
                assert '--interim' in sys.argv
                start,end=old['start_utc'],old['done_utc']
            timing='preexisting' if end<=lock['utc'] else 'in_progress' if start<=lock['utc'] else 'subsequent'
            if timing=='preexisting':seen.append([case,t])
            q=dict(**hint,timing=timing,start=start,end=end,monitor=old['monitor_sha256'])
            claims.append(q)
            for s in ('fund','guided'):
                k=s+'_db';pred=float(p[k]);native=float(old[k]);ix=(case,t,s)
                if name=='fixed':
                    series[ix]=pred
                    assert abs(float(p['length_um'])-float(old['length_um']))<1.e-4
                else:assert series[ix]==float(p['old_'+k])
                work.append(dict(**q,scope=s,native_excess_db=native,prediction_db=pred,prediction_minus_native_db=pred-native))
        assert sorted(known)==sorted(seen)
    assert len(claims)==52 and len(work)==48
    unified={q['monitor'] for q in claims if q['model']=='variable' and q['timing']=='subsequent'}
    assert len(unified)==7
    out=[]
    for model in ('fixed','variable'):
        for label in ('all','preexisting','in_progress','subsequent','before_endpoint','common_after_both'):
            for sc in ('fund','guided'):
                for tier in ('both','M','F'):
                    sample=[r for r in work if r['model']==model and r['scope']==sc and tier in ('both',r['grid'])
                            and (label in ('all',r['timing']) or label=='before_endpoint' and r['timing']!='preexisting'
                                 or label=='common_after_both' and r['monitor'] in unified)]
                    if not sample:continue
                    d=np.array([r['prediction_minus_native_db'] for r in sample])
                    out.append(dict(model=model,group=label,scope=sc,tier=tier,n=len(sample),bias_db=d.mean(),
                         rmse_db=np.sqrt(np.mean(d*d)),mae_db=np.mean(np.abs(d)),max_abs_db=np.max(np.abs(d)),
                         below_005=int(np.sum(abs(d)<=.005)),within_fraction=np.mean(abs(d)<=.005)))
                    if tier=='both' and sc=='fund':
                        print(model,label,len(d),round(np.mean(abs(d)),7),round(max(abs(d)),7))
    cwrite(BASE/'comparison_coverage.csv',claims)
    cwrite(BASE/'evaluation.csv',work)
    cwrite(BASE/'completed_summary.csv',out)
if __name__=='__main__':observe()
