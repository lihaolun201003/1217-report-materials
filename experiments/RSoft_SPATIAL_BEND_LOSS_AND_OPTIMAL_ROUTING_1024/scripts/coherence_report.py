"""Hold all other terms fixed when testing longitudinal dispersion, grid
and state continuity. The count of branches is 1024 for each frozen board.
Auxiliary coherent losses are not recorded as RSoft outputs.
"""
from sem_analysis import read_level,DEST,FRONT,HIST,TAGS,compress
from recipes import G,DB,OUT
from common import *
from collections import Counter,defaultdict
from postbeam import ME,NR
import argparse,gzip
TESTS=['s24w','s28w','h24w','h28w']
LINES={'s24w':'paraxial24','s28w':'paraxial28','h24w':'forward24','h28w':'forward28'}
def bank(level,tag,small=False):
    r=list(read_level(level,tag))
    assert len(r)==(184 if tag=='parts' else 9427 if tag=='LIB' else 1024)
    assert len({x['route_hash'] for x in r})==len(r)
    assert all(float(x['ref_fund'])>.997 and float(x['maximum_step_gain'])<1e-7 for x in r)
    return r
def summary(levels,official=False):
    if official:
        from board import require_accepted
        gate=require_accepted()
        assert levels==TESTS
        v3={(r['board'],r['route_hash'],r['scope']):r for r in cread(ROOT/'per_route_loss.csv')}
    else:v3={}
    crossing={(r['board'],r['route_hash']):r for r in cread(DB/'frozen_crossings.csv')}
    assert len(crossing)==5120
    rows=[];stats=[];delta=[]
    for tag in TAGS:
        by={l:bank(l,tag) for l in levels}
        ref=by[levels[0]]
        assert all([int(r['id']) for r in by[t]]==list(range(1,1025)) for t in levels)
        for scope in ['fund','guided']:
            group=[]
            for i,r in enumerate(ref):
                h=r['route_hash'];L=float(r['length_mm'])
                if tag in HIST:
                    q=crossing[tag,h];assert int(q['route_id'])==i+1
                    xt=float(q[scope+'_db']);n=int(q['events'])
                    assert (xt==0)==(n==0)
                else:
                    assert tag in FRONT;xt=0.;n=0
                out=dict(board=tag,route_id=i+1,route_hash=h,scope=scope,length_mm=L,
                         propagation_db=L*.005,crossing_proxy_db=xt,crossing_events=n)
                for l in levels:
                    a=by[l][i]
                    assert a['route_hash']==h and a['seq_key']==r['seq_key']
                    out[l+'_db']=float(a[scope+'_db'])+xt+L*.005
                if official:
                    x=v3[tag,h,scope]
                    assert abs(xt-float(x['crossing_db']))<1e-12
                    out['v3_db']=float(x['total_db'])
                    out['forward_in_pressure']=float(x['lo_db'])<=out['h28w_db']<=float(x['hi_db'])
                    out['across_models_low_db']=min(out[l+'_db'] for l in levels+['v3'])
                    out['across_models_high_db']=max(out[l+'_db'] for l in levels+['v3'])
                rows.append(out);group.append(out)
            output={k:np.array([r[k+'_db'] for r in group]) for k in levels+(['v3'] if official else [])}
            for name,y in output.items():
                z=np.argsort(-y,kind='stable')
                stats.append(dict(board=tag,scope=scope,model=name,n=len(y),mean_db=y.mean(),p95_db=np.quantile(y,.95),
                   p99_db=np.quantile(y,.99),max_db=y.max(),min_db=y.min(),median_db=np.median(y),std_db=y.std(),
                   mean_crossing_db=mean([r['crossing_proxy_db'] for r in group]),worst_channel=int(z[0])+1,
                   worst_10=(z[:10]+1).tolist(),transmission=np.mean(10**(-y/10))))
            for a,b,kind in [('s28w','s24w','resolution'),('h28w','h24w','resolution'),('h28w','s28w','dispersion'),
                    ('h24w','s24w','dispersion'),('h28w','v3','model_and_history'),('s28w','v3','model_and_history')]:
                if a not in output or b not in output:continue
                y=output[a];x=output[b];err=y-x
                hits=np.argmax(abs(err));ranks=lambda v:set(np.argsort(-v)[:10])
                delta.append(dict(board=tag,scope=scope,method=a,minus=b,change=kind,n=len(y),signed_mean_db=err.mean(),
                   mean_abs_db=np.mean(abs(err)),p95_abs_db=np.quantile(abs(err),.95),max_abs_db=max(abs(err)),
                   rmse_db=np.sqrt(np.mean(err**2)),n_above_005=int(np.sum(abs(err)>.005)),
                   largest_error_route=int(hits)+1,pearson=np.corrcoef(x,y)[0,1],common_top_10=len(ranks(x)&ranks(y)),
                   change_of_p95_db=np.quantile(y,.95)-np.quantile(x,.95),change_of_max_db=max(y)-max(x)))
    for a in stats:
        z=next(r for r in stats if r['board']=='Z1778' and r['scope']==a['scope'] and r['model']==a['model'])
        a['mean_minus_Z1778_db']=a['mean_db']-z['mean_db']
    cwrite(OUT/'coherent_summary.csv',stats)
    cwrite(OUT/'coherent_discrepancies.csv',delta)
    if official:
        data=OUT/'coherent_per_route.csv.gz'
        from ledger import compressed
        compressed(data,list(rows[0]),(list(x.values()) for x in rows))
        jwrite(OUT/'coherent_version.json',dict(bundle=gate['release'],crossings=sha(DB/'frozen_crossings.csv'),
            versions={l:jread(S/'spectral/controls'/(l+'.json'))['identity'] for l in levels},
            independent_model='forward one-way scalar, no state reset, plus unchanged isolated crossing charge',
            route_file=sha(data),supported_boards=TAGS))
    for v in stats:
        if v['scope']=='fund' and v['board'] in ('Z1778','Z8204','variable_radius'):
            print(v['board'],v['model'],np.round([v['mean_db'],v['p95_db'],v['max_db'],v['mean_minus_Z1778_db']],6))
    return rows,stats,delta
def control(levels,strict=False):
    import re
    native=cread(NR/'beam_pairs.csv')
    mlist=[]
    by={l:{r['id']:r for r in bank(l,'parts')} for l in levels}
    routes={(l,t):bank(l,t) for l in levels for t in FRONT[:3]}
    for row in native:
        h=row['id'];t=row['tier']
        alt=re.fullmatch('(route|history)(M|F)?',t)
        if not alt and not (h in by[levels[0]] and t in ('C','M','F','U','X','Z','direct22','semiX','semiY')):continue
        if alt:
            tag,rid=h[1:].split('_');i=int(rid)
            probes={l:routes[l,tag][i-1] for l in levels}
            role='adaptive_full_route' if alt[1]=='history' else 'fixed_full_route'
        else:
            tag='parts';i=h;probes={l:by[l][h] for l in levels};role='local'
        for scope in ['fund','guided']:
            x=float(row[scope+'_db']);k=scope+'_db'
            u=dict(panel=role,tag=tag,id=i,scope=scope,native_grid=t,beam_db=x,input_fund=float(row['input_fund']),
                   length_mm=float(row['length_um'])/1000,raw_sha=row['monitor_sha256'])
            assert u['input_fund']>.9999
            for l,v in probes.items():
                assert abs(float(v['length_um'])-float(row['length_um']))<.0001
                u.update({l+'_db':float(v[k]),l+'_minus_native_db':float(v[k])-x})
            mlist.append(u)
    if strict:
        n=Counter(r['panel'] for r in mlist)
        assert n['fixed_full_route']==30 and n['adaptive_full_route']==22,n
    pooled=[]
    for role,t,sc in sorted({(u['panel'],u['native_grid'],u['scope']) for u in mlist}):
        x=[a for a in mlist if (a['panel'],a['native_grid'],a['scope'])==(role,t,sc)]
        for l in levels:
            err=np.array([r[l+'_minus_native_db'] for r in x])
            k=int(np.argmax(abs(err)))
            pooled.append(dict(panel=role,scope=sc,tier=t,model=l,n=len(x),mean_diff_db=mean(err),mae_db=mean(abs(err)),
                           p95_abs_db=np.quantile(abs(err),.95),max_abs_db=max(abs(err)),rmse_db=np.sqrt(mean(err**2)),
                           largest_id=x[k]['id'],largest_tag=x[k]['tag'],within_005=int(np.sum(abs(err)<=.005))))
    cwrite(ME/'continuous_native_check.csv',mlist);cwrite(ME/'continuous_native_statistics.csv',pooled)
    return mlist
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--levels',nargs='+',default=TESTS)
    p.add_argument('--final',action='store_true')
    a=p.parse_args()
    summary(a.levels,a.final);control(a.levels,a.final)

