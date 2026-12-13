"""Catalogue-specific convergence and propagation into board budgets.

The common-grid sensitivity changes only the explicitly named family. Comparing
a whole-ladder board result to an unchanged sum of unrelated components avoids
calling cancelled fluctuations an estimate of local discretisation error.
"""
from common import *
from collections import Counter,defaultdict
import gzip
P=ROOT/'05_numerical_convergence/catalogue'
N=ROOT/'03_real_geometry_simulations'
B=ROOT/'09_board_evaluation'
G=ROOT/'01_geometry_extraction'
LEVELS='CMFUXZ'
SCOPES=('fund','guided')
THRESHOLD=.005

def observe(strict):
    pre={r['id']:r for r in cread(P/'selection.csv')}
    assert len(pre)==184 and sha(P/'selection.csv')==jread(P/'protocol.json')['selection_sha256']
    registered=set(pre)|{'V'+str(v) for v in [*range(50,451,50),700]}|{'P'+str(a) for a in [2,5,15,45,90]}
    raw=cread(N/'beam_pairs.csv')
    obs=defaultdict(dict)
    for r in raw:
        h=r['id'];t=r['tier']
        if h not in registered or t not in LEVELS:continue
        y=lambda k:float(r[k])
        assert t not in obs[h] and float(r['input_fund'])>.9999
        assert abs(y('end_guided')-y('end_fund')-y('end_oddX')-y('end_oddY'))<1e-12
        recovered={s:10*math.log10(y('ref_'+s)/y('end_'+s)) for s in (*SCOPES,'window')}
        for key,z in recovered.items():assert abs(y(key+'_db')-z)<1.e-11
        recovered['conversion']=recovered['fund']-recovered['guided']
        recovered['guided_minus_window']=recovered['guided']-recovered['window']
        assert abs(y('conversion_db')-recovered['conversion'])<1.e-11
        obs[h][t]=recovered
    tall=[];score=[]
    for h in sorted(registered):
        obj=obs[h];sel=pre.get(h)
        need=sel['expanded_plan'] if sel else 'CMFU'
        if strict:assert all(t in obj for t in need),(h,need,list(obj))
        val=lambda g,key:obj[g][key]
        for a,b in zip(LEVELS,LEVELS[1:]):
            if not {a,b}<=obj.keys():continue
            delta={k+'_delta_db':val(b,k)-val(a,k) for k in obj[a]}
            assert abs(delta['fund_delta_db']-delta['conversion_delta_db']-delta['guided_minus_window_delta_db']-delta['window_delta_db'])<1e-12
            key=max(('conversion','guided_minus_window','window'),key=lambda k:abs(delta[k+'_delta_db']))
            tall.append(dict(id=h,step=a+b,kind=sel['kind'] if sel else h[0],largest_term=key,**delta,
                  either_gt005=max(abs(delta[q+'_delta_db']) for q in SCOPES)>THRESHOLD))
        if not sel or not set('MFU')<=obj.keys():continue
        span={s:np.ptp([val(t,s) for t in 'MFU']) for s in SCOPES}
        predicted=float(sel['max_span_db'])
        observed=max(span.values())
        score.append(dict(id=h,kind=sel['kind'],length_mm=float(sel['length_mm']),priority=sel['priority']=='True',
            planned=need,found=''.join(t for t in LEVELS if t in obj),forecast_db=predicted,observed_db=observed,
            observed_fund_db=span['fund'],observed_guided_db=span['guided'],
            predicted_sensitive=predicted>THRESHOLD,measured_sensitive=observed>THRESHOLD,
            trigger_X=observed>THRESHOLD and 'X' not in need,trigger_Z=observed>.010 and 'Z' not in need,
            refined_X='X' in obj,refined_Z='Z' in obj))
    if strict:assert len(score)==184
    report=[]
    for group in ['priority','outside_priority','all']:
        group_rows=[r for r in score if group=='all' or r['priority']==(group=='priority')]
        if not group_rows:continue
        truth=np.array([v['measured_sensitive']for v in group_rows],bool)
        model=np.array([v['predicted_sensitive']for v in group_rows],bool)
        a=np.array([v['forecast_db']for v in group_rows])
        b=np.array([v['observed_db']for v in group_rows])
        report.append(dict(group=group,n=len(a),flagged=sum(model),measured=sum(truth),
              true_positives=sum(truth&model),true_negatives=sum(~truth&~model),false_negatives=sum(truth&~model),
              false_positives=sum(~truth&model),mae_db=np.mean(abs(b-a)),worst_error_db=max(abs(b-a)),
              missing_X=sum(r['measured_sensitive'] and not r['refined_X'] for r in group_rows)))
    stage=P if strict else S/'partial'/'catalogue'
    cwrite(stage/'increments.csv',tall)
    if score:
        cwrite(stage/'actual_spans.csv',score)
        cwrite(stage/'forecast_check.csv',report)
        print('MFU',report[-1])
        for q in ('X','Z'):
            missing=[r['id'] for r in score if r['trigger_'+q] and not r['refined_'+q]]
            print('additional',q,len(missing),missing)
    return obs

def propagate(obs):
    from board import require_accepted
    require_accepted()
    sources=[ROOT/'per_route_loss.csv']
    if '--optimized' in sys.argv:sources+=[ROOT/'11_loss_aware_milp/per_route_loss.csv']
    lookup={}
    with gzip.open(G/'route_recipes.csv.gz','rt',encoding='utf-8-sig') as f:
        for u in csv.DictReader(f):
            payload=(json.loads(u['vertical_ids']),[k for kind,k in json.loads(u['special'])])
            assert lookup.setdefault(u['route_hash'],payload)==payload
    summaries=[];increment=[];impacts=[]
    for path in sources:
        boards=defaultdict(list)
        for a in cread(path):boards[a['board'],a['scope']].append(a)
        for (tag,s),panel in boards.items():
            panel.sort(key=lambda r:int(r['route_id']))
            assert [int(r['route_id']) for r in panel]==list(range(1,1025))
            nominal=np.array([float(r['total_db']) for r in panel])
            for label in ['spatial_only','vertical_only','all_rises']:
                vary_s=label!='vertical_only';vary_v=label!='spatial_only'
                arrivals={};d_abs=defaultdict(float)
                for index,t in enumerate('CMFU'):
                    y=nominal.copy()
                    for i,r in enumerate(panel):
                        vert,special=lookup[r['route_hash']]
                        assert len(vert)+len(special)==int(r['lifts'])
                        change=[*(vert if vary_v else []),*(special if vary_s else [])]
                        removed=(float(r['vertical_transition_db']) if vary_v else 0.)+(
                            math.fsum(float(r[k+'_db']) for k in ('skew_turn','through_ramp','long_ramp')) if vary_s else 0.)
                        y[i]+=math.fsum(obs[h][t][s] for h in change)-removed
                        if index:
                            prev='CMFU'[index-1]
                            d_abs[t]+=sum(abs(obs[h][t][s]-obs[h][prev][s]) for h in change)
                    arrivals[t]=y
                    assert np.min(y)>0
                    summaries.append(dict(board=tag,scope=s,panel=label,grid=t,n=len(y),mean_db=np.mean(y),p95_db=np.quantile(y,.95),
                        max_db=y.max(),worst=int(np.argmax(y))+1,mean_minus_nominal_db=mean(y-nominal),mean_abs_route_change_db=mean(abs(y-nominal)),
                        max_abs_route_change_db=max(abs(y-nominal)),n_routes_gt005=int(sum(abs(y-nominal)>THRESHOLD))))
                    if index:
                        step=y-arrivals[prev]
                        assert abs(mean(step))<=mean(abs(step))+1e-12<=d_abs[t]/1024+2.e-12
                        increment.append(dict(board=tag,scope=s,panel=label,step=prev+t,
                             delta_mean_db=mean(step),mae_route_db=mean(abs(step)),sum_absolute_local_changes_over_1024_db=d_abs[t]/1024,
                             max_route_change_db=max(abs(step)),largest_change_route=int(np.argmax(abs(step))+1)))
                if label=='spatial_only':
                    for i,r in enumerate(panel):
                        if int(r['spatial_parts']):
                            impacts.append(dict(board=tag,scope=s,route_id=i+1,nominal_db=nominal[i],
                              **{t+'_total_db':a[i] for t,a in arrivals.items()}))
    cwrite(B/'grid_sensitivity.csv',summaries);cwrite(B/'grid_increments.csv',increment);cwrite(B/'grid_spatial_routes.csv',impacts)
    print(len(summaries),'grid summaries',len(increment),'grid changes')
if __name__=='__main__':
    data=observe('--partial' not in sys.argv)
    if '--boards' in sys.argv:propagate(data)

