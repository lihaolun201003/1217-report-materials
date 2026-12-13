"""Physical controls on the additive cost model. No recalibration on the answers."""
from board import *
from numerics import table
from statistics import mean
def critical():
    beam=table(NR/'beam_pairs.csv');db=jread(G/'centerlines.json')
    exposure={(r['board'],r['route_id'],r['scope']):r for r in cread(ROOT/'per_route_loss.csv')}
    rep=cread(G/'matched_endpoints.csv');rows=[]
    controls=routes(BOARDS['Z2188']);new=routes(BOARDS['Z2177'])
    for r in rep:
        rid=int(r['route_id']);a=r['control_id'];b=r['new_id']
        L,H=int(r['control_first']),int(r['control_last'])
        arc=int(r['new_part'])
        old=controls[rid-1]['parts'];fresh=new[rid-1]['parts']
        assert key(fresh[arc])==b and 'D'+key(old[L:H+1])==a
        q=recipe('Z2188',dict(parts=old[L:H+1],route_id=rid))
        assert not q['special'] and len(q['vertical_ids'])==2
        assert abs(q['length_mm']-float(r['control_length_mm']))<1.e-8
        for s in api.SCOPES:
            c=budget(q,s);x=exposure['Z2188',str(rid),s];y=exposure['Z2177',str(rid),s]
            t=api.lookup(b,s);u=api._catalog()[0][b]['tier']
            assert (a,u) in beam and (b,u) in beam
            d=float(beam[a,u][s+'_db'])
            e=t['value_db']
            prop=(float(r['new_length_mm'])-float(r['control_length_mm']))*.005
            da=c['total_db']-c['propagation_db']
            delta=float(y['total_db'])-float(x['total_db'])
            rest=delta-(e-da+prop)
            rows.append(dict(route_id=rid,scope=s,new_id=b,control_id=a,common_tier=u,nominal_CBC_db=da,
                 whole_D_db=d,whole_new_db=e,D_minus_CBC_db=d-da,new_minus_D_db=e-d,
                 new_minus_CBC_db=e-da,propagation_delta_db=prop,rest_of_route_delta_db=rest,
                 reference_route_db=float(x['total_db']),new_route_db=float(y['total_db']),
                 whole_route_additive_delta_db=delta,whole_route_D_substituted_delta_db=delta-(d-da),
                 control_vertical=q['vertical_ids'],control_B=q['planar_ids']))
    cwrite(ME/'D_vs_block_sum.csv',rows)
    # Full-route observations are not substitutes for a missing matched arm.
    # Only emit a contrast when both routes at identical settings actually exist.
    data=cread(ME/'whole/native_whole.csv')+cread(NR/'supplement/whole_routes.csv')
    whole=[]
    for v in data:
        tag,rid,tier,s=[v[field] for field in ['board','route_id','tier','scope']]
        observed=float(v['native_with_propagation_db'])
        report=exposure[tag,rid,s]
        pred=float(report['total_db'])
        assert abs(observed-pred-float(v['BP_minus_sum_db']))<1.e-10
        p=float(report['propagation_db'])
        whole.append(dict(board=tag,route_id=rid,scope=s,tier=tier,
            length_mm=report['length_mm'],propagation_db=p,native_continuous_db=observed-p,
            added_excess_db=pred-p,native_minus_sum_db=observed-pred,
            continuous_with_propagation_db=observed,nominal_total_db=pred,
            pressure_lo_db=report['lo_db'],pressure_hi_db=report['hi_db'],
            enclosed=float(report['lo_db'])<=observed<=float(report['hi_db']),
            monitor_sha256=v.get('monitor',v.get('monitor_sha256'))))
    assert len(whole)==30 and all(len(a['monitor_sha256'])==64 for a in whole)
    idsets={t:{(v['route_id'],v['tier'][-1]) for v in whole if v['board']==t} for t in ('Z2177','Z2188')}
    assert not idsets['Z2177'].intersection(idsets['Z2188'])
    cwrite(ME/'continuous_routes.csv',whole)
    side=[]
    for s in api.SCOPES:
        alt={str(a['route_id']):a for a in rows if a['scope']==s}
        for tag in ('Z2188','Z2177'):
            reg=[v for (n,_,sc),v in exposure.items() if n==tag and sc==s]
            adj=[float(v['total_db'])+(alt[v['route_id']]['D_minus_CBC_db'] if tag=='Z2188' and v['route_id'] in alt else 0.) for v in reg]
            assert len(adj)==1024
            side.append(dict(board=tag,scope=s,mean_db=mean(adj),p95_db=np.quantile(adj,.95),max_db=max(adj),
                      change_mean_db=mean(adj)-mean([float(v['total_db']) for v in reg]),n_adjusted=11 if tag=='Z2188' else 0))
    cwrite(OUT/'D_reference_sensitivity.csv',side)
if __name__=='__main__':
    require_accepted()
    critical()

