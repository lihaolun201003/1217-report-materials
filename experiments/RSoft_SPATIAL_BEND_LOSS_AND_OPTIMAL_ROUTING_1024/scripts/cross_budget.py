"""Build a common, fundamental-launched forward three-mode crossing scenario.
For >=40 degrees only the THROUGH arm of a local junction is evaluated by BPM.
Keep all actual legacy geometry labels and both v2 budget scopes as sensitivities.
"""
from recipes import *
from postbeam import powers,db,read_monitor
from cross_extend import DEST
from collections import defaultdict
import argparse

def reference_check():
    original=cread(RC/'02_beamprop_angle_sweep/beamprop_baseline_native.csv')[-1]
    assert float(original['angle_deg'])==40
    data={}
    for f in (S/'bpm_cross').glob('*/*/attempt-*/execution.json'):
        m=jread(f)
        if m['success'] and m['data']['tier']=='D0':data[m['data']['angle']]=read_monitor(f.parent)
    if not data:return
    z=data[40.][:,0];j,=np.flatnonzero(np.isclose(z,59.85,rtol=0.,atol=1.e-6))
    v=db(powers(data[40.])[j],powers(data[None])[j])[:2]
    w=[float(original[k+'_extra_il_db']) for k in api.SCOPES]
    assert max(abs(v-w))<2.e-7
    jwrite(DEST/'matched40.json',dict(z_um=z[j],observed=v,previous=w,max_abs_difference_db=max(abs(v-w)),end_db=db(powers(data[40.])[-1],powers(data[None])[-1])[:2],
                 source='RSoft_CROSSING_ANGLE_CONVERGENCE/02_beamprop_angle_sweep/beamprop_baseline_native.csv'))

def calibrate():
    ctrl=cread(DEST/'bpm_native.csv')
    cols={'fund':'fund_db','guided':'guided_db'}
    data={(r['tier'],float(r['angle_deg'])):r for r in ctrl}
    aa=np.arange(40.,90.1,2.5)
    fw=cread(RC/'03_fullwave_angle_sweep/p1_same_grid_center_observables.csv')
    table=[]; errors=[]
    for sc in api.SCOPES:
        col=cols[sc]
        base=np.array([float(data['DF',a][col]) for a in aa])
        # Independent prediction exercise: all midpoint nodes are held out of
        # this fit. After validation include all sampled nodes for production.
        test=np.interp(aa[1::2],aa[::2],base[::2])
        cap=max(abs(test-base[1::2]))
        for a,y,yhat in zip(aa[1::2],base[1::2],test):
            errors.append(dict(scope=sc,angle_deg=a,held_out_db=y,test_prediction_db=yhat,residual_db=yhat-y))
        widths=[]
        for a,v in zip(aa,base):
            checks={t:float(data[t,a][col]) for t in ['D','DL','DW','DU','forward','M'] if (t,a) in data}
            full={r['grid_um']:float(r['excess_il_db']) for r in fw if r['port']=='P2' and float(r['angle_deg'])==a
                  and r['scope']==('fund' if sc=='fund' else 'guided_relative_only') and r['excess_il_db']}
            delta=max([abs(x-v) for k,x in checks.items() if k in ['D','DU','DL','DW']])
            widths.append(delta)
            # Six-mode relative values are retained for context, not added to scalar losses.
            table.append(dict(scope=sc,angle_deg=a,through_db=v,local_ADI_span_from_DF_db=delta,
                        max_midpoint_cv_db=cap,**{f'{k}_db':q for k,q in checks.items()},
                        **{'FW_'+k.replace('.','')+'_db':q for k,q in full.items()},
                        max_FW_fine_difference_db=max([abs(full[k]-v) for k in full if float(k)<=.12],default=None)))
        for r in table:
            if r['scope']==sc:r['width_db']=max(widths)+cap
    cwrite(DEST/'node_validation.csv',table)
    cwrite(DEST/'midpoint_holdout.csv',errors)
    return table

def frozen_costs(table,verified=False,curve_stress=None,shape_costs=None):
    by={}
    for sc in api.SCOPES:
        node=[r for r in table if r['scope']==sc]
        by[sc]=np.array([[r['angle_deg'],r['through_db'],r['width_db']] for r in node]).T
    old=old_budgets()
    # v2 downstream rows: original local route, directed event, available substitute.
    with gzip.open(RC/'11_board_evaluation/event_model_overlay.csv.gz','rt',encoding='utf-8-sig') as f:
        data=list(csv.DictReader(f))
    proxy={(a['scope'],float(a['angle_deg'])):(float(a['v2_substitute_db']),float(a['v2_substitute_width_db'])) for a in data
            if a['v2_substitute_status']=='straight_angle_surrogate' and float(a['angle_deg'])<40.}
    curves=defaultdict(list); support=Counter(); special=[];local_cases={};curve_rows=[]
    widths=defaultdict(list);seen=set()
    for a in data:
        t=float(a['angle_deg']);sc=a['scope'];n=a['scheme'];rid=int(a['source_route'])
        assert 0<t<=90
        if verified or t>=40:
            x,y,u=by[sc]
            assert min(x)<=t<=max(x)
            v=float(np.interp(t,x,y));w=float(np.interp(t,x,u));s=('file_mode' if verified else 'DF')+('_angle_interpolation' if t not in x else '_angle_node')
        else:
            # The one historical native curved junction has different incident and
            # control mode contents. Preserve it separately and use the same angle
            # proxy definition at every event of the common comparison.
            v,w=proxy[sc,t];s='v2_low_angle_straight'
            if a['v2_substitute_status']=='native_geometry_candidate':
                special.append(dict(board=n,route_id=rid,event_id=a['event_id'],scope=sc,angle_deg=t,original_db=a['v2_substitute_db'],
                        original_width_db=a['v2_substitute_width_db'],straight_db=v,straight_width_db=w))
        base_width=w
        if verified and curve_stress and n=='G4' and int(a['event_id'])==581 and (sc,t,rid) in curve_stress:
            obs=curve_stress[sc,t,rid];prev=w;w=max(w,obs)
            curve_rows.append(dict(board=n,route_id=rid,event=581,angle_deg=t,scope=sc,
                unchanged_nominal_db=v,proxy_stress_db=prev,local_control_max_db=obs,retained_stress_db=w))
        if shape_costs is not None:
            k=(n,int(a['event_id']),rid,sc)
            assert verified and k not in seen
            seen.add(k)
            expected,shape_width,observed,pair_width=shape_costs[k]
            assert abs(v-expected)<1.e-11 and shape_width>=0
            w=max(w,base_width+shape_width)
            if observed is not None:w=max(w,observed)
            if pair_width is not None:w+=pair_width
            widths[n,rid,sc].append((base_width,shape_width,observed,pair_width,w))
        support[n,sc,s]+=1
        curves[n,rid,sc].append((v,w))
        local_cases[n,rid,a['event_id'],sc]=v
    if shape_costs is not None:assert set(shape_costs)==seen
    if curve_stress:
        assert len(curve_rows)==len(curve_stress)
        cwrite(DEST/'curved'/'stress.csv',curve_rows)
    if not verified:assert len(special)==2
    assert len(local_cases)==len(data)
    adverse=[(n,rid,event) for (n,rid,event,sc),v in local_cases.items() if sc=='fund' and
             local_cases[n,rid,event,'guided']>v+1e-5]
    if adverse:raise ValueError(('excess guided losses',len(adverse),adverse[:3]))
    if not verified:cwrite(DEST/'matched_curved_event.csv',special)
    cwrite((DEST/'file_mode' if verified else DEST)/'support.csv',[dict(board=n,scope=sc,domain=s,directed_events=v) for (n,sc,s),v in sorted(support.items())])
    vert={('V'+a['height_um'],sc):float(a[f'observed_{sc}_uncertainty_db']) for a in cread(RF/'optical_database/s_bend_loss_final.csv') for sc in api.SCOPES}
    out=[]
    for r in read_recipes(HIST):
        n=r['board'];rid=r['route_id']
        q=dict(board=n,route_id=rid,id=f'{n}_{rid}',kind='frozen_crossings',route_hash=r['route_hash'],
               support='exact frozen route with original surrounding board',method='directed straight crossing proxy, global file launch, Pade22 ADI BPM' if verified else 'legacy launch, low v2 BPM and high Pade22 ADI BPM',
               source='03_real_geometry_simulations/planar_crossing/'+('file_mode/' if verified else '')+'node_validation.csv')
        for sc in api.SCOPES:
            prev=old[n,rid,sc]; pairs=curves[n,rid,sc]
            nev=int(prev['crossing_event_count']);assert nev==len(pairs)
            q['events']=nev
            value=math.fsum(v for v,w in pairs); local=math.fsum(w for v,w in pairs)
            if shape_costs is not None:
                ab=widths[n,rid,sc]
                assert len(ab)==nev and abs(math.fsum(v[-1] for v in ab)-local)<1.e-10
                q.update({sc+'_angular_width_db':math.fsum(x[0] for x in ab),sc+'_curve_width_db':math.fsum(x[1] for x in ab),
                    sc+'_native_arms':sum(x[2] is not None for x in ab),sc+'_cluster_arms':sum(x[3] is not None for x in ab),
                    sc+'_cluster_width_db':(math.fsum(x[3] for x in ab if x[3] is not None) if any(x[3] is not None for x in ab) else None)})
            original=float(prev['v2_hybrid_crossing_db'])
            inherit=float(prev['v2_hybrid_stress_hi_db'])-float(prev['v2_hybrid_budget_db'])-math.fsum(vert[v,sc] for v in r['vertical_ids'])
            assert inherit>=-1e-7
            q.update({sc+'_db':value,sc+'_lo_db':max(0.,min(value-local,original-max(0.,inherit))),sc+'_hi_db':max(value+local,original+max(0.,inherit)),
              sc+'_v2_hybrid_db':original,sc+'_v2_width_db':max(0.,inherit),sc+'_local_width_db':local,
              sc+'_status':'engineering_proxy' if nev else 'no_crossing_events'})
        out.append(q)
    assert len(out)==5120
    assert sum(r['events'] for r in out)==len(data)//2
    cwrite(DB/'frozen_crossings.csv' if verified else DEST/'legacy_budget.csv',out)
    for n in HIST:
        q=[r for r in out if r['board']==n]
        print(n,sum(a['events'] for a in q)//2,'BPM 0/3 then v2 0/3',np.round([np.mean([r[k] for r in q]) for k in ('fund_db','guided_db','fund_v2_hybrid_db','guided_v2_hybrid_db')],7))
if __name__=='__main__':
    reference_check()
    frozen_costs(calibrate())

