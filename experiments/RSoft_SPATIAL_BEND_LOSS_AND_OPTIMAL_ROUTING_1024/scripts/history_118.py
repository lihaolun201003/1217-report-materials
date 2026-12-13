"""A post-stop, monitor-only check of the registered high-discrepancy route.
Reads actual samples (no propagation). The straight beat estimate is a diagnostic,
not a full-route phase measurement. Compare at identical distances throughout.
"""
from common import *
from collections import defaultdict
import gzip
W=ROOT/'06_physical_mechanism/whole'
Q=ROOT/'03_real_geometry_simulations/supplement'
D=ROOT/'07_loss_model_fitting/propagator/full_route/variable_reference'
B=ROOT/'06_physical_mechanism/straight_beat/calibration.csv'
def diagnose():
    commit=jread(W/'extremes/commitment.json')
    plan=commit['commitment']
    model=jread(D/'model.json')
    assert sha(D/'coherent_paths.csv.gz')==model['sha256']==plan['input_predictions']
    ext=[r for r in cread(Q/'whole_routes.csv') if r['route_id']=='118']
    cases={r['tier'][-1]:r for r in cread(Q/'monitor_pairs.csv') if r['id']=='LZ1778_118'}
    assert len(cases)==2 and len(ext)==4 and set(cases)==set('MU')
    nodes={(r['tier'][-1],int(r['node'])):r for r in cread(Q/'whole_stations.csv') if r['route_id']=='118'}
    assert len(nodes)==20 and all(nodes[g,6]['role']=='line3' and nodes[g,7]['kind']=='transition' for g in cases)
    preds={r['scope']:r for r in plan['device_predictions'] if r['route_id']==118}
    seq=preds['fund']['sequence_sha']
    with gzip.open(D/'coherent_paths.csv.gz','rt',encoding='utf-8-sig') as f:
        locked,=[r for r in csv.DictReader(f) if r['seq_key']==seq]
    raw={};comp=[];traces={};out=[]
    labels=['fund','guided','window']
    for g in 'MU':
        r=cases[g]
        assert commit['utc']<r['start_utc']<r['done_utc']
        record=next(v for v in ext if v['tier'][-1]==g)
        f=ROOT/record['excerpt']
        assert sha(f)==record['excerpt_sha256']
        with np.load(f,allow_pickle=False) as data:
            A=data['monitor'];R=data['straight']
            z=A[:,0]-100.
            assert (A[:,0]==R[:,0]).all() and np.all(np.diff(z)>0)
            event=data['stations_um']*.001-.1
            assert np.allclose(event,[float(nodes[g,i]['centerline_mm']) for i in range(10)],rtol=0,atol=1.e-9)
            assert uid(data['sequence'].tolist())==seq
        def energy(a):return np.c_[a[:,1],a[:,[1,3,4]].sum(axis=1),a[:,2]]
        values=-10*np.log10(energy(A)/energy(R))
        assert np.isfinite(values).all()
        for i,s in enumerate(labels):assert abs(values[-1,i]-float(r[s+'_db']))<1.e-9
        state=np.column_stack([values,A[:,3],A[:,4]])
        traces[g]={float(h):v for h,v in zip(z,state)}
        for row in ext:
            if row['tier'][-1]!=g:continue
            sc=row['scope'];x=preds[sc]
            assert row['route_hash']==x['route_sha']==preds['fund']['route_sha']
            y=float(row['native_with_propagation_db']);forecast=x[g+'_db']
            assert abs(forecast-(float(locked[g+'_'+sc+'_db'])+.005*x['length_mm']))<1.e-10
            comp.append(dict(grid=g,scope=sc,registered=commit['utc'],started=r['start_utc'],finished=r['done_utc'],
                     native_total_db=y,preregistered_model_db=forecast,model_minus_BP_db=forecast-y,
                     budget_v3_db=row['v3_db'],BP_minus_v3_db=row['BP_minus_sum_db'],monitor_sha=r['monitor_sha256'],
                     plane_span_db=r['monitor_shift_'+sc+'_db'],normalized_field_error_db=r['normalized_shape_'+sc+'_db']))
        raw[g]=dict(route_id=118,grid=g,main_input=float(r['input_fund']),straight_end=float(r['ref_fund']),dx_um=float(r['dx_um']),dz_um=float(r['dz_um']),pad_um=float(r['pad_um']))
    for k in sorted(traces['M'].keys() & traces['U'].keys()):
        a,b=traces['M'][k],traces['U'][k]
        row=dict(s_um=k)
        for c,v in zip(['M','U','U_minus_M'],[a,b,b-a]):
            for name,val in zip(['fund_db','guided_db','window_db','odd_x_power','odd_y_power'],v):row[c+'_'+name]=val
        out.append(row)
    assert len(out)>7000
    near=next(r for r in reversed(out) if r['s_um']<=1000*event[6])
    before=[r for r in out if r['s_um']<=1000*event[6]]
    first=next(r for r in out if r['s_um']>=1000*event[6] and abs(r['U_minus_M_fund_db'])>.005)
    assert 1000*event[6]<=first['s_um']<1000*event[7]
    beat=cread(B)
    ell=(event[6]-event[5])*1000
    for g in 'MU':
        u=model['calibration'][g]
        measured=[float(r['beat_um']) for r in beat if r['tier']==g and r['monitor_sha256']==u['native_sha256']]
        assert len(measured)==2 and abs(mean(measured)-u['beat_um'])<1.e-9
        raw[g]['beat_um']=mean(measured)
    slip=360.*ell*(1/raw['U']['beat_um']-1/raw['M']['beat_um'])
    result=dict(route='Z1778 / 118',status='unconverged',registered=commit['utc'],selection=plan['select'],
        sequence_sha256=seq,n_matched_samples=len(out),samples='intersection of retained monitor stations; no interpolation',
        long_straight_mm=ell/1000,exit_lift_start_mm=event[6],midpoint_mm=event[7],exit_lift_end_mm=event[8],
        before_sample_mm=near['s_um']/1000,before_delta_db=near['U_minus_M_fund_db'],
        first_above_005_after_long_straight_mm=first['s_um']/1000,
        max_abs_sampled_before_db=max(abs(r['U_minus_M_fund_db']) for r in before),
        exit_delta_fund_db=out[-1]['U_minus_M_fund_db'],exit_delta_guided_db=out[-1]['U_minus_M_guided_db'],
        exit_delta_window_db=out[-1]['U_minus_M_window_db'],grids=raw,beat_slip_magnitude_deg=abs(slip),
        largest_fund_model_error_db=max(abs(x['model_minus_BP_db']) for x in comp if x['scope']=='fund'),
        comment='Beat estimate extrapolates the straight calibration over the geometric interval. Entrance phase is not directly measured. M/U differ in transverse and longitudinal grids and window. No inferred continuum value.')
    cwrite(Q/'route118_prediction.csv',comp)
    cwrite(Q/'route118_trace.csv',out)
    jwrite(Q/'route118.json',result)
    print('samples',len(out),'long straight',ell*.001,'slip',slip,'before',result['before_delta_db'],'first',first['s_um']/1000,'peak before',result['max_abs_sampled_before_db'])
    print('exit U-M',[result['exit_delta_'+s+'_db'] for s in labels])
if __name__=='__main__':diagnose()
