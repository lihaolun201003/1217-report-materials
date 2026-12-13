"""File-mode, forward BPM angle interpolation and uncertainty diagnostics."""
from cross_verified import XD,KNOTS,EXTRA,reduce_exact
from cross_budget import *
from collections import Counter

def fit(final=False):
    from cross_check import fdtd,curved,direct
    runs=cread(XD/'bpm_native.csv')
    by={(a['tier'],float(a['angle_deg'])):a for a in runs}
    new_fw=fdtd(by,final)
    local_curve=curved(by,final)
    solver_deltas=direct(by,final)
    fw=cread(RC/'03_fullwave_angle_sweep/p1_same_grid_center_observables.csv')
    p2=cread(RC/'02_beamprop_angle_sweep/beamprop_baseline_native.csv')
    old={(v['tier'],float(v['angle_deg'])):v for v in cread(DEST/'bpm_native.csv')}
    aa=np.array(KNOTS)
    def bucket(a):
        return '5_to_10' if a<=10. else '10_to_20' if a<=20. else '20_to_40' if a<40 else '40_to_90'
    out=[];cv=[]
    for sc in api.SCOPES:
        k=sc+'_db'
        z=np.array([float(by['F',a][k]) for a in aa])
        assert z.min()>0
        # Separate the fixed coarse subset from intermediate angles.
        keep=np.zeros(len(z),bool);keep[::2]=True;keep[-1]=True
        yhat=np.interp(aa[~keep],aa[keep],z[keep])
        for a,w,p in zip(aa[~keep],z[~keep],yhat):
            cv.append(dict(scope=sc,angle_deg=a,bucket=bucket(a),prediction_db=p,holdout_db=w,residual_db=p-w))
        for a,v in zip(aa,z):
            d={t:float(by[t,a][k]) for t in ['M','F','U','pad','lead'] if (t,a) in by}
            row=by['F',a]
            hist=next((float(r[sc+'_extra_il_db']) for r in p2 if float(r['angle_deg'])==a),None)
            legacy=old.get(('DF',a),{})
            comp={r['grid_um']:float(r['excess_il_db']) for r in fw if r['port']=='P2' and float(r['angle_deg'])==a and
                  r['scope']==('fund' if sc=='fund' else 'guided_relative_only') and r['excess_il_db']}
            spread=max(abs(w-v) for w in d.values())
            out.append(dict(scope=sc,angle_deg=a,bucket=bucket(a),through_db=v,
                **{t+'_db':w for t,w in d.items()},control_range_from_F_db=spread,
                window_db=row['window_db'],projection_error_db=row['normalized_shape_'+sc+'_db'],
                monitor_span_db=row['monitor_shift_'+sc+'_db'],previous_P2_db=hist,
                paired_default_launch_db=legacy.get(k),**{'FW_'+a1.replace('.','')+'_db':w for a1,w in comp.items()},
                fine_FW_disagreement_db=max((abs(w-v) for a1,w in comp.items() if float(a1)<=.12),default=None),
                file_FW_fine_stress_db=new_fw.get(a) if sc=='fund' else None,
                direct_stress_db=solver_deltas.get((sc,a)),
                metering_db=max(abs(float(row['normalized_shape_'+sc+'_db'])),abs(float(row['monitor_shift_'+sc+'_db']))),
                source_id=row['monitor_sha256']))
    for r in out:
        check=lambda v:v['scope']==r['scope'] and v['bucket']==r['bucket']
        e1=max(abs(v['residual_db']) for v in cv if check(v))
        e2=max(abs(v['control_range_from_F_db']) for v in out if check(v))
        e3=max((v['fine_FW_disagreement_db'] for v in out if check(v) and v['fine_FW_disagreement_db'] is not None),default=0.)
        e4=max((v['file_FW_fine_stress_db'] for v in out if check(v) and v['file_FW_fine_stress_db'] is not None),default=0.)
        e5=max(v['metering_db'] for v in out if check(v))
        e6=max((v['direct_stress_db'] for v in out if check(v) and v['direct_stress_db'] is not None),default=None)
        if final:assert e6 is not None
        # Absolute full-vector guided readings are unavailable. Keep six-mode
        # relative observations separate from the 3-scalar-mode through budget.
        r.update(width_db=e1+max(e2,e3 if r['scope']=='fund' else 0.,e4,e5,e6 or 0.),holdout_max_db=e1,control_max_db=e2,
                 max_direct_stress_db=e6,
                 max_metering_db=e5)
    cwrite(XD/'node_validation.csv',out)
    cwrite(XD/'midpoint_holdout.csv',cv)
    if final:
        from curve_pressure import pressures
        shape=pressures()
    else:shape=None
    frozen_costs(out,True,local_curve,shape)
    summary=[]
    for sc in api.SCOPES:
        for group in sorted(set(x['bucket'] for x in out)):
            q=[r for r in out if r['scope']==sc and r['bucket']==group]
            hold=[r['residual_db'] for r in cv if r['scope']==sc and r['bucket']==group]
            summary.append(dict(scope=sc,angle_group=group,n=len(q),n_holdout=len(hold),
                max_MF_db=max(abs(r['M_db']-r['F_db']) for r in q),
                max_held_out_db=max(abs(np.array(hold))),rmse_db=np.sqrt(np.mean(np.square(hold))),
                max_direct_stress_db=q[0]['max_direct_stress_db'],
                max_BPM_grid_boundary_db=q[0]['control_max_db'],engineering_halfwidth_db=q[0]['width_db']))
    cwrite(XD/'validation_summary.csv',summary)
    return summary
if __name__=='__main__':
    if '--refresh' in sys.argv:reduce_exact()
    print(fit('--final' in sys.argv))

