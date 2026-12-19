"""P5 raw-field covariance, parity and Cartesian diagnostics.
Preserves each historical comparison and records mixed-version cases as such.
"""
from aggregate import *
from itertools import chain
import json,traceback
C=CV/'symmetry';D=P/'analysis_cache';PROJ=(P/'analysis_cache'/'checks')
PROJ.mkdir(parents=True,exist_ok=True)
def tasks():
    old=read(C/'square_checks.csv')
    assert len(old)==54
    expected=[]
    for r in read(P/'22_axes_index.csv'):
        h=r['name'];t=r['tier']
        if t=='M':
            op,i=h.split('_')
            expected.append(('scalar_square',i,op,'M',h,'M'))
        elif t=='repeat':
            expected.append(('exact_repeat',h,'repeat','M',h,'repeat'))
    ids={a['id'] for a in old if a['test']=='vector_scalar_M'}
    for h in sorted(ids):
        expected.extend([('vector_scalar_M',h,'scalar','M',h,t) for t in ('semiX','semiY')])
        expected.append(('axis_difference_M',h,'xy','semiX',h,'semiY'))
    for r in load(C/'axes_protocol.json')['spec']['items']:
        if r['ref']:continue
        n=r['id'];t=r['tier']
        if t.endswith('U'):
            expected.append(('vector_scalar_U',n,'scalar','U',n,t))
            if t=='semiXU':expected.append(('axis_difference_U',n,'xy',t,n,'semiYU'))
        else:
            op,h=n.split('_')
            inv={'semiX':'semiY','semiY':'semiX'}[t] if op=='rot90' else t
            expected.append(('vector_square',h,op,inv,n,t))
    assert len(set(expected))==len(expected)==66
    fields=['test','id','transform','first_tier','target_id','second_tier']
    source={tuple(r[k] for k in fields)+(r['scope'],):r for r in old}
    assert len(source)==54 and all(x[:-1] in expected for x in source)
    return fields,expected,source
def resolve(q):
    return (R if side(q)=='2026' else S)/q['path'],(R if side(q)=='2026' else S)/q['ref_path']
def field_overlap(a,b,op):
    import numpy as np
    from verify_migration import pb
    x,y,v,z=pb.read_field(a/pb.field_name(a));u,w,g,s=pb.read_field(b/pb.field_name(b))
    assert v.shape==g.shape and np.array_equal(y,w) and abs(z-s)<.02
    if op=='mx':v=v[:,::-1];x=-x[::-1]
    if op=='my':v=v[::-1,:];assert np.allclose(y,-y[::-1])
    if op=='rot90':
        assert np.max(abs(x-y))<1.e-7 and np.max(abs(y+y[::-1]))<1e-7
        v=np.rot90(v,-1)
    assert np.max(abs(x-u))<1.e-7
    dot=np.vdot(v,g)
    overlap=(abs(dot)**2)/(np.vdot(v,v).real*np.vdot(g,g).real)
    assert overlap<=1+1.e-9
    return float(overlap),float(np.angle(dot,deg=True))
def aligned(q):
    import numpy as np
    from verify_migration import readmon,pb
    d,r=resolve(q)
    assert sha(d/'out.mon')==q['monitor_sha256']
    assert sha(d/pb.field_name(d))==q['field_sha256']
    o=readmon(d/'out.mon');p=readmon(r/'out.mon')
    ids=np.searchsorted(p[:,0],o[:,0])
    assert np.array_equal(p[ids,0],o[:,0])
    ref=pb.powers(p[ids]);u=pb.powers(o)
    return d,o,u,ref,pb.db(u,ref)
def compare(a,b,op):
    import numpy as np
    d,m,u,r,F=aligned(a);g,n,v,s,G=aligned(b)
    assert m.shape==n.shape and np.array_equal(m[:,0],n[:,0])
    overlap,phase=field_overlap(d,g,op)
    rows={}
    for idx,sc in enumerate(SC):
        delta=G[:,idx]-F[:,idx]
        worst=int(np.argmax(abs(delta)))
        assert abs(F[-1,idx]-val(a,sc+'_db'))<1e-9 and abs(G[-1,idx]-val(b,sc+'_db'))<1e-9
        rows[sc]=dict(nominal_db=F[-1,idx],target_db=G[-1,idx],delta_db=delta[-1],
            peak_abs_db=abs(delta[worst]),at_um=m[worst,0],overlap=overlap,field_phase_deg=phase,
            max_odd_power_err=np.max(abs(n[:,3:5]-(m[:,3:5][:,::-1] if op=='rot90' else m[:,3:5]))),
            largest_window_err=np.max(abs(m[:,2]-n[:,2])),rows=len(m),
            first_reprojection_db=a['normalized_shape_'+sc+'_db'],second_reprojection_db=b['normalized_shape_'+sc+'_db'],
            normalized_source=a['input_fund'],normalized_target=b['input_fund'],file_a=a['path'],file_b=b['path'],
            monitor_a=a['monitor_sha256'],monitor_b=b['monitor_sha256'],field_a=a['field_sha256'],field_b=b['field_sha256'])
    return rows
def axis(by):
    fields,expected,source=tasks()
    checks=[];coverage=[]
    for key in expected:
        group,name,op,t,n2,t2=key
        a=by.get((name,t));b=by.get((n2,t2))
        rec=dict(zip(fields,key))
        legacy=key+('fund',) in source
        if legacy:
            results={sc:source[key+(sc,)] for sc in SC}
        elif a and b:
            f=PROJ/('axis_'+a['monitor_sha256'][:12]+'_'+b['monitor_sha256'][:12]+'_'+op+'.json')
            if not f.is_file():save(f,compare(a,b,op))
            results=load(f)
        else:results={}
        for sc in SC:
            q=dict(**rec,scope=sc,archive=legacy,observed=sc in results,
                version='2020.03' if legacy else side_pair(a,b))
            coverage.append(q)
            if sc not in results:continue
            v={**q,**results[sc]}
            base=group in ('scalar_square','exact_repeat')
            v.update(port_abs_pass=abs(val(v,'delta_db'))<=EPS,profile_pass=val(v,'peak_abs_db')<=EPS,
               common_shape_pass=val(v,'overlap')>.995,
               test_type='scalar_invariance' if base else 'semi_vector_sensitivity')
            checks.append(v)
    assert len(coverage)==132 and sum(q['archive'] for q in coverage)==54
    table(P/'axis_coverage.csv',coverage)
    table(P/'axis_checks.csv',checks)
    table(P/'axis_summary.csv',[
       dict(test=g,scope=s,expected=sum(q['test']==g and q['scope']==s for q in coverage),
            observed=len(v),old=sum(q['archive'] for q in v),max_abs_end_db=max((abs(val(q,'delta_db')) for q in v),default=None),
            max_profile_abs_db=max((val(q,'peak_abs_db') for q in v),default=None),
            min_shape_overlap=min((val(q,'overlap') for q in v),default=None))
       for g in sorted({r['test'] for r in coverage}) for s in SC for v in [[r for r in checks if r['test']==g and r['scope']==s]]])
    extra=[]
    for (name,t),b in by.items():
        if not name.startswith(('back_','rot90_','mx_','my_')):continue
        if side(b)!='2026':continue
        op,h=name.split('_');a=by.get((h,t))
        if not a or t not in ('M','F'):continue
        for sc in SC:
            extra.append(dict(id=h,transform=op,grid=t,scope=sc,baseline_db=a[sc+'_db'],control_db=b[sc+'_db'],
             control_minus_baseline_db=val(b,sc+'_db')-val(a,sc+'_db'),version=side_pair(a,b),
             comparison='reverse_mode_pair' if op=='back' and sc=='fund' else ('reverse_fixed_input' if op=='back' else 'transverse_symmetry'),
             evidence_a=evidence(a),evidence_b=evidence(b)))
    table(P/'direction_extension.csv',extra)
def parity(a,b,h,tier):
    import numpy as np
    from verify_migration import readmon,pb
    def logs(x):
        d,r=resolve(x)
        m=readmon(d/'out.mon');q=readmon(r/'out.mon')
        n=int(float(x.get('cartesian_75um_samples') or 76))
        p=pb.powers(m);u=pb.powers(q)
        assert np.allclose(np.diff(m[-n:,0]),np.diff(q[-n:,0]))
        return d,r,m,pb.db(p[-n:]/p[0],u[-n:]/u[0])
    d,r,m,x=logs(a);g,s,n,y=logs(b)
    assert np.array_equal(m[:,0],n[:,0]) and x.shape==y.shape
    from field_stream import mirrored
    ov,phase=mirrored(d/'out.fld',g/'out.fld')
    rov,rphase=mirrored(r/'out.fld',s/'out.fld')
    result=[]
    for j,k in enumerate(['fund','guided','window']):
        assert abs(x[-1,j]-val(a,k+'_db'))<1e-9 and abs(y[-1,j]-val(b,k+'_db'))<1e-9
        result.append(dict(id='V'+str(h),scope=k,dx_um=a['dx_um'],dz_um=a['dz_um'],positive_db=x[-1,j],negative_db=y[-1,j],
         end_delta_db=y[-1,j]-x[-1,j],largest_tail_station_delta_db=np.max(abs(y[:,j]-x[:,j])),rows=len(x),
         bend_positive=a['path'],bend_negative=b['path'],bend_positive_sha=a['monitor_sha256'],bend_negative_sha=b['monitor_sha256'],
         straight_positive=a['ref_path'],straight_negative=b['ref_path'],straight_positive_sha=a['reference_sha256'],straight_negative_sha=b['reference_sha256'],
         bend_reflected_field_overlap=ov,straight_reflected_field_overlap=rov,bend_phase_deg=phase,straight_phase_deg=rphase,
         version='2026',tier=tier,readout_excess=bool(max(pwr(a),pwr(b))>.0005),metering_failure=bool(k!='window' and max(qual(a,k),qual(b,k))>EPS),
         evidence_positive=evidence(a),evidence_negative=evidence(b)))
    return result
def verticals(new):
    old=[dict(q,version='2020.03',tier='LAB') for q in read(C/'vertical_with_late_350.csv')]
    assert len(old)==15
    vertical={(q['name'],q['tier']):q for q in new if q['group']=='vertical' and q.get('fund_db')}
    cur=[]
    for (k,t),a in vertical.items():
        if not k.endswith('_plus_D'):continue
        b=vertical.get((k.replace('plus','minus'),t))
        if not b:continue
        h=int(k.split('_')[0][1:])
        f=PROJ/f'parity_{h}_{t}.json'
        if not f.is_file():save(f,parity(a,b,h,t))
        cur.extend(load(f))
    table(P/'vertical_signed.csv',old+cur)
    merged={(q['id'],q['scope']):q for q in old+cur if q['tier']=='LAB'}
    table(P/'vertical_coverage.csv',[dict(id='V'+str(h),scope=sc,covered=('V'+str(h),sc) in merged,
        **{k:q.get(k) for k in ('version','positive_db','negative_db','end_delta_db','largest_tail_station_delta_db','bend_reflected_field_overlap')})
        for h in [50,100,150,200,250,300,350,400,450,700] for sc in ['fund','guided','window']
        for q in [merged.get(('V'+str(h),sc),{})]])
    candidates=[];tests=[];approval=[]
    transport={row['scope']:row for row in readq(P/'convergence.csv') if row['id']=='V450'}
    settings=['LAB125wide','LAB125ftbc','LAB125pml5','LAB125pml75']
    for sc in SC:
        for sign,direction in [('plus','positive'),('minus','negative')]:
            table0={t:q for (n,t),q in vertical.items() if n=='V450_'+sign+'_D'}
            historical=next(x for x in old if x['id']=='V450' and x['scope']==sc)
            oldval=val(historical,direction+'_db')
            if not table0:continue
            levels=['LAB125','LAB125F','LAB','LAB0875F']
            values={t:val(q,sc+'_db') for t,q in table0.items()}
            steps=[];bounds=[]
            comparisons=[('LAB125','LAB','dx'),('LAB125F','LAB0875F','dx'),('LAB125','LAB125F','dz'),('LAB','LAB0875F','dz')]
            comparisons.extend(('LAB125',v,'window' if v.endswith('wide') else 'boundary') for v in settings)
            for u,v,axis in comparisons:
                if u not in table0 or v not in table0:continue
                d=values[v]-values[u]
                (steps if axis in ('dx','dz') else bounds).append(abs(d))
                tests.append(dict(direction=direction,scope=sc,axis=axis,from_tier=u,to_tier=v,from_db=values[u],to_db=values[v],to_minus_from_db=d,
                      exceeds_005=abs(d)>EPS,evidence_a=evidence(table0[u]),evidence_b=evidence(table0[v])))
            if not set(levels).intersection(table0):continue
            tier=[t for t in levels if t in table0][-1];q=table0[tier]
            drift=ab(values.get('LAB'),oldval)
            ok=all(comparable(x,sc) for x in table0.values())
            parity_rows=[z for z in cur if z['scope']==sc and z['id']=='V450']
            error=max((abs(val(z,'end_delta_db')) for z in parity_rows),default=None)
            tail=max((abs(val(z,'largest_tail_station_delta_db')) for z in parity_rows),default=None)
            fail=(max(steps+bounds,default=0)>EPS or not ok or (drift is not None and drift>EPS) or
                  (error is not None and max(error,tail)>EPS))
            complete=len(steps)==4 and len(bounds)==4 and len(parity_rows)==8
            status='UNCONVERGED' if fail else ('CONVERGED' if complete else 'PARTIALLY_VALIDATED')
            contrast=transport.get(sc,{})
            frm_delta=ab(values[tier],val(contrast,'value_db'))
            fft_delta=ab(values[tier],val(contrast,'fft_F_db'))
            reason=[]
            if status!='CONVERGED':reason.append('Cartesian_grid_or_controls_open')
            if contrast.get('status')!='CONVERGED':reason.append('transported_frame_unconverged')
            if frm_delta is None or frm_delta>EPS:reason.append('transported_frame_gap')
            if fft_delta is None or fft_delta>EPS:reason.append('FFT_gap')
            approval.append(dict(id='V450',scope=sc,direction=direction,tier=tier,new_task=q['id'],status=status,complete=complete,
                 n_step_comparisons=len(steps),n_boundary_checks=len(bounds),n_signed_pairs=len(parity_rows),
                 max_pitch_step_db=max(steps,default=None),max_boundary_diff_db=max(bounds,default=None),
                 max_sign_diff_db=error,max_sign_tail_db=tail,legacy_replay_abs_db=drift,all_readout_ok=ok,
                 transported_frame_gap_db=frm_delta,FFT_F_gap_db=fft_delta,eligible_for_replacement=not reason,
                 decision=' '.join(reason) or 'all_tests_pass',evidence=evidence(q)))
            candidates.append(dict(id='V450',scope=sc,value_db=values[tier],tier=tier,version='2026',evidence_path=evidence(q),
                monitor_sha256=q['monitor_sha256'],old_db=oldval,new_minus_old_db=values[tier]-oldval,
                max_adjacent_post_C_db=max(steps,default=None),status=status,max_same_grid_control_db=max(bounds,default=None),
                direction=direction,eligible_for_replacement=not reason,decision=' '.join(reason) or 'all_tests_pass',
                fft_cross_difference_db=fft_delta,model='Cartesian_TAPER_ARC',same_grid_tests=len(bounds),complete_dx_dz=len(steps)==4,legacy_replay_abs_db=drift))
    table(P/'V450_cartesian_checks.csv',tests)
    table(P/'V450_cartesian_decision.csv',approval)
    return candidates
def update(a,n,by):
    axis(by)
    return verticals(n)
if __name__=='__main__':
    data=old();n=native()
    update(data,n,get_pairs(data,n)[0])
