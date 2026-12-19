"""Dynamic read of P1/H/P4 axial timing only. Run --verify to authenticate all raw files."""
from p1h_faces import *
import sys
CACHE=TIME/'steady_cache'
PLAN=A/'p1h_steady_plan.csv'
MAP=TIME/'steady_through_map.csv'
def expect(tick,mean):
    return tick-mean if mean is not None and tick is not None else None
def read_group(p,cases,registered,jobs,refresh,signature):
    plans={r['role']:r for r in p};masks=defaultdict(dict)
    for pc in cases:masks[pc['role']][pc['ordinal'],pc['signal']]=pc
    assert set(masks)==set(plans)=={'control','pair'}
    raw={};key=[signature,uid(p),uid(cases)]
    for r in p:
        k=r['task']
        if k not in registered:continue
        d=ROOT/jobs[k][1]['cwd']
        assert (ROOT/r['deck']).parent==d
        raw[r['role']]=d
        key.extend([k,sha(d/'task.json')])
    path=CACHE/(uid(list(plans))[:8]+'_'+uid(p)[:20]+'.json')
    if path.exists()and not refresh:
        rep=jread(path)
        if rep['key']==key:return rep
    curves=defaultdict(dict);proof=[];paired=[]
    for role,d in raw.items():
        r=plans[role];k=r['task'];active=role=='pair'
        t,read,doc,m=scalar(d,k,r['deck_sha'])
        assert abs(float(t[-1])-float(r['ct']))<.8
        meta=log_metadata((d/'log.txt').read_text(errors='replace'))
        dt=meta['dt_auto']or float(r['dt'] or 'nan')
        ng0=ng(float(r['h']),dt,NEFF)
        for (ord_,signal),q in masks[role].items():
            a,b=map(int,(q['cindex_p1'],q['cindex_p2']))
            assert m[a]==m[b]==(128 if signal=='net'else 1024)
            pin=read(a);pout=read(b)
            res,loss=report(t,pin,pout)
            opp=q['cindex_p1_return']
            err=None
            if signal=='net'and opp:
                assert m[int(opp)]==128
                rev=read(int(opp))
                err=float(np.nanmax(np.abs(pin+rev)))
            travel=float(q['P2_z_um'])-float(q['P1_z_um'])
            mean=ng0*travel if ng0 is not None else None
            measured=res['delay_50_ct']
            detail=dict(family=r['family'],case_id=r['case_id'],role=role,task=k,angle=r['angle'],h=r['h'],ct=r['ct'],actual_dt=dt,
                  ordinal=ord_,signal=signal,aperture_gap_um=q['gap_um'],aperture_geometrically_clear=float(q['gap_um'])>1.e-8,
                  source_z=r['nominal_source_um'],p1_z=q['P1_z_um'],p2_z=q['P2_z_um'],cindex_p1=a,cindex_p2=b,
                  p1_backward_net_cIndex=opp if signal=='net'else None,opposite_net_sum_abs_max=err,
                  nominal_delay_ct=mean,observed_delay_minus_nominal_ct=expect(measured,mean),
                  estimated_ng=ng0,observed_ng=measured/travel if measured is not None else None,
                  **res,through_time_check=through_screen(res,active),no_branch_approval=True,
                  design_sha=doc['inputs']['design.ind'],monitor_sha=doc['outputs']['out.tmn'])
            proof.append(detail)
            curves[(ord_,signal)][role]=t,loss,detail
    for (ord_,signal),duo in curves.items():
        if len(duo)!=2:continue
        (u,blank,q),(v,dev,w)=[duo[x]for x in ('control','pair')]
        assert np.array_equal(u,v)
        assert all(q[i]==w[i] for i in ('source_z','p1_z','p2_z','h','ct','actual_dt','angle'))
        result=subtract(u,blank,dev);span96=result['tail_il_96period_db_span']
        balanced=span96 is not None and span96<=.005
        both=all(a['through_time_check']=='Pass_axial_signal_only'for a in [q,w])
        paired.append(dict(family=q['family'],case_id=q['case_id'],control=q['task'],pair=w['task'],angle=q['angle'],h=q['h'],ct=q['ct'],
          ordinal=ord_,signal=signal,p1_z=q['p1_z'],p2_z=q['p2_z'],gap_um=q['aperture_gap_um'],
          source_z=q['source_z'],control_delay_50=q['delay_50_ct'],active_delay_50=w['delay_50_ct'],
          blank_span96=q['tail_96period_db_span'],active_span96=w['tail_96period_db_span'],
          blank_metric_db=q['tail_net_db'],active_metric_db=w['tail_net_db'],**result,paired_stable96=balanced,
          blank_time_check=q['through_time_check'],active_time_check=w['through_time_check'],
          difference_only_cancellation=balanced and not both,
          has_time_and_aperture_screen=(balanced and both and q['aperture_geometrically_clear'] and signal=='net'),
          accepted_branch_power=False,qualifier='time check at fixed geometry and fixed grid only'))
    rep=dict(key=key,roles=proof,pairs=paired)
    save(path,rep)
    return rep
def verify_03(jobs,refresh,signature):
    marker=CACHE/'03.json';src=B/'transient/arrival.csv'
    deps=[signature,sha(src)]
    if marker.is_file()and not refresh:
        obj=jread(marker)
        if obj['key']==deps:return obj['result']
    res=reference(jobs)
    save(marker,dict(key=deps,result=res))
    return res
def process(refresh=False):
    jobs=load_jobs()
    sets=defaultdict(list);links=defaultdict(list);issues=[];native=[];pairs=[]
    for r in rows(PLAN):
        if r['engine']=='fullwave'and r['registered']=='True':sets[(r['family'],r['case_id'])].append(r)
    for r in rows(MAP):links[(r['family'],r['case_id'])].append(r)
    done={k for k,(state,spec)in jobs.items()if state=='COMPLETED'}
    signature=[sha(Path(__file__)),sha(A/'p1h_waveform.py'),sha(A/'p1h_measure.py')]
    for key,p in sets.items():
        if not any(r['task']in done for r in p):continue
        try:
            rec=read_group(p,links[key],done,jobs,refresh,signature)
            native.extend(rec['roles']);pairs.extend(rec['pairs'])
        except Exception as e:
            issues.append(dict(case=str(key),reason=repr(e),detail=traceback.format_exc()))
    try:cross=verify_03(jobs,refresh,signature)
    except Exception as e:
        cross=None
        issues.append(dict(case='03_transient',reason=repr(e),detail=traceback.format_exc()))
    output(TIME/'steady_issues.csv',issues,['case','reason','detail'])
    if native:output(A/'p1h_steady_roles.csv',native)
    if pairs:output(A/'p1h_steady_pairs.csv',pairs)
    q=dict(pairs_at_plan=len(sets),paired_samples=len(pairs),observed_role_planes=len(native),
           eligible_net_screens=sum(r['has_time_and_aperture_screen']for r in pairs),
           n_time_screen_confounders=sum(r['difference_only_cancellation']for r in pairs),
           native_roles=len(set((r['family'],r['case_id'],r['role'])for r in native)),
           n_unique_native=len(set(r['task']for r in native)),crosscheck=cross,issues=len(issues),
           rule='Net through only: >=96 periods after t90, through drift <=0.005 dB each role and active-minus-blank drift <=0.005 dB, blank <=0.005 dB from unity, no window intersection. No FDTD field or branch certification.')
    save(TIME/'steady_checks.json',q);print(q)
    if issues and refresh:raise ValueError(issues[:2])
if __name__=='__main__':process('--verify'in sys.argv)

