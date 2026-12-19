"""Audit conditional terminal predictions against uncut and new native observations.

Raw relative transfers use the same cut and output stations. No propagation
charge enters a suffix. A calibrated ranking in this module is a sensitivity
of the observed upstream powers, never an independently simulated whole route.
"""
from aggregate import *
from datetime import datetime
A=B/'terminal_models'
SCOPES=('fund','guided','window')
def db(p,q):return -10.*math.log10(float(p)/float(q))
def wrap(v):return (v+180.)%360.-180.
def crossing(a,b,c):
    r=math.hypot(b,c)
    if r<1.e-18 or abs(a)>r:return []
    center=math.degrees(math.atan2(c,b));offset=math.degrees(math.acos(-a/r))
    return [wrap(center+z) for z in (offset,-offset)]
def harmonic(v):
    return tuple(val(v,k) for k in ('odd_mean_power','odd_cos','odd_sin'))
def response(h,angle=0.):
    a,b,c=h;t=math.radians(angle)
    return a+b*math.cos(t)+c*math.sin(t)
def sensitivity(q):
    a,b,c=harmonic(q);r=math.hypot(b,c)
    assert a>r and abs(response((a,b,c))-val(q,'out'))<1.e-10
    tests=[x for shift in (-EPS,EPS) for x in crossing(a-(a+b)*10.**(-shift/10),b,c)]
    return min(map(abs,tests)) if tests else None
def panel(items,plan):
    evidence=[];closure=[];quality=[];science=[]
    for dim in plan['dimensions']:
        key='bfit_tail_sem_'+str(dim)
        if key not in items:continue
        d,m=items[key];info=load(d/'diagnostics.json')
        for k in ('predictions.csv','modal_response.csv','closure.csv','overlaps.csv','diagnostics.json'):
            assert sha(d/k)==m['outputs'][k]
        assert sha(d/'input.json')==m['inputs']['input.json']
        assert info['plan']==sha(A/'plan.json') and info['code']==sha(P/'suffix_sem.py')
        assert info['code'] in m['source_hashes'].values() and m['start']>datetime.fromisoformat(plan['preregistration_utc']).timestamp()
        assert info['minimum_overlap']>.998 and info['max_off_diagonal']<.001
        assert info['closure_db']<plan['replay_limit_db'] and info['linearity']<1.e-8
        assert info['predictions']==180 and info['responses']==540 and info['closure_cases']==72
        ev=(d/'predictions.csv').relative_to(R).as_posix()
        quality.append(dict(id=key,dim=dim,**info,started=m['start'],closed=m['end'],raw=m['outputs']['predictions.csv'],evidence=ev))
        science.append(dict(id=key,status='PARTIALLY_VALIDATED',evidence=ev,
             reason='标量谱元尾段复振幅交叉，已复核相位基准、叠加关系和全场闭合。与原生的逐项偏差另列。'))
        for kind,rows in [('predictions',evidence),('closure',closure)]:
            for q in read(d/(kind+'.csv')):
                assert val(q,'dim')==dim and q['scope'] in SCOPES and q['method'] in plan['orders']
                reconstructed=sum(val(q,z) for z in q if z.startswith(('p_','cross_')))
                assert abs(reconstructed-val(q,'out'))<1.e-9
                if kind=='predictions':
                    assert abs(val(q,'raw_transfer_db')-db(q['out'],q['input']))<1.e-10
                    assert abs(val(q,'diagonal_transfer_db')+val(q,'interference_db')-val(q,'raw_transfer_db'))<1.e-10
                rows.append(dict(**q,id=key,smallest_odd_turn_005_deg=sensitivity(q),prediction_closed=m['end'],
                    evidence=(d/(kind+'.csv')).relative_to(R).as_posix(),source_hash=m['outputs'][kind+'.csv']))
    return evidence,closure,quality,science
def historical(plan):
    """Actual native powers at cut and terminal. No synthetic normalisation."""
    refs={}
    for path in [B/'phase118/historical_input_states.csv',B/'phase610/M/source.csv']:
        for q in read(path):
            hist=q['tier'];local=hist in ('M','U');name=hist*2 if local else hist;label='118' if local else hist+'_610'
            assert q['monitor_sha256']==plan['inputs'][name]['source_sha']
            for sc in SCOPES:
                refs[name,label,sc]=dict(route_id=label,history=name,scope=sc,source=q['monitor_sha256'],
                     grid=hist if local else 'M',version='2020.03' if local else '2026',
                     cut_um=val(q,'z_um'),length_um=val(q,'final_z_um')-val(q,'z_um'),raw_transfer_db=db(q['final_'+sc],q[sc]),
                     omitted_input=val(q,'omitted_window'),actual_input=val(q,sc),actual_output=val(q,'final_'+sc))
    for k in ('209','421'):
        z=plan['inputs'][k];f=R/z['source'];a=load(f.parent/'case.json');native=load(P/'analysis_cache'/(a['id']+'.json'))
        assert z['source_sha']==native['monitor_sha256'] and native['tier']=='F'
        for sc in SCOPES:
            refs[k,k,sc]=dict(route_id=k,history=k,scope=sc,source=z['source_sha'],grid='F',version='2026',
                     cut_um=z['z_cut'],length_um=val(native,'z_end_um')-z['z_cut'],raw_transfer_db=db(native['end_'+sc],z[sc]),
                     omitted_input=z['window']-z['guided'],actual_input=z[sc],actual_output=native['end_'+sc])
    assert len(refs)==21
    return refs
def compare_predictions(pred,plan,ref,new):
    history=[];prospective=[];look={q['id']:q for q in new}
    targets={(q['input'],q['target']):q for q in plan['targets']}
    for q in pred:
        h=q['history'];t=q['target'];sc=q['scope']
        raw=val(q,'raw_transfer_db')
        details=dict(history=h,target=t,method=q['method'],dim=q['dim'],scope=sc,
              predicted_transfer_db=raw,prediction_closed=q['prediction_closed'],forecast_sha=q['source_hash'],
              evidence=q['evidence'],diagonal_transfer_db=q['diagonal_transfer_db'],interference_db=q['interference_db'])
        z=ref.get((h,t,sc))
        if z:
            err=raw-z['raw_transfer_db'];dz=val(q,'measured_length_um')-z['length_um']
            history.append(dict(**details,native_transfer_db=z['raw_transfer_db'],transfer_error_db=err,
                 diagonal_error_db=val(q,'diagonal_transfer_db')-z['raw_transfer_db'],
                 station_error_um=dz,within005=abs(err)<=EPS and abs(dz)<=.05,native_sha=z['source'],
                 native_grid=z['grid'],native_version=z['version'],omitted_input=z['omitted_input'],blind=False))
        if q['kind']=='retrospective':continue
        task=targets[h,t]
        for k in task['native']:
            v=look.get(k);note=dict(**details,native_id=k,registration_status=task['state_at_registration'][k])
            if v is not None:
                assert v['incident_sha256']==task['incident_sha']==q['incident_sha']
                dz=val(q,'measured_length_um')-val(v,'z_end_um')
                blind=val(v,'begin_epoch')>q['prediction_closed'] and task['state_at_registration'][k]=='NOT_STARTED'
                native=db(v['end_'+sc],v['input_'+sc])
                valid=v['status']==look[v['reference']]['status']=='PARTIALLY_VALIDATED'
                err=raw-native
                note.update(available=True,blind=blind,native_start_epoch=val(v,'begin_epoch'),native_sha=v['monitor_sha256'],
                   alignment_delta_um=dz,scope_qualified=valid and abs(dz)<=.05,
                   native_transfer_db=native,prediction_error_db=err,within005=abs(err)<=EPS and valid and abs(dz)<=.05)
            else:note.update(available=False)
            prospective.append(note)
    return history,prospective
def effects(pred,original):
    groups=defaultdict(dict)
    for q in pred:groups[q['dim'],q['method'],q['scope']][q['history'],q['target']]=q
    table_rows=[]
    for (n,method,sc),group in groups.items():
        for a,b in [('M','U'),('O0','O2'),('O1','O2'),('O0','O1')]:
            if a=='M':
                keys=[(x,'118') for x in ('MM','MU','UM','UU')]
                f='amplitude';g='phase';route='118'
            else:
                keys=[(h,t+'_610') for h,t in [(a,a),(a,b),(b,a),(b,b)]]
                f='history';g='geometry';route='610'
            aa,ab,ba,bb=[val(group[k],'raw_transfer_db') for k in keys]
            first=(ba-aa+bb-ab)/2;second=(ab-aa+bb-ba)/2
            assert abs(first+second-(bb-aa))<1.e-11
            u,v=[original[(*k,sc)]['raw_transfer_db'] for k in (keys[0],keys[-1])]
            err=bb-aa-(v-u)
            table_rows.append(dict(route=route,dim=n,method=method,scope=sc,contrast=b+'-'+a,
                 first_factor=f,second_factor=g,aa_db=aa,ab_db=ab,ba_db=ba,bb_db=bb,
                 first_db=first,second_db=second,interaction_db=bb-ab-ba+aa,diagonal_delta_db=bb-aa,
                 historical_delta_db=v-u,difference_error_db=err,historical_difference_within005=abs(err)<=EPS,
                 first_diagonal_error_db=aa-u,second_diagonal_error_db=bb-v,
                 both_historical_arms_within005=max(abs(aa-u),abs(bb-v))<=EPS,
                 component_share=second/(bb-aa) if abs(bb-aa)>1.e-10 else None))
    return table_rows
def uncertainty(pred,original):
    """Matched raw transfer calibration for #610 and two odd-mode stress models.
    Both retained odd components get the same turn. Different routes can
    experience either common or independent changes. All other inputs fixed.
    """
    groups=defaultdict(dict);out=[]
    observed={q['board']:q for q in readq(B/'direct_610_efficiency.csv') if q['tier']=='M'}
    for q in pred:
        h=q['history'];t=q['target'];sc=q['scope']
        if t!=h+'_610' or sc=='window':continue
        base=val(observed[h],sc+'_total_db')
        fixed=base-original[h,t,sc]['raw_transfer_db']
        x=tuple(w*10**(-fixed/10)/val(q,'input') for w in harmonic(q))
        assert abs(db(response(x),1)-fixed-val(q,'raw_transfer_db'))<1.e-10
        groups[q['dim'],q['method'],sc][h]=(x,base)
    for (dim,method,scope),v in groups.items():
        for a,b in [('O0','O2'),('O1','O2'),('O0','O1')]:
            (x,b0),(y,a0)=v[b],v[a]
            X,C,S=x;Y,D,T=y
            limits=[db(response(x,u),response(y,u)) for u in [0.,180.,*crossing(S*D-C*T,S*Y-X*T,X*D-C*Y)]]
            rx=math.hypot(C,S);ry=math.hypot(D,T)
            lo=db(X+rx,Y-ry);hi=db(X-rx,Y+ry)
            assert lo-1.e-9<=min(limits)<=max(limits)<=hi+1.e-9
            common=crossing(X-Y,C-D,S-T)
            out.append(dict(dim=dim,method=method,scope=scope,contrast=b+'-'+a,actual_total_delta_db=b0-a0,
                     conditional_delta_db=limits[0],conditional_minus_actual_db=limits[0]-(b0-a0),
                     common_min_db=min(limits),common_max_db=max(limits),independent_min_db=lo,independent_max_db=hi,
                     common_flip=min(limits)<0<max(limits),independent_flip=lo<0<hi,
                     nearest_common_tie_deg=min(map(abs,common)) if common else None,
                     outside_005_same_direction=lo>EPS or hi<-EPS,eligible_for_replacement=False))
    return out
def grid_scan(pred):
    by=defaultdict(dict);out=[]
    for q in pred:
        key=(q['history'],q['target'],q['method'],q['scope'])
        by[key][int(q['dim'])]=q
    for (h,t,m,s),v in by.items():
        for field in ('raw_transfer_db','interference_db','peak_to_trough_db'):
            levels={k:val(q,field) for k,q in v.items()}
            changes=[levels[b]-levels[a] if a in levels and b in levels else None for a,b in [(24,28),(28,32)]]
            out.append(dict(history=h,target=t,method=m,scope=s,measurement=field,n_basis=len(v),
                basis_24=levels.get(24),basis_28=levels.get(28),basis_32=levels.get(32),
                step_24_to_28_db=changes[0],step_28_to_32_db=changes[1],
                both_steps_within005=max(map(abs,changes))<=EPS if len(v)==3 else None))
    return out
def update(new,items):
    if not (A/'plan.json').exists():return
    plan=load(A/'plan.json')
    pred,closure,quality,science=panel(items,plan)
    if not pred:return
    orig=historical(plan)
    actual,forecast=compare_predictions(pred,plan,orig,new)
    for k,q in [('quality',quality),('full_field_closure',closure),('conditional',pred),
               ('historical',list(orig.values())),('historical_errors',actual),('forecasts',forecast),
               ('factorial',effects(pred,orig)),('phase_ranges_610',uncertainty(pred,orig)),('basis_check',grid_scan(pred))]:
        table(A/(k+'.csv'),q)
    table(B/'terminal.science.csv',science)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
