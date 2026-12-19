"""Paired optical and receiver ledgers for the three continuous #610 measurements.

Audits native monitor records against their exact straight-reference stations.
An optional diagonal, mode-selective receiver acts on orthogonal modal powers.
No coherent recombination is assumed, and no physical receiver model is fitted.
"""
from aggregate import *
import itertools
def db(p):return -10.*math.log10(p)
def power(d):return 10**(-d/10.)
def point_check(q,ref):
    """Independently re-read the monitor, never extrapolating a reference plane."""
    token=P/'analysis_cache'/('ports_'+q['id']+'.json')
    digest=sha(Path(__file__))
    if token.exists():
        data=load(token)
        if data['source_sha']==digest and data['monitor']==q['monitor_sha256'] and data['ruler']==ref['monitor_sha256']:
            return data
    import numpy as np
    from verify_migration import readmon
    p=R/q['path'];r=R/ref['path']
    assert sha(p/'out.mon')==q['monitor_sha256'] and sha(r/'out.mon')==ref['monitor_sha256']==q['reference_sha256']
    a=load(p/'case.json');b=load(r/'case.json')
    assert a['basis_sha256']==b['basis_sha256']
    assert all(a['settings'].get(k)==b['settings'].get(k) for k in set(a['settings'])|set(b['settings']) if k!='length_um')
    f=readmon(p/'out.mon');g=readmon(r/'out.mon')
    assert len(g)>=len(f) and np.array_equal(f[:,0],g[:len(f),0])
    assert int(q['ref_row'])==len(f)-1
    lead=val(q,'lead_um');L=val(q,'length_mm')
    assert abs(1.e3*L+2*lead-val(q,'profile_length_um'))<1.e-7
    assert abs(1.e3*L-sum(z[0] for z in a['sequence']))<1.e-7
    assert abs(L-a['details']['analytic'][-1]['s1_mm'])<1.e-9
    assert abs(.05*L/10-val(q,'propagation_db'))<1.e-11
    for deck in (p,r):
        assert sha(deck/'design.ind')==load(deck/'case.json')['design_sha256']
        for k in ('alpha','background_alpha'):
            values=re.findall(r'(?m)^\s*'+k+r'\s*=\s*([-0-9.eE+]+)',(deck/'design.ind').read_text(encoding='ascii'))
            assert values and set(map(float,values))=={0.}
    def modes(x):return np.column_stack((x[:,1],x[:,1]+x[:,3]+x[:,4],x[:,2]))
    X=modes(f);Y=modes(g[:len(f)])
    assert np.max(abs(X[0]-Y[0]))<1.e-9 and max(abs(X[0]-1))<1.e-8
    d=-10.*np.log10((X/X[0])/(Y/Y[0]))
    plane=f[:,0]>=1.e3*L+lead-1.e-5
    data=dict(id=q['id'],reference=q['reference'],version=q['version'],source_sha=digest,
       monitor=q['monitor_sha256'],ruler=ref['monitor_sha256'],ref_rows=len(g),used_ref_row=len(f)-1,
       profile_um=val(q,'profile_length_um'),station_um=float(f[-1,0]),reference_station_um=float(g[len(f)-1,0]),
       max_mismatch_um=float(np.max(abs(f[:,0]-g[:len(f),0]))),z_offset_um=val(q,'z_error_um'),
       length_mm=L,lead_in_um=lead,lead_out_um=lead,
       n_output_samples=int(plane.sum()),output_position_span_um=float(np.ptp(f[plane,0])),
       incident_power=float(X[0,0]),oddX_power=float(f[-1,3]),oddY_power=float(f[-1,4]),native_alpha_db_cm=0.,
       extra_rate_db_cm=.05,propagation_db=val(q,'propagation_db'),reference_full_drift_db=val(ref,'reference_drift_db'))
    alpha=power(data['propagation_db'])
    for i,k in enumerate(('fund','guided','window')):
        nominal=float(d[-1,i])
        assert abs(nominal-val(q,k+'_db'))<1.e-10
        shift=float(np.ptp(d[plane,i]))
        if k!='window':assert abs(shift-val(q,'monitor_shift_'+k+'_db'))<1.e-10
        data.update({k+'_device_raw':float(X[-1,i]),k+'_reference_raw':float(Y[-1,i]),
           k+'_reference_drift_db':db(float(Y[-1,i]/Y[0,i])),k+'_efficiency':power(nominal),
           k+'_efficiency_total':alpha*power(nominal),k+'_excess_db':nominal,k+'_total_db':nominal+data['propagation_db'],
           k+'_output_span_db':shift,k+'_deembedding_residual_db':nominal-val(q,k+'_db')})
        if k!='window':data[k+'_readout_db']=shift+abs(val(q,'normalized_shape_'+k+'_db'))
    diff=data['guided_efficiency_total']-data['fund_efficiency_total']
    for k in ('oddX','oddY'):
        data[k+'_total']=diff*data[k+'_power']/(data['oddX_power']+data['oddY_power'])
    assert abs(diff-data['oddX_total']-data['oddY_total'])<1.e-12
    data['status']=q['status']
    save(token,data);return data
def groups(q,label,rows):
    """Arc intervals and straight transitions at measured internal planes."""
    a=load(R/q['path']/'case.json')['details']['analytic']
    indices=sorted([x for x in rows if x['version']=='2026' and x['monitor_sha256']==q['monitor_sha256']
                and x['tier']==q['tier'] and x['route_id']=='610' and x['board']==q['board']],key=lambda x:int(x['segment']))
    if not indices:return []
    assert len(indices)==len(a) and len(a) in (14,17)
    assert [v['kind'] for v in a[-3:]]==['vertical_arc','vertical_arc','line3']
    assert [v['kind'] for v in a[6:8]]==['vertical_arc']*2
    parts=[('entry_descent',0,3),('first_planar_and_run',3,6),('middle_rise',6,8),
           ('through_second_planar',8,len(a)-3),('last_rise',len(a)-3,len(a)-1),('outgoing_straight',len(a)-1,len(a))]
    totals=defaultdict(float);out=[]
    for stage,start,end in parts:
        g=indices[start:end]
        z=dict(board=label,tier=q['tier'],stage=stage,first_segment=start,last_segment=end-1,
            n_arc=sum(r['kind']!='line3' for r in a[start:end]),
            dz_um=1.e3*(a[end-1]['q'][2]-a[start]['p'][2]),
            length_mm=a[end-1]['s1_mm']-a[start]['s0_mm'],
            input_fund=val(g[0],'input_fund'),output_fund=val(g[-1],'output_fund'),
            input_odd=val(g[0],'input_odd'),output_odd=val(g[-1],'output_odd'),
            monitor=q['monitor_sha256'],source=q['id'])
        for name,k in [('fund_db','change_monitor_db'),('guided_db','guided_raw_db'),('window_db','change_window_db'),
                       ('odd_fraction_db','change_odd_fraction_db'),('outside_fraction_db','change_outside_fraction_db')]:
            z[name]=sum(val(v,k) for v in g)
            totals[name]+=z[name]
        assert abs(z['fund_db']-db(z['output_fund']/z['input_fund']))<1.e-11
        z['cumulative_fund_db']=totals['fund_db'];z['cumulative_guided_db']=totals['guided_db']
        out.append(z)
    vals={k+'_db':val(q,k+'_db')-totals[k+'_db'] for k in ('fund','guided','window')}
    out.append(dict(board=label,tier=q['tier'],stage='ports_and_straight_reference',**vals,
       odd_fraction_db=vals['fund_db']-vals['guided_db'],outside_fraction_db=vals['guided_db']-vals['window_db'],
       cumulative_fund_db=val(q,'fund_db'),cumulative_guided_db=val(q,'guided_db'),monitor=q['monitor_sha256'],source=q['id']))
    return out
def crossing(f,g):
    if f*g>0 or abs(f-g)<1.e-13:return None
    return f/(f-g)
def receiver(t,pair):
    cases=[];curves=[]
    for trial,ref in [('O2','O0'),('O2','O1'),('O1','O0')]:
        if trial not in pair or ref not in pair:continue
        a,b=pair[trial],pair[ref]
        assert a['ruler']==b['ruler']
        def delta(k):return a[k]-b[k]
        f=delta('fund_efficiency_total');g=delta('guided_efficiency_total')
        x=delta('oddX_total');y=delta('oddY_total')
        assert abs(f+x+y-g)<1.e-12
        shifts=[];all_cases=[]
        for signs in itertools.product((-1,1),repeat=4):
            trial_f,ref_f,trial_g,ref_g=[z[k+'_efficiency_total']*power(sign*z[k+'_readout_db'])
                 for (z,k),sign in zip([(a,'fund'),(b,'fund'),(a,'guided'),(b,'guided')],signs)]
            e1=trial_f-ref_f;e2=trial_g-ref_g;all_cases.append((e1,e2))
            h=crossing(e1,e2)
            if h is not None:shifts.append(h)
        def recv(q,eta):return (1.-eta)*q['fund_efficiency_total']+eta*q['guided_efficiency_total']
        def price(k):return -10*delta(k+'_excess_db')/delta('length_mm')
        common=dict(tier=t,contrast=trial+'-'+ref)
        cases.append(dict(**common,delta_fund_total_db=delta('fund_total_db'),delta_guided_total_db=delta('guided_total_db'),
           power_difference_intercept=f,power_difference_oddX=x,power_difference_oddY=y,
           eta_equal_loss=crossing(f,g),eta_readout_min=min(shifts,default=None),eta_readout_max=max(shifts,default=None),
           n_readout_corners_with_crossing=len(shifts),n_corners=len(all_cases),
           fundamental_break_even_rate_db_cm=price('fund'),guided_break_even_rate_db_cm=price('guided'),
           higher_fund_delivery=trial if f>0 else ref,higher_guided_delivery=trial if g>0 else ref,
           guided_separation_gt_005=abs(delta('guided_total_db'))>EPS+a['guided_readout_db']+b['guided_readout_db'],
           both_checked=all(q['status']=='PARTIALLY_VALIDATED' for q in (a,b)),
           trial_source=a['id'],ref_source=b['id'],ruler=a['ruler']))
        for k in range(101):
            eta=k/100;u,v=recv(a,eta),recv(b,eta)
            corners=[(1-eta)*u0+eta*u1 for u0,u1 in all_cases]
            curves.append(dict(**common,odd_efficiency=eta,trial_power=u,ref_power=v,delta_power=u-v,
               delta_loss_db=db(u/v),delta_power_readout_lo=min(corners),delta_power_readout_hi=max(corners)))
    return cases,curves
def update(new):
    reg=readq(B/'direct_610.csv')
    if not reg:return
    by={a['id']:a for a in new}
    stages=readq(B/'power_segments.csv');pts=[];links=[];contrast=[];curves=[]
    for t in ('M','F','U'):
        paired={}
        for q in reg:
            if q['tier']!=t:continue
            g=by[q['id']];r=by[g['reference']]
            z=dict(board=q['board'],tier=t,**point_check(g,r))
            assert abs(z['fund_total_db']-val(q,'total_db'))<1.e-10
            assert abs(z['guided_total_db']-val(q,'guided_total_db'))<1.e-10
            pts.append(z);paired[q['board']]=z
            links.extend(groups(g,q['board'],stages))
        c,e=receiver(t,paired);contrast.extend(c);curves.extend(e)
    for name,data in [('efficiency',pts),('stages',links),('receiver_thresholds',contrast),('receiver_curves',curves)]:
        if data:table(B/f'direct_610_{name}.csv',data)
if __name__=='__main__':update(native())
