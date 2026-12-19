"""Measured, matched-launch comparisons at the second bend. Never added to the bend library."""
from aggregate import *
D=P/'handoff'
LAMBDA_UM=1.31
def wraps(theta):return (theta+180)%360-180
def compare(n):
    source={q['incident_sha256']:q for q in read(D/'launches.csv')}
    assert len(source)==4
    jobs={q['id']:q for q in n if q['group']=='handoff'}
    rows=[];effects=[];available=[]
    for q in jobs.values():
        r=source[q['incident_sha256']]
        rid=int(r['source_rid'])
        assert r['trial']==q['mixed_trial'] and r['nominal_id'] in (H209,H421)
        if not q.get('fund_db'):continue
        ref=jobs[q['reference']]
        assert q['incident_sha256']==ref['incident_sha256']
        launch_ok=all(abs(val(v,'mixed_phase_error_deg'))<=.5 and val(v,'mixed_power_error')<=.0005 for v in (q,ref))
        valid=launch_ok and all(v['status']=='PARTIALLY_VALIDATED' for v in (q,ref))
        for sc in ('fund','guided','window'):
            raw_in=val(r,'raw_fft_input_window')
            f0=val(r,'fft_input_fund');fy=val(r,'fft_input_oddY')
            raw_in*=dict(fund=f0,guided=f0+fy,window=1.)[sc]
            fft=-10*math.log10(val(r,'fft_exit_'+sc)/raw_in)
            bpm=-10*math.log10(val(q,'end_'+sc)/val(q,'input_'+sc))
            straight=-10*math.log10(val(ref,'end_'+sc)/val(ref,'input_'+sc))
            d=dict(id=q['id'],source_rid=rid,trial=r['trial'],tier=q['tier'],scope=sc,valid=valid,
               source_phase_shift_deg=r['source_phase_shift_deg'],launch_ok=launch_ok,
               launch_y_deg=q['input_y_odd_phase_deg'],launch_error_deg=q['mixed_phase_error_deg'],
               launch_power_error=q['mixed_power_error'],launch_y_power=q['input_y_odd'],
               native_status=q['status'],reference_status=ref['status'],fft_f_transfer_db=fft,bpm_transfer_db=bpm,
               bpm_minus_fft_db=bpm-fft,matched_straight_transfer_db=straight,bpm_deembedded_db=val(q,sc+'_db'),
               bpm_input=val(q,'input_'+sc),bpm_exit=val(q,'end_'+sc),fft_input=raw_in,fft_exit=val(r,'fft_exit_'+sc),
               requested_terminal_um=q['profile_length_um'],actual_terminal_um=q['z_end_um'],
               incident_sha256=q['incident_sha256'],fft_fields_sha256=r['source_sha256'],
               evidence=evidence(q),ref_evidence=evidence(ref))
            rows.append(d)
    rows.sort(key=lambda r:(r['source_rid'],r['scope'],r['tier'],r['trial']))
    table(D/'comparisons.csv',rows)
    by={(q['source_rid'],q['tier'],q['scope'],q['trial']):q for q in rows}
    for rid,fine in [(209,'U'),(421,'X')]:
        for t in ('M','F',fine):
            a=by.get((rid,t,'fund','raw'));b=by.get((rid,t,'fund','rot'))
            available.append(dict(source_rid=rid,tier=t,raw_device=a['id'] if a else None,rot_device=b['id'] if b else None,
                both_available=bool(a and b),both_pass_readout=bool(a and b and a['valid'] and b['valid'])))
            if not a or not b:continue
            for sc in ('fund','guided','window'):
                x,y=[by[rid,t,sc,u] for u in ('raw','rot')]
                phase=wraps(float(y['launch_y_deg'])-float(x['launch_y_deg']))
                effect=y['bpm_transfer_db']-x['bpm_transfer_db']
                fft=y['fft_f_transfer_db']-x['fft_f_transfer_db']
                ok=x['valid'] and y['valid']
                effects.append(dict(source_rid=rid,tier=t,scope=sc,raw=x['id'],rotated=y['id'],
                   target_shift_deg=y['source_phase_shift_deg'],measured_shift_deg=phase,
                   measured_minus_target_deg=wraps(phase-float(y['source_phase_shift_deg'])),
                   native_effect_db=effect,fft_effect_db=fft,native_minus_fft_effect_db=effect-fft,
                   deembedded_change_db=y['bpm_deembedded_db']-x['bpm_deembedded_db'],
                   max_abs_transfer_gap_db=max(abs(x['bpm_minus_fft_db']),abs(y['bpm_minus_fft_db'])),
                   measured_oddY_power_delta=float(y['launch_y_power'])-float(x['launch_y_power']),
                   both_pass_readout=ok,passes_effect_005=ok and abs(effect-fft)<=EPS,
                   same_sign=effect*fft>0,raw_evidence=x['evidence'],rotated_evidence=y['evidence']))
    table(D/'phase_effect.csv',effects)
    table(D/'coverage.csv',available)
def phase_accuracy():
    """Fit the exact single-mode rotation phasor identity and check against all 361 powers."""
    output=[]
    for rid in [209,421]:
        d=P/'phase'/str(rid)
        rec=load(d/'results.json')
        f=d/'phase_response.csv';assert sha(f)==rec['response_sha256']
        series={int(q['phase_shift_deg']):q for q in read(f)}
        L=rec['straight_length_um']
        assert len(series)==361 and list(series)==list(range(-180,181))
        for sc in ('fund','guided','window'):
            v={k:val(q,sc) for k,q in series.items()}
            a=.5*(v[0]+v[180]);b=.5*(v[0]-v[180]);c=.5*(v[90]-v[-90])
            radius=math.hypot(b,c);center=math.degrees(math.atan2(c,b))
            def power(deg):return a+radius*math.cos(math.radians(deg-center))
            ref=v[0]*10**(.1*val(series[0],sc+'_db'))
            def loss(deg):return -10*math.log10(power(deg)/ref)
            err=max(abs(power(d)-v[d]) for d in v)
            assert err<2e-12 and a>radius>0
            for tr,label in [('raw','nominal'),('rot','corrected_hypothesis')]:
                phi=rec[label]['phase_shift_deg']
                assert abs(loss(phi)-rec[label][sc+'_db'])<1e-11
                extremes=[]
                for sign in (-1,1):
                    target=power(phi)*10**(-.1*EPS*sign)
                    arg=(target-a)/radius
                    if abs(arg)>1:continue
                    alpha=math.degrees(math.acos(arg))
                    for root in (center-alpha,center+alpha):
                        inc=wraps(root-phi)
                        assert abs(loss(phi+inc)-loss(phi)-EPS*sign)<1e-10
                        extremes.append((inc,sign))
                if not extremes:continue
                small,sign=min(extremes,key=lambda q:abs(q[0]))
                deriv=10*math.pi*radius*math.sin(math.radians(phi-center))/(180*math.log(10)*power(phi))
                output.append(dict(source_rid=rid,scope=sc,trial=tr,phi_deg=phi,loss_db=loss(phi),
                   straight_length_um=L,local_slope_db_per_deg=deriv,
                   next_plus_phase_deg=min(x%360 for x,y in extremes),next_minus_phase_deg=min((-x)%360 for x,y in extremes),
                   first_change_signed_deg=small,target_change_db=EPS*sign,
                   abs_equivalent_delta_neff=abs(small)*LAMBDA_UM/(360*L),
                   harmonic_constant=a,harmonic_cos=b,harmonic_sin=c,max_power_fit_error=err,
                   readout=f.relative_to(R).as_posix(),sha256=rec['response_sha256']))
    table(P/'phase_accuracy.csv',output)
def vector_scale():
    """FEM single-core multiplet spread. No vector branch assignment, no absolute bound."""
    F=R/'04_INTERLAYER_COUPLING'
    references=readq(F/'fem_cases.csv')
    if not references:return
    lengths={rid:load(P/'phase'/str(rid)/'results.json')['straight_length_um'] for rid in (209,421)}
    seg=[u for u in readq(B/'section_evolution.csv') if u['board']=='Z1778' and u['route_id']=='118' and
         not val(u,'kx_per_um') and not val(u,'ky_per_um')]
    if seg:lengths[118]=max(val(u,'length_mm') for u in seg)*1e3
    data=readq(F/'neff.csv');rows=[]
    for q in references:
        if val(q,'distance')!=0 or val(q,'width')!=7 or q.get('issues') or val(q,'guided_count')!=6:continue
        modes=sorted([v for v in data if v['id']==q['id'] and flag(v['above_clad']) and flag(v['vector_6files'])],key=lambda u:-val(u,'neff'))
        if len(modes)!=6 or any(abs(val(v,'imag'))>1e-10 for v in modes):continue
        ns=[val(m,'neff') for m in modes]
        if not 1.503<ns[1]<1.505 or not 1.500<ns[-1]<=ns[2]<1.501:continue
        for rid,L in lengths.items():
            rows.append(dict(source=q['id'],source_rid=rid,h_um=q['h'],pad_um=q['pad'],width_um=q['width'],order=q['order'],
               wavelength_um=LAMBDA_UM,straight_um=L,neff_fund_max=ns[0],neff_fund_min=ns[1],
               neff_odd_max=ns[2],neff_odd_min=ns[-1],higher_order_spread=ns[2]-ns[-1],
               higher_order_spread_deg_unwrapped=(ns[2]-ns[-1])*360*L/LAMBDA_UM,
               beating_min_um=LAMBDA_UM/(ns[0]-ns[-1]),beating_max_um=LAMBDA_UM/(ns[1]-ns[2]),
               branch_assignment='none',role='sensitivity only',neff_file_sha256=q['sha_nef'],input_sha256=q['sha_ind']))
    table(P/'vector_phase_scale.csv',rows)
def update(n):
    compare(n)
    if not (P/'phase_accuracy.csv').is_file():phase_accuracy()
    vector_scale()
if __name__=='__main__':
    compare(native());phase_accuracy();vector_scale()
