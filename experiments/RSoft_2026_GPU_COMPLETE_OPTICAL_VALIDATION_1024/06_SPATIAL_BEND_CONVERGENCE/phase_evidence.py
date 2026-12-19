"""Same-input beating measurements and the exact eight-cell sensitivity decomposition.
The balanced factorial partition describes these eight deterministic settings only.
No fit uncertainty or absolute error is inferred from its variance shares.
"""
from aggregate import *
from itertools import combinations,product,permutations
from handoff import wraps,LAMBDA_UM
P118=B/'phase118'
def all_sources():
    """Apply each independently measured advance to the verified harmonic response.
    Rotation is a hypothesis with all incident coefficients except y-odd held fixed.
    """
    scales={(q['source_rid'],q['scope']):q for q in read(P/'phase_accuracy.csv') if q['trial']=='raw'}
    phases={(q['id'],q['source'],q['tier'],q['sha256']):q for q in read(P/'phase_accumulation.csv')}
    rows=[]
    for d in read(P/'method_difference_decomposition.csv'):
        rid='209' if d['id']==H209 else '421'
        fft=phases[d['id'],'FFT_legacy','F',d['first_sha']]
        test=phases[d['id'],d['reference'],d['tier'],d['second_sha']]
        angle=-val(d,'phase_advance_FFT_minus_reference_deg')
        ds=val(test,'slope_deg_per_um')-val(fft,'slope_deg_per_um')
        for sc in ('fund','guided','window'):
            q=scales[rid,sc]
            a,b,c=[val(q,'harmonic_'+k) for k in ('constant','cos','sin')]
            def power(deg):
                p=math.radians(deg)
                return a+b*math.cos(p)+c*math.sin(p)
            def loss(deg):return val(q,'loss_db')-10*math.log10(power(deg)/power(0))
            actual=val(test,'readout_'+sc+'_db')
            initial=loss(0)-actual;residual=loss(angle)-actual
            assert abs(initial-(val(fft,'readout_'+sc+'_db')-actual))<1e-10
            assert abs(wraps(val(fft,'accumulated_mod_360_deg')+angle-val(test,'accumulated_mod_360_deg')))<1.e-8
            drift=val(test,'straight_length_um')*ds
            rows.append(dict(source_rid=rid,model=d['reference'],tier=d['tier'],scope=sc,comparison_db=actual,fft_f_db=loss(0),
                phase_increment_deg=angle,fit_increment_deg_unwrapped=drift,fit_vs_both_endpoint_deg=wraps(drift-angle),
                input_phase_provenance='straight advance only',index_separation_test_minus_fft=-ds*LAMBDA_UM/360,
                rotated_fft_hypothesis_db=loss(angle),initial_difference_db=initial,residual_difference_db=residual,
                abs_gap_reduction_fraction=1-abs(residual/initial) if abs(initial)>1e-9 else None,
                remaining_exceeds_005=abs(residual)>EPS,readout_sha256=d['second_sha'],fft_trace_sha256=d['first_sha'],
                scan_sha256=q['sha256'],use_for_library=False))
    table(P/'phase_rotation_diagnostics.csv',rows)
def measure(q):
    import numpy as np
    from verify_migration import readmon
    f=R/q['path']/'out.mon'
    out=P/'analysis_cache'/('beat_'+q['id']+'.json')
    if out.is_file() and load(out)['monitor_sha256']==q['monitor_sha256']:return load(out)
    assert sha(f)==q['monitor_sha256']
    m=readmon(f);s=m[:,0];phi=np.rad2deg(np.unwrap(np.deg2rad(m[:,7]-m[:,5])))
    assert np.min(m[:,4])>1.e-4
    slope,intercept=np.polyfit(s,phi,1)
    residual=phi-(slope*s+intercept)
    parts=[np.polyfit(s[idx],phi[idx],1)[0] for idx in np.array_split(np.arange(len(s)),4)]
    inner=(s>=500)&(s<=s[-1]-500)
    interior=np.polyfit(s[inner],phi[inner],1)[0]
    data=dict(id=q['id'],tier=q['tier'],dx_um=q['dx_um'],dz_um=q['dz_um'],pad_um=q['pad_um'],bc=q['bc'],z_um=s[-1],
      rows=len(s),phase_slope_deg_per_um=slope,beat_um=-360/slope,inferred_scalar_neff_gap=-slope*LAMBDA_UM/360,
      initial_oddY_power=m[0,4],final_oddY_power=m[-1,4],oddY_span=np.ptp(m[:,4]),oddX_peak=np.max(m[:,3]),
      residual_peak_deg=np.max(abs(residual)),residual_rms_deg=np.sqrt(np.mean(residual**2)),
      trimmed_slope_deg_per_um=interior,trimmed_minus_full_deg_per_um=interior-slope,
      four_block_slope_span_deg_per_um=np.ptp(parts),phase_drift_118_trimmed_minus_full_deg=(interior-slope)*104743.17386876188,
      phase_error_deg=q['mixed_phase_error_deg'],power_error=q['mixed_power_error'],status=q['status'],evidence=evidence(q),
      monitor_sha256=q['monitor_sha256'],incident_sha256=q['incident_sha256'])
    data={k:(v.item() if hasattr(v,'item') else v) for k,v in data.items()}
    save(out,data);return data
def dispersion(n):
    refs={q['tier']:measure(q) for q in n if q['group']=='tail' and q['name']=='r118_MM_A'}
    if not refs:return
    assert len({q['incident_sha256'] for q in refs.values()})==1
    table(P118/'beat_variation.csv',refs.values())
    seg=[q for q in read(B/'section_evolution.csv') if q['board']=='Z1778' and q['route_id']=='118'
           and val(q,'length_mm')>10 and q.get('oddY_slope_deg_per_um')]
    if not seg:return
    compare=[]
    for q in seg:
        t=q['tier'];v=refs.get(t)
        if not v:continue
        delta=float(v['phase_slope_deg_per_um'])-val(q,'oddY_slope_deg_per_um')
        compare.append(dict(grid=t,source=q['version'],segment=q['segment'],length_mm=q['length_mm'],
           direct_slope=q['oddY_slope_deg_per_um'],test_slope=v['phase_slope_deg_per_um'],slope_difference=delta,
           direct_phase_max_residual_deg=q['oddY_phase_fit_max_residual_deg'],test_phase_max_residual_deg=v['residual_peak_deg'],
           extrapolated_minus_measured_deg=delta*val(q,'length_mm')*1000,launch_state=v['status'],
           direct_monitor_sha=q['monitor_sha256'],test_monitor_sha=v['monitor_sha256']))
    table(P118/'beat_transfer_checks.csv',compare)
    lengths={'118':max(val(q,'length_mm') for q in seg)*1000}
    for k in ('209','421'):lengths[k]=load(P/'phase'/k/'results.json')['straight_length_um']
    differences=[]
    pairs=[('F','M','step'),('R','F','pitch'),('U','R','window'),('F26','F','window'),('U','F26','pitch'),
       ('U','M','net_grid'),('Zstep','R','step'),('dz025','F','step'),('Z','Zstep','pitch'),('Zstep','dz025','pitch'),
       ('X','Xp','step'),('Xwin','X','window'),('W20','M','window'),('wide','M','window'),('pml5','M','boundary'),
       ('semiXU','U','semivector_X'),('semiYU','U','semivector_Y'),('semiYU','semiXU','polarization')]
    for t,r,axis in pairs:
        if t not in refs or r not in refs:continue
        u=refs[t];v=refs[r]
        if axis in ('step','pitch','window'):
            ks={'step':'dz_um','pitch':'dx_um','window':'pad_um'}
            for label,col in ks.items():assert (val(u,col)!=val(v,col))==(label==axis)
            assert u['bc']==v['bc']
        d=val(u,'phase_slope_deg_per_um')-val(v,'phase_slope_deg_per_um')
        differences.append(dict(factor=axis,treatment=t,reference=r,change_deg_per_um=d,
           equivalent_neff_gap_change=-d*LAMBDA_UM/360,beat_delta_um=val(u,'beat_um')-val(v,'beat_um'),
           **{'drift_'+k+'_deg_unwrapped':d*L for k,L in lengths.items()},
           both_launch_pass=all(z['status']=='PARTIALLY_VALIDATED' for z in (u,v)),
           evidence_t=u['evidence'],evidence_ref=v['evidence']))
    table(P118/'phase_single_factor.csv',differences)
    stationary=[]
    for u in differences:
        hi=u['treatment'];lo=u['reference']
        data={(q['grid'],q['segment']):q for q in compare if q['grid'] in (hi,lo)}
        for seg in sorted({k[1] for k in data}):
            if (hi,seg) not in data or (lo,seg) not in data:continue
            a,b=data[hi,seg],data[lo,seg]
            assert abs(float(a['length_mm'])-float(b['length_mm']))<1.e-8
            L=float(a['length_mm'])*1000
            delta=(float(a['direct_slope'])-float(b['direct_slope']))*L
            estimate=u['change_deg_per_um']*L
            stationary.append(dict(treatment=hi,reference=lo,segment=seg,length_mm=a['length_mm'],
                direct_treatment_source=a['source'],direct_reference_source=b['source'],direct_delta_deg=delta,
                equal_launch_extrapolated_delta_deg=estimate,extrapolated_minus_direct_deg=estimate-delta,
                direct_treatment_sha=a['direct_monitor_sha'],direct_reference_sha=b['direct_monitor_sha'],
                test_treatment_sha=a['test_monitor_sha'],test_reference_sha=b['test_monitor_sha'],
                same_launch=u['both_launch_pass'],scope='straight through-phase diagnostic only'))
    if stationary:table(P118/'paired_phase_transfer.csv',stationary)
def factorial():
    q=readq(P118/'native_mixed_tail.csv')
    verdict=[];series=[]
    keys=set(''.join(v) for v in product('MU',repeat=3))
    for sc in ('fund','guided','window'):
        current={z['trial']+z['grid']:z for z in q if z['scope']==sc}
        if set(current)!=keys:continue
        states={k:val(v,'raw_transfer_db') for k,v in current.items()}
        factors=['magnitude','phase','mesh']
        signs={k:[1 if unit=='U' else -1 for unit in k] for k in states}
        def design(k,term):return math.prod(signs[k][axis] for axis in term)
        beta={term:sum(y*design(k,term) for k,y in states.items())/8 for degree in range(4)
               for term in combinations(range(3),degree)}
        fitted={k:sum(v*design(k,term) for term,v in beta.items()) for k in states}
        residual=max(abs(fitted[k]-states[k]) for k in states);assert residual<1.e-9
        total=states['UUU']-states['MMM']
        full=val(current['UUU'],'full_history')-val(current['MMM'],'full_history')
        gate=all(v['readout_status']=='PARTIALLY_VALIDATED' for v in current.values())
        scale=sum(v**2 for k,v in beta.items() if k)
        contributions={i:0. for i in range(3)}
        # Average all six directed paths from MMM to UUU. Interactions are apportioned symmetrically.
        for path in permutations(range(3)):
            key='MMM'
            for j in path:
                next_key=key[:j]+'U'+key[j+1:]
                contributions[j]+=(states[next_key]-states[key])/6
                key=next_key
        assert abs(sum(contributions.values())-total)<1.e-10
        verdict.append(dict(scope=sc,all_eight_launch_and_readout_pass=gate,original_tail_U_minus_M_db=full,
             mixed_tail_U_minus_M_db=total,mixed_minus_history_db=total-full,
             reconstruction_error_M_db=current['MMM']['same_case_error_db'],reconstruction_error_U_db=current['UUU']['same_case_error_db'],
             **{factors[j]+'_contribution_db':v for j,v in contributions.items()},
             attribution_residual_db=total-sum(contributions.values()),fit_residual_db=residual))
        for term,b in beta.items():
            if not term:continue
            series.append(dict(scope=sc,term='*'.join(factors[j] for j in term),coefficient_db=b,
               factorial_effect_db=2*b,variance_share=b*b/scale if scale else None,
               diagonal_difference_contribution_db=2*b if len(term)%2==1 else 0,
               all_eight_launch_and_readout_pass=gate))
    table(P118/'factorial_decomposition.csv',series)
    table(P118/'factorial_attribution.csv',verdict)
def update(n):
    all_sources();dispersion(n);factorial()
if __name__=='__main__':update(native())
