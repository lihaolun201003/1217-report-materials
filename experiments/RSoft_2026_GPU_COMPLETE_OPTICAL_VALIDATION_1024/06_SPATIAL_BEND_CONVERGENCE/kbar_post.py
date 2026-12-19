"""Measure the preregistered reference-constant contrasts with no refitting.

Only comparisons between identical launch states and geometries are interpreted.
Short straight results for routes 118 and 610 have no direct route-loss meaning.
"""
from aggregate import *
from datetime import datetime
D=P/'kbar'
def wrap(v):return (v+180.)%360.-180.
def estimate(x,phase,odd,lo,length,trim):
    import numpy as np
    end=lo+length
    mask=(x>=lo+trim)&(x<=end-trim)
    assert mask.sum()>80 and np.min(odd[mask])>1.e-7
    z=x[mask];theta=np.degrees(np.unwrap(np.radians(phase[mask])))
    m,b=np.polyfit(z-z.mean(),theta,1)
    err=theta-(m*(z-z.mean())+b)
    halves=np.array_split(np.arange(len(z)),2)
    rates=[np.polyfit(z[k]-z[k].mean(),theta[k],1)[0] for k in halves]
    first,last=[np.argmin(abs(x-s)) for s in (lo,end)]
    advance=wrap(phase[last]-phase[first]+m*(length-(x[last]-x[first])))
    assert -.98<m<-.87
    return dict(slope_deg_per_um=float(m),slope_rad_per_um=math.radians(m),beat_um=float(-360./m),n_fit=int(mask.sum()),
        effective_index_gap=float(-m*1.31/360),phase_advance_deg=float(advance),fit_advance_full_deg=float(length*m),
        corrected_minus_fitted_deg=float(wrap(advance-length*m)),phase_rms_deg=float(np.sqrt(np.mean(err**2))),
        residual_max_deg=float(np.max(abs(err))),split_half_drift_deg=float(length*(rates[-1]-rates[0])),
        min_odd_power=float(min(odd[mask])),max_odd_power=float(max(odd[mask])),
        sample_first_offset_um=float(x[first]-lo),sample_last_offset_um=float(x[last]-end))
def native_row(q,v,p,mode):
    key=q['id'];f=D/(key+'_fit.json')
    if f.exists():
        a=load(f)
        if a['monitor_hash']==q['monitor_sha256'] and a['source_sha']==sha(Path(__file__)):return a
    import numpy as np
    from verify_migration import readmon
    rid=p['route_id'];mixed=rid in ('118','610');d=R/q['path']
    meta=load(d/'case.json');plan=v['sources'][rid]
    carrier={}
    assert meta['tier']==p['grid']
    if mode!='auto':
        from repair_kbar import receipt
        assert meta['details']['receipt_required'] and flag(q['carrier_receipt_checked'])
        carrier=receipt(d/'out.run',v['nref'][mode])
        assert carrier['receipt_sha']==q['receipt_sha']
        if not mixed:assert q['ref_receipt_sha']==sha(R/q['ref_path']/'out.run')
        assert meta['details']['source_id']==plan['original_id'] and meta['details']['source_sha']==plan['design_sha']
        assert meta['settings']['kbar_dynamic']==0 and meta['settings']['kbar_neff']==v['nref'][mode]
        assert meta['details']['lock_sha']==sha(D/'predictions.json')
        assert val(q,'begin_epoch')>datetime.fromisoformat(v['created_utc']).timestamp()
    else:assert meta['id']==plan['original_id'] and meta['design_sha256']==plan['design_sha']
    assert sha(d/'out.mon')==q['monitor_sha256']
    f0=readmon(d/'out.mon')
    if mixed:start=0.
    else:
        seq=meta['sequence'];i=len(seq)//2
        assert seq[i][1:]==[0.,0.] and abs(seq[i][0]-p['sample_um'])<1.e-8
        start=meta['settings'].get('lead',100.)+sum(x[0] for x in seq[:i])
    fit=estimate(f0[:,0],f0[:,7]-f0[:,5],f0[:,4],start,p['sample_um'],v['straight_trim_um'])
    xfit=estimate(f0[:,0],f0[:,6]-f0[:,5],f0[:,3],start,p['sample_um'],v['straight_trim_um']) if rid=='610' else {}
    result=dict(route_id=rid,grid=p['grid'],solver='BeamPROP_2026',variant=mode,reference_index=v['nref'].get(mode),
       quantity='retained Y-odd minus fundamental phase',scope=p['scope'],sample_um=p['sample_um'],context_um=p['context_um'],
       incident_sha=q.get('incident_sha256'),**carrier,**fit,
       **{'oddX_'+k:r for k,r in xfit.items() if k in ('slope_deg_per_um','phase_rms_deg','min_odd_power')},
       **{k+'_db':val(q,k+'_db') for k in ('fund','guided','window')},
       status=q['status'],id=key,evidence=evidence(q),monitor_hash=q['monitor_sha256'],source_sha=sha(Path(__file__)))
    save(f,result);return result
def numerical(inputs,v,p):
    import numpy as np
    rid=p['route_id'];name='bfit_kbar_fft_'+rid
    d,task=inputs[name];a=load(d/'results.json');reg=load(D/'correction.json')
    assert a['worker_sha'] in (reg['prior'],reg['current']) and a['worker_sha'] in set(task['source_hashes'].values())
    assert sha(d/'results.json')==task['outputs']['results.json'] and a['lock']==sha(D/'predictions.json')
    assert sha(d/'trace.npz')==a['trace_sha']==task['outputs']['trace.npz']
    assert task['start']>datetime.fromisoformat(v['created_utc']).timestamp()
    mixed=rid in ('118','610')
    if not mixed:
        assert a['observations']['low']['prefix_complex_error']<1.e-9
        seq=a['segments'];start=sum(z[0] for z in seq[:len(seq)//2])
    else:start=0.
    out=[]
    with np.load(d/'trace.npz') as traces:
        for kind in ['low','high']:
            q=traces[kind]
            assert np.all(np.isfinite(q)) and q.shape[1]==11 and np.all(q[:,4]<=1.+1e-8)
            assert np.all(q[:,1:4].sum(axis=1)<=q[:,4]+1e-9)
            c=q[:,5:8]+1j*q[:,8:11]
            assert np.max(abs(abs(c)**2-q[:,1:4]))<1.e-10
            fit=estimate(q[:,0],np.angle(c[:,2]/c[:,0],deg=True),q[:,3],start,p['sample_um'],v['straight_trim_um'])
            xfit=estimate(q[:,0],np.angle(c[:,1]/c[:,0],deg=True),q[:,2],start,p['sample_um'],v['straight_trim_um']) if rid=='610' else {}
            obs=a['observations'][kind]
            if not mixed:
                for k in ('fund','guided','window'):
                    if kind=='low':assert abs(p['fft_baseline_'+k+'_db']-obs[k+'_db'])<1e-10
                    else:assert abs(obs[k+'_db']+10.*math.log10(obs['sample'][k]/obs['reference'][k]))<1.e-10
            out.append(dict(route_id=rid,grid=p['grid'],solver='FFT',variant=kind,
               reference_index=v['nref'][kind],quantity='retained Y-odd minus fundamental phase',scope=p['scope'],
               sample_um=p['sample_um'],context_um=p['context_um'],**fit,
               **{'oddX_'+k:r for k,r in xfit.items() if k in ('slope_deg_per_um','phase_rms_deg','min_odd_power')},
               **{k+'_db':obs.get(k+'_db') for k in ('fund','guided','window')},
               status='PARTIALLY_VALIDATED',id=name,evidence=(d/'results.json').relative_to(R).as_posix(),
               monitor_hash=a['trace_sha'],source_sha=sha(Path(__file__)),legacy_low=bool(not mixed and kind=='low')))
    return out
def analyze(v,data):
    rates=[];gaps=[];pred=[]
    tol=v['rate_relative_tolerance']
    for p in v['calculations']:
        rid=p['route_id'];by={(q['solver'],q['variant']):q for q in data if q['route_id']==rid}
        for solver,model in [('FFT','fft'),('BeamPROP_2026','native')]:
            lo=by.get((solver,'low'));hi=by.get((solver,'high'));auto=by.get((solver,'auto'))
            if not lo or not hi:continue
            slope=hi['slope_deg_per_um']-lo['slope_deg_per_um'];expect=p[model+'_rate_delta_deg_per_um']
            actual=slope*p['sample_um'];rel=abs(slope/expect-1.)
            angle=wrap(hi['phase_advance_deg']-lo['phase_advance_deg'])
            rates.append(dict(route_id=rid,grid=p['grid'],solver=solver,scope=p['scope'],sample_um=p['sample_um'],
                low_beat_um=lo['beat_um'],high_beat_um=hi['beat_um'],automatic_beat_um=auto['beat_um'] if auto else None,
                measured_change_deg_per_um=slope,predicted_change_deg_per_um=expect,
                measured_sample_increment_deg=actual,predicted_sample_increment_deg=p[model+'_sample_delta_deg'],
                aligned_endpoint_increment_deg=angle,endpoint_vs_fit_deg=wrap(angle-actual),
                context_um=p['context_um'],context_scaled_increment_deg=slope*p['context_um'],
                conditional_context_only=rid in ('118','610'),rate_relative_error=rel,
                rate_gate_pass=bool(slope>0 and rel<=tol),both_readout_pass=all(z['status']=='PARTIALLY_VALIDATED' for z in [hi,lo]),
                low_id=lo['id'],high_id=hi['id'],prediction_sha=sha(D/'predictions.json'),
                automatic_minus_high_deg=(auto['slope_deg_per_um']-hi['slope_deg_per_um'])*p['sample_um'] if auto else None,
                oddX_response_deg=(hi['oddX_slope_deg_per_um']-lo['oddX_slope_deg_per_um'])*p['sample_um'] if rid=='610' else None))
        if rid in ('118','610'):continue
        for scope in ('fund','guided','window'):
            fft=by.get(('FFT','high'))
            if not fft:continue
            model=p['fft_high_rotation_only_'+scope+'_db'];actual=fft[scope+'_db']
            baseline=p['fft_baseline_'+scope+'_db']
            pred.append(dict(route_id=rid,scope=scope,original_fft_db=baseline,predicted_rotation_only_db=model,
               full_perturbed_fft_db=actual,prediction_residual_db=actual-model,
               full_change_db=actual-baseline,within005=abs(actual-model)<=v['loss_agreement_db'],evidence=fft['evidence']))
            for f,b in [('low','auto'),('low','low'),('high','high'),('high','auto')]:
                u=by.get(('FFT',f));w=by.get(('BeamPROP_2026',b))
                if not u or not w:continue
                gap=u[scope+'_db']-w[scope+'_db'];base=by.get(('BeamPROP_2026','auto'))
                difference=baseline-base[scope+'_db'] if base else None
                gaps.append(dict(route_id=rid,scope=scope,fft_index=f,native_index=b,index_matched=f==b,
                    fft_loss_db=u[scope+'_db'],native_loss_db=w[scope+'_db'],fft_minus_native_db=gap,
                    joint_loss_difference_le005=abs(gap)<=v['loss_agreement_db'],
                    fft_minus_native_phase_deg=wrap(u['phase_advance_deg']-w['phase_advance_deg']),
                    fit_phase_difference_deg=(u['slope_deg_per_um']-w['slope_deg_per_um'])*p['sample_um'],
                    default_difference_db=difference,abs_gap_reduction_fraction=1-abs(gap/difference) if difference else None,
                    native_meter_pass=w['status']=='PARTIALLY_VALIDATED',fft_evidence=u['evidence'],native_evidence=w['evidence']))
    return rates,gaps,pred
def historical(rows):
    archive=read(P/'phase_accumulation.csv');anchors=[]
    for rid,case,tier in [('209',H209,'U'),('421',H421,'X')]:
        tests={q['variant']:q for q in rows if q['route_id']==rid and q['solver']=='FFT'}
        if len(tests)!=2:continue
        for q in archive:
            if q['id']!=case:continue
            if (q['source'],q['tier']) not in [('BeamPROP_2020.03',tier),('BeamPROP_2026','F')]:continue
            for scope in ('fund','guided','window'):
                actual=val(q,'readout_'+scope+'_db')
                lo=tests['low'][scope+'_db'];hi=tests['high'][scope+'_db']
                anchors.append(dict(route_id=rid,scope=scope,source=q['source'],native_grid=q['tier'],source_hash=q['sha256'],
                  fft_grid='F',fft_low_db=lo,fft_high_db=hi,native_db=actual,low_gap_db=lo-actual,
                  high_gap_db=hi-actual,abs_gap_reduction_fraction=1.-abs((hi-actual)/(lo-actual)) if abs(lo-actual)>1.e-9 else None,
                  extra_reference_sensitivity_db=hi-lo,within005_after_intervention=abs(hi-actual)<=EPS,
                  qualifies_for_substitution=False,fft_profile_sha=tests['high']['monitor_hash']))
    return anchors
def update(new,items):
    v=load(D/'predictions.json');by={q['id']:q for q in new}
    science=[];rows=[]
    for p in v['calculations']:
        rid=p['route_id'];key=v['sources'][rid]['original_id']
        if key in by:rows.append(native_row(by[key],v,p,'auto'))
        for mode in ('low','high'):
            source='fixed_mix' if rid in ('118','610') else 'fixed05'
            k=f'bpm_{source}_decimal_r{rid}_{mode}_'+p['grid']
            if k in by:rows.append(native_row(by[k],v,p,mode))
        if 'bfit_kbar_fft_'+rid in items:
            ans=numerical(items,v,p);rows.extend(ans)
            science.append(dict(id=ans[0]['id'],status='PARTIALLY_VALIDATED',evidence=ans[0]['evidence'],
               reason='独立 FFT 分母敏感性。入口和功率投影已核验，绝对损耗验证须另看模型及网格。'))
    rates,gaps,pred=analyze(v,rows)
    anchors=historical(rows)
    if anchors:table(D/'anchored_comparison.csv',anchors)
    for name,q in [('measurements',rows),('paired_rates',rates),('cross_solver',gaps),('rotation_check',pred)]:
        if q:table(D/(name+'.csv'),q)
    if science:table(P/'kbar.science.csv',science)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
