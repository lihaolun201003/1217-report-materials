"""Freeze the denominator hypothesis before either independent or RSoft controls.
The optical index profile, geometry, launch field, nominal medium and grid stay fixed.
"""
from bpm_plan import *
from datetime import datetime,timezone
D=P/'kbar';N={'low':1.5,'high':1.50375562}
ARCH=WHO/'straight_beat/fraction/fixed/results.csv'
SOURCES={'118':B/'jobs/tail_r118_MM_A_M','610':B/'jobs/transfer610_O2_A_M',
         '209':P/'jobs'/('device_'+h209+'_F'),'421':P/'jobs'/('device_'+h421+'_F'),'A':P/'jobs/ruler_local_F'}
def frozen(f,v):
    frozen_text(f,(json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf8'))
def predict():
    D.mkdir(exist_ok=True)
    if (D/'predictions.json').exists():return jread(D/'predictions.json')
    f=cread(P/'phase_accumulation.csv')
    harmonics=cread(P/'phase_accuracy.csv')
    predictions=[];calib={}
    lengths={k:float(jread(P/'phase'/k/'results.json')['straight_length_um']) for k in ('209','421')}
    lengths['118']=104743.17386876188
    z=jread(B/'jobs/whole_O2_610_M/case.json')
    assert z['sequence'][8][1:]==[0.,0.]
    lengths['610']=z['sequence'][8][0]
    for rid in ('118','610','209','421'):
        mixed=rid in ('118','610');tier='M' if mixed else 'F'
        row=next(q for q in cread(ARCH) if q['tier']==tier and q['axis']=='Y' and float(q['q'])==.01)
        assert row['selector']=='fixed_manual' and sha(S/row['raw']/'out.mon')==row['monitor_sha256']
        calib[tier]=row
        L=lengths[rid]
        test_L=jread(SOURCES[rid]/'case.json')['settings']['length_um'] if mixed else L
        if not mixed:
            name={'421':h421,'209':h209}[rid]
            obs=next(q for q in f if q['id']==name and q['source']=='FFT_legacy' and q['tier']=='F')
            slope=float(obs['slope_deg_per_um'])
            source_hash=obs['sha256']
        else:
            slope=-360/float(row['measured_um'])*N['high']/N['low']
            source_hash=row['monitor_sha256']
        rate=slope*(N['low']/N['high']-1.)
        native=(-360/float(row['measured_um']))*(1.-N['high']/N['low'])
        r=dict(route_id=rid,grid=tier,sample_um=test_L,context_um=L,source_hash=source_hash,
          low_slope_estimate=slope,fft_rate_delta_deg_per_um=rate,native_rate_delta_deg_per_um=native,
          fft_sample_delta_deg=rate*test_L,native_sample_delta_deg=native*test_L,
          fft_context_delta_deg=rate*L,native_context_delta_deg=native*L,
          shift_sign='positive for high minus low',scope='short isolated straight' if mixed else 'actual middle straight')
        if not mixed:
            for sc in ('fund','guided','window'):
                q=next(v for v in harmonics if v['source_rid']==rid and v['trial']=='raw' and v['scope']==sc)
                a,b,c=[float(q['harmonic_'+k]) for k in ('constant','cos','sin')]
                p=math.radians(rate*L)
                r['fft_baseline_'+sc+'_db']=float(q['loss_db'])
                r['fft_high_rotation_only_'+sc+'_db']=float(q['loss_db'])-10*math.log10((a+b*math.cos(p)+c*math.sin(p))/(a+b))
        predictions.append(r)
    plan=dict(created_utc=datetime.now(timezone.utc).isoformat(),nref=N,
       factor='kbar=2*pi*nref/wavelength; vary only denominator, not physical n_core or n_cladding',
       calculations=predictions,reference_tiers=calib,history_sha=sha(ARCH),generator_sha=sha(Path(__file__)),
       rate_gate='correct sign and relative error <= 10 percent for effect size diagnostics; retain raw differences',
       rate_relative_tolerance=.10,loss_agreement_db=.005,phase_margin_scale='from phase_accuracy.csv, no automatic loss claim',
       straight_trim_um=500.,source_scope='for 118 and 610, measured launch state at final lift; context-scaled phase is extrapolation only',
       sources={k:dict(original_id=jread(d/'case.json')['id'],design_sha=sha(d/'design.ind'),case_sha=sha(d/'case.json')) for k,d in SOURCES.items()})
    frozen(D/'predictions.json',plan)
    cwrite(D/'predictions.csv',predictions)
    return plan
def prepare():
    plan=predict()
    assert plan['generator_sha']==sha(Path(__file__))
    jobs=[];keys=[]
    for mode,nref in N.items():
        for i,k in enumerate(('118','610','A','209','421')):
            d=SOURCES[k];a=jread(d/'case.json')
            assert sha(d/'design.ind')==plan['sources'][k]['design_sha']==a['design_sha256']
            text=(d/'design.ind').read_text(encoding='ascii')
            assert 'kbar' not in text and a['cmd'][3:6]==['prefix=out','wait=0','num_threads=1']
            added=f'kbar_dynamic = 0\nkbar = k0*{nref}\n'
            g=dict(a['details'],source_id=a['id'],source_sha=a['design_sha256'],reference_index=nref,
                   lock_sha=sha(D/'predictions.json'),variant=mode,source_rid=k)
            raw=dict(design=added+text,settings=dict(a['settings'],kbar_neff=nref,kbar_dynamic=0),
                     args=a['cmd'][6:],expected=a['expected'])
            mixed=k in ('118','610')
            spec=normal_case(P,'fixed_mix' if mixed else 'fixed05','r'+k+'_'+mode,a['tier'],a['sequence'],
                    11.11+[0.,.002,.005,.007,.006][i]+(.001 if mode=='high' else 0),
                    as_ref=a['ref'],refid=None if a['ref'] else ruler,details=g,raw=raw,
                    addfiles={'incident.dat':d/'incident.dat'} if mixed else None)
            if k=='A':ruler=spec['id']
            spec.update(group='kbar05',limit=2)
            if not a['ref']:spec['deps']=[ruler]
            dd=R/spec['cwd']
            assert (dd/'design.ind').read_text(encoding='ascii').removeprefix(added)==text
            key=(sha(dd/'design.ind'),g.get('incident_sha256'));assert key not in keys
            jobs.append(spec);keys.append(key)
    archive_panel(P,'71_kbar05',jobs)
    pending=P/'71_kbar05.pending.jsonl'
    if pending.exists() and '--activate' in sys.argv:pending.replace(P/'71_kbar05.queue.jsonl')
if __name__=='__main__':prepare()
