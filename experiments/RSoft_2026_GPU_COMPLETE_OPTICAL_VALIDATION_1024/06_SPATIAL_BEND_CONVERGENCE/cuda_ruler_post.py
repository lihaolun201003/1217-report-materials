"""Read-only verification of the straight-field step controls. Positive and negative tests stay separate."""
from aggregate import *
from cuda_drift import mismatch,fit,spectrum
from cuda_ruler import D,ARCH,PACK,PROBE
from record import atomic
import numpy as np
import itertools,json
def decibel(x):return -10.*math.log10(float(x))
def rows_for(k,d,m):
    protocol=load(D/'protocol.json');q=load(d/'input.json');f=load(d/'receipt.json')
    assert m['state']=='COMPLETED' and not m['missing'] and m['rc']==0
    assert m['inputs']['input.json']==f['input']==sha(d/'input.json')
    assert m['outputs']['receipt.json']==sha(d/'receipt.json') and f['protocol']==sha(D/'protocol.json')
    assert q['source']==sha(P/'cuda_ruler.py')==protocol['program']==f['source'] and q['field']==sha(V/'scripts/field.py')
    assert f['plan']==sha(D/'predictions.csv')==protocol['cases']
    assert f['dtype']=='complex128' and not f['tf32'] and f['id']==q['id']==k
    assert all(sha(d/name)==v==m['outputs'][name] for name,v in f['outputs'].items())
    source=read(d/'observations.csv');cases={a['label']:a for a in q['cases']}
    assert len(source)==len(cases)==f['n_cases'] and {a['label'] for a in source}==cases.keys()
    assert sum(c['steps'] for c in cases.values())==f['steps']
    data=[];bands=[];traces=[];short=[];budgets=[];replay=[]
    with np.load(d/'fields.npz',allow_pickle=False) as fields,np.load(d/'traces.npz',allow_pickle=False) as traces0:
        for n,items in itertools.groupby(sorted(source,key=lambda v:int(v['n'])),key=lambda v:int(v['n'])):
            u=fields['u'+str(n)];W=-fields['K'+str(n)];V0=fields['V'+str(n)];cap=fields['A'+str(n)]
            y=V0*u;drive=(y/np.linalg.norm(y)).astype(np.complex128)
            assert max(abs(np.vdot(u,u)-1.),abs(np.vdot(drive,drive)-1.))<1.e-10
            active=np.ones((n,n),dtype=bool);active[n//2,:]=False;active[:,n//2]=False
            u0=fields['n'+str(n)+'_r300'];mode_hash=None
            for a in items:
                name=a['label'];case=cases[name];h=case['h_um'];v=fields[name];z=traces0[name];t=z[:,0];p=z[:,1];win=z[:,4]
                assert z.shape==(61,11) and np.array_equal(t,75.*np.arange(61)) and case['steps']==int(a['steps'])
                assert v.dtype==np.complex128 and abs(v.ravel().conj().dot(v.ravel()).real-win[-1])<=1.e-10
                if mode_hash is None:mode_hash=a['mode_sha']
                assert mode_hash==a['mode_sha'] and abs(W[active].max()-case['free_symbol_even_max'])<1.e-11
                beta=float(a['phase_slope_exact']);exact=u*np.exp(1j*t[-1]*beta)
                assert abs(case['straight_beta_rad_um']-beta)<1e-8
                amp=z[:,5]+1j*z[:,8];phase=np.unwrap(np.angle(amp));ph=phase-t*beta
                assert np.max(abs(abs(amp)**2-p))<1.e-10 and abs(np.vdot(u,v)-amp[-1])<1.e-10
                assert np.max(np.diff(phase))<math.pi and np.max(p-win)<1.e-9
                first=2*math.pi/(float(np.max(W[active]))+beta);shell=2*math.pi/h-beta
                access=bool(first<=h);assert access==case['extra_shell_available']
                err=v-amp[-1]*u;pe=float(np.vdot(err,err).real)
                assert abs(pe-(win[-1]-p[-1]))<1.e-10
                angle,rms,ripple=fit(t,ph)
                rate,loss_rms,loss_peak=fit(t[8:],-10*np.log10(p[8:]))
                total=decibel(p[-1]);window=decibel(win[-1]);outside=total-window
                ident=dict(id=k,label=name,n=n,pitch_um=case['dx_um'],step_um=h,half_um=case['half_um'],
                       cap_um=case['cap_um'],damping=case['damp'],no_absorber=case['damp']==0.)
                summary={}
                for tag,e in [('end',v),('residual',err),('drive',drive)]:
                    info,b=spectrum(e,W,shell,h)
                    summary[tag+'_shell']=info['power_shell_002'];summary[tag+'_tail']=info['power_high_halfcycle']
                    bands.extend(dict(**ident,field=tag,**item) for item in b)
                analytic=mismatch(v,exact);fine=mismatch(v,u0)
                for target,ref in [('exact_undamped_mode',analytic),('step_0.25_with_absorber',fine)]:
                    budgets.append(dict(**ident,comparison=target,**ref))
                arow=dict(**ident,trajectory=d.relative_to(R).as_posix()+'/traces.npz',fields=d.relative_to(R).as_posix()+'/fields.npz',
                        terminal_um=t[-1],n_steps=case['steps'],samples=len(t),exact_beta_rad_um=beta,
                        kinetic_max_rad_um=float(np.max(W)),even_kinetic_max_rad_um=float(np.max(W[active])),
                        kinetic_max_step_rad=h*float(np.max(W)),phase_error_rate_rad_um=angle,
                        critical_even_step_um=first,shell_access=access,closeness_to_cycle_rad=case['cycle_margin_rad'],
                        shell_center_rad_um=shell,nearest_even_mismatch_rad_um=float(np.min(abs(W[active]-shell))),
                        even_count_002=int(np.sum(abs(W[active]-shell)<.02)),**summary,
                        endpoint_fund_db=total,endpoint_window_db=window,endpoint_projection_db=outside,
                        loss_cm=total*1.e4/t[-1],window_cm=window*1.e4/t[-1],slope_db_cm=rate*1.e4,
                        envelope_drift_deg=math.degrees(ph[-1]),max_phase_line_error_deg=math.degrees(ripple),
                        rms_phase_line_error_deg=math.degrees(rms),rms_loss_line_error_db=loss_rms,max_loss_line_error_db=loss_peak,
                        max_power_deviation=float(np.max(abs(1.-win))),residual_power=pe,window_departure=1.-win[-1],
                        max_basis_power_above_window=float(np.max(p-win)),max_odd=float(a['max_odd']),
                        power_budget_closure=abs(1.-p[-1]-(1.-win[-1])-pe),
                        phase_removed_l2=analytic['aligned_l2'],unrotated_l2=analytic['raw_l2'],normalized_l2=analytic['normalized_aligned_l2'],
                        eigen_residual=float(a['residual']),initial_taper_overlap=float(np.vdot(u,cap*u).real),
                        cuda_ms=float(a['gpu_ms']),reference_mode_hash=mode_hash)
                data.append(arow)
                for i,xi in enumerate(t):
                    traces.append(dict(**ident,z_um=xi,fund=p[i],window=win[i],odd_x=z[i,2],odd_y=z[i,3],
                              fund_db=decibel(p[i]),window_db=decibel(win[i]),a_real=amp[i].real,a_imag=amp[i].imag,
                              unwrapped_phase_rad=phase[i],exact_mode_phase_rad=beta*xi,phase_drift_deg=math.degrees(ph[i])))
                if name=='n192_r75':
                    for prefix in ('A','B'):
                        ff=PACK/'00'/(prefix+'_trajectory.npz')
                        assert sha(ff)==load(PACK/'00/receipt.json')['outputs'][ff.name]
                        with np.load(ff,allow_pickle=False) as q9:
                            w=q9['reference'];idx=np.searchsorted(w[:,0],t-1.e-6);assert np.max(abs(w[idx,0]-t))<1.e-6
                            py=w[idx,5];cv=w[idx,6]+1j*w[idx,9]
                            replay.append(dict(case=name,side=prefix,trajectory_sha=sha(ff),planes=len(t),
                                  maximum_window_change=float(np.max(abs(py-win))),maximum_fund_change=float(np.max(abs(p-w[idx,2]))),
                                  maximum_complex_change=float(np.max(abs(amp-cv))),
                                  maximum_phase_change_deg=float(np.max(abs(np.angle(amp*cv.conj(),deg=True))))))
    for a in data:
        fine=next(b for b in data if b['n']==a['n'] and b['step_um']==.25 and not b['no_absorber'])
        for z in ('endpoint_fund_db','endpoint_window_db','envelope_drift_deg','slope_db_cm'):
            a['change_vs_025_'+z]=a[z]-fine[z]
    usage=dict(id=k,cases=len(data),steps=f['steps'],host_rss_mib=m.get('max_rss_mib'),tensor_pool_mib=f['peak_pool_mib'],
              cuda_ms=sum(a['cuda_ms'] for a in data),wall_s=m['elapsed'],receipt_sha=sha(d/'receipt.json'),
              device=f['hardware'],complex_type=f['dtype'],tf32=f['tf32'])
    return dict(readings=data,bands=bands,traces=traces,budget=budgets,replay=replay,timing=[usage])
def tests(rows,replay):
    by={q['label']:q for q in rows};checks=[]
    locked=load(D/'protocol.json')['preregistered_checks']
    def item(tag,passed,calc,quantity,limit,units):
        assert tag in [v['test'] for v in locked]
        checks.append(dict(test=tag,passed=bool(passed),quantity=quantity,measured=calc,comparison=limit,units=units,
               commitment=next(v['criterion'] for v in locked if v['test']==tag)))
    if replay:
        x=max(q[c] for q in replay for c in ('maximum_window_change','maximum_complex_change'))
        assert len(replay)==2 and all(v['planes']==61 for v in replay)
        item('short_prefix_9',x<=1.e-8,x,'maximum_complex_or_window_error','<=1e-8','dimensionless')
    if 'n192_r75' in by:
        q=by['n192_r75'];x=q['end_shell']/(1.-q['window_departure'])
        item('phase_driven_enrichment',x>1.e-8 and q['window_cm']>1.e-4,x,'fraction_at_n192_r75','>1e-8 and window_cm >1e-4','fraction')
    for test,left,right in [('0.75_vs_0.5','n224_r100','n224_r150'),('0.375_vs_0.25','n320_r200','n320_r300')]:
        if not {left,right}<=by.keys():continue
        v=by[left]['endpoint_fund_db'];w=by[right]['endpoint_fund_db']
        item(test,v>10*w,v/max(1.e-20,w),'terminal_attenuation_ratio','>10','ratio')
    if len(rows)==34:
        item('zero_absorber',max(q['max_power_deviation'] for q in rows if q['no_absorber'])<=1e-9,
           max(q['max_power_deviation'] for q in rows if q['no_absorber']),'max_window_drift','<=1e-9','linear')
        peak=max(q['endpoint_fund_db'] for q in rows if q['step_um']==.25)
        item('step_025',peak<1.e-5,peak,'peak_fundamental_loss','<1e-5','dB')
        # This is only a deterministic implementation check of the analytical criterion.
        failures=sum(int((q['even_kinetic_max_rad_um']>=q['shell_center_rad_um'])!=q['shell_access']) for q in rows)
        item('phase_permission',failures==0,failures,'discrete_even_cutoff_inconsistent','==0','cases')
        v=by['n260_r150'];w=min(by[key]['endpoint_window_db'] for key in ('n192_r75','n320_r200'))
        item('unequal_severity',v['shell_access'] and v['endpoint_window_db']<w,
                v['endpoint_window_db']/w,'n260_window_loss_relative_to_smaller_control','<1 and shell_access','ratio')
        assert len(checks)==len(locked)==8
    return checks
def update(done):
    jobs={k:v for k,v in done.items() if k.startswith(PROBE)}
    if not jobs:return
    path=D/'processed.json';stamp=dict(code=sha(Path(__file__)),shared=sha(P/'cuda_drift.py'),protocol=sha(D/'protocol.json'),
                                       receipts={k:m['outputs']['receipt.json'] for k,(d,m) in jobs.items()})
    if path.exists() and load(path)['source']==stamp and (D/'readings.csv').is_file():return
    records=defaultdict(list);science=[]
    for k,(d,m) in sorted(jobs.items()):
        rows=rows_for(k,d,m)
        for field,vals in rows.items():records[field].extend(vals)
        bad=any(q['max_power_deviation']>1.e-9 for q in rows['readings'] if q['no_absorber'])
        science.append(dict(id=k,status='UNCONVERGED' if bad else 'PARTIALLY_VALIDATED',
           evidence=(D/'readings.csv').relative_to(R).as_posix(),
           reason='直导误差及零吸收对照。逐格点、复场和预先限定的机制核验分开记录。'))
    records['tests']=tests(records['readings'],records['replay'])
    for key,v in records.items():
        if v:table(D/(key+'.csv'),v)
    table(B/'cuda_ruler.science.csv',science)
    save(path,dict(source=stamp,rows=len(records['readings']),checks=len(records['tests']),
        passed=sum(x['passed'] for x in records['tests']),
        max_energy_closure=max(v['power_budget_closure'] for v in records['readings']),
        cautions=['Zero absorber is a norm-conservation control, not the physical exterior boundary.',
            'The comparing eigenmode solves the conservative transverse semidiscrete operator. The standard absorber is absent from that ideal comparison.',
            'The first extra spectral shell merely identifies a possible numerical resonance. Even-parity support and the matrix elements are also required. Finite bins need not lie on the shell.',
            'No device-specific denominator has been replaced. No number here is material absorption or inter-guide crosstalk.']))
if __name__=='__main__':
    from reduce import done
    update(done())
