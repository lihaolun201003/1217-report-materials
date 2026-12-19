"""Frequency-domain postprocessing of completed reference and route fields.
All FFTs here are measurements of archived end planes. No propagation is performed.
"""
from aggregate import *
from cuda_step import D,PACK,J
from cuda_post import summarize,wrap
import numpy as np
import json,itertools,hashlib
SCOPES=(*SC,'window')
def db(x):return -10.*np.log10(x)
def signatures(done):
    out=[]
    for k,(d,m) in sorted(done.items()):
        if not k.startswith('bfit_cuda_'):continue
        q=load(d/'input.json')
        assert m['state']=='COMPLETED' and m['rc']==0 and not m['missing']
        assert m['inputs']['input.json']==sha(d/'input.json')
        assert m['outputs']['receipt.json']==sha(d/'receipt.json')
        if k.startswith('bfit_cuda_check_'):
            x=load(R/q['source']/'input.json')['items'][0]
            assert x['key']==q['input_key']
            out.append((k,d,m,'',x,'short_'+q['label'],'backend_check'))
        elif k.startswith('bfit_cuda_route_'):out.append((k,d,m,'',q,q['label'],'pilot_route'))
        elif k.startswith('bfit_cuda_grid_'):out.append((k,d,m,'',q,q['label'],'mesh_test'))
        elif k.startswith('bfit_cuda_pack_'):
            for name,a in q['arms'].items():out.append((k,d,m,name+'_',a['definition'],a['label'],'paired_routes'))
        elif k.startswith('bfit_cuda_step_'):
            receipt=load(d/'receipt.json')
            assert receipt['dtype']=='complex128' and receipt['hits']>=3 and receipt['protocol']==sha(D/'protocol.json')
            assert receipt['source']==q['code']==sha(P/'cuda_step.py')
            assert receipt['input_sha']==sha(d/'input.json') and all(m['outputs'][f]==s for f,s in receipt['outputs'].items())
            for board,a in q['arms'].items():out.append((k,d,m,board+'_',a,board+'_26_step'+d.name,'step_test'))
    return out
def spectrum(f,K,shell,h):
    assert f.dtype==np.complex128 and f.shape==K.shape
    p=abs(np.fft.fft2(f,norm='ortho'))**2
    area=float(np.vdot(f,f).real);error=abs(p.sum()-area)
    assert error<1.e-11
    bins=[]
    for band in [0.005,.01,.02,.04,.08]:
        a=abs(K-shell);inside=a<band;halo=(a>=band)&(a<3*band)
        tot=p[inside].sum();ref=p[halo].sum()
        bins.append(dict(half_width=band,n_on=int(inside.sum()),n_side=int(halo.sum()),
            power_on=float(tot),power_side=float(ref),per_bin_concentration=float(tot*halo.sum()/(ref*inside.sum())) if inside.any() and ref>0 else None))
    return dict(total_power=area,parseval_abs_error=float(error),power_high_halfcycle=float(p[K*h>math.pi].sum()),
           power_shell_002=bins[2]['power_on'],concentration_002=bins[2]['per_bin_concentration']),bins
def fit(z,x):
    a,b=np.polyfit(z,x,1)
    err=x-b-a*z
    return float(a),float(np.sqrt(np.mean(err*err))),float(np.max(abs(err)))
def inspect(k,d,m,p,q,label,typ):
    source=d/(p+'trajectory.npz')
    for f in (p+'trajectory.npz',p+'answer.json',p+'device.json'):
        assert m['outputs'][f]==sha(d/f)
    cfg=q['cfg'];ans=load(d/(p+'answer.json'));dev=load(d/(p+'device.json'))
    assert dev['dtype']=='complex128' and dev['source']==sha(P/'cuda_bpm.py') and dev['definition']==sha(V/'scripts/field.py')
    n=dev['n'];dx=cfg['dx'];h=cfg['ds'];k0=2*math.pi/cfg['wave'];beta=k0*cfg['no']
    symbol=4*np.sin(math.pi*np.fft.fftfreq(n))**2/dx**2
    K=(symbol[None,:]+symbol[:,None])/(2*beta);Kmax=4/(beta*dx**2)
    assert abs(K.max()-Kmax)<1e-10
    with np.load(source,allow_pickle=False) as a:
        x=a['trace'];y=a['reference'];t=a['s_um'];seq=a['sequence']
        assert np.array_equal(x[:,:2],y[:,:2]) and np.array_equal(seq,np.array(q['seq']))
        # An exact block boundary followed by a fractional geometry endpoint is
        # written only at that endpoint, at most one axial step after the block.
        max_spacing=float(np.max(np.diff(t)))
        assert max_spacing<=dev['period']*h+h+1.e-6 and int(dev['samples'])==len(t)
        assert np.array_equal(x[:,0],t) and abs(t[-1]-sum(v[0] for v in seq)-200)<1.e-6
        meta=a['segment_steps']
        assert int(meta[:,3].sum())==dev['steps'] and abs(np.sum(meta[:,1])-t[-1])<1e-6
        ph=np.unwrap(np.angle(y[:,6]+1j*y[:,9]))
        straight_b=k0*(ans['reference']['neff'][0]-cfg['no'])
        rate,rms,peak=fit(t,ph)
        assert straight_b*max_spacing<math.pi and np.max(abs(np.diff(ph)))<math.pi*.9
        core=2*math.pi/h-rate;threshold=2*math.pi/(Kmax+straight_b)
        tau=t>max(500.,.01*t[-1]);assert tau.sum()>30
        slope,l_rms,l_peak=fit(t[tau],db(y[tau,2]))
        ref,bands=spectrum(a['reference_field'],K,core,h)
        obj,other=spectrum(a['field'],K,core,h)
        nominal=dict(board=label.split('_')[0],route_id=label.split('_')[1],grid=label.split('_')[2])
        if typ=='backend_check':nominal=dict(board='component',route_id=q['name'],grid='archived')
        common=dict(id=k,prefix=p,label=label,kind=typ,**nominal,dx_um=dx,dz_um=h,n=n,
                    sequence=q['source']['sequence'] if typ!='backend_check' else q['key'])
        out=dict(**common,raw_reference_sha=m['outputs'][p+'trajectory.npz'],physical_key=q.get('identity',q.get('key')),
             spectral_law=cfg['law'],half_window_um=cfg['half'],cap_um=cfg['cap'],total_length_um=float(t[-1]),
             max_kinetic_rad_um=Kmax,max_step_phase_rad=Kmax*h,critical_first_step_um=threshold,
             shell_accessible=core<=Kmax,frequencies_in_shell=bands[2]['n_on'],
             shell_center_rad_um=core,fit_phase_slope=rate,mode_phase_slope=straight_b,
             reference_fit_drift_rad_um=rate-straight_b,drift_deg=math.degrees(t[-1]*(rate-straight_b)),
             phase_rms_rad=rms,max_phase_deviation_rad=peak,ruler_db_per_cm=1.e4*slope,
             ruler_fit_rms_db=l_rms,ruler_fit_peak_db=l_peak,steps=dev['steps'],
             fractional_steps=int(np.sum(meta[:,2]<h-1.e-8)),samples=len(t),max_saved_interval_um=max_spacing,
             trajectory=source.relative_to(R).as_posix(),mode_sha=dev['mode_sha'],
             **{'reference_'+tag:v for tag,v in ref.items()},**{'device_'+tag:v for tag,v in obj.items()})
        output=np.flatnonzero(t>=t[-1]-100.000001);assert len(output)>=4
        z=y[output];z1=x[output];maxp={}
        for sc in SCOPES:
            def series(arr):
                if sc=='fund':return arr[:,2]
                if sc=='guided':return arr[:,2:5].sum(axis=1)
                return arr[:,5]
            raw=float(db(ans['sample'][sc]));ruler=float(db(ans['reference'][sc]))
            normalized=float(ans[sc+'_db'])
            assert abs(raw-ruler-normalized)<1e-9
            assert abs(float(db(series(z1)[-1]))-raw)<1e-9 and abs(float(db(series(z)[-1]))-ruler)<1e-9
            spread=float(np.ptp(db(series(z1)/series(z))))
            out.update({f'{sc}_raw_db':raw,f'{sc}_ruler_db':ruler,f'{sc}_excess_db':normalized,
                        f'{sc}_readout_db':spread,f'{sc}_ruler_readout_db':float(np.ptp(db(series(z))))})
        if typ!='backend_check':
            gauge=a['gauge_to_native']
            amps=(x[-1,6:9]+1j*x[-1,9:12])*gauge
            for tag,amp in zip(('fund','oddX','oddY'),amps):
                out[tag+'_power']=float(abs(amp)**2)
                out[tag+'_phase_deg']=float(np.angle(amp*amps[0].conjugate(),deg=True)) if abs(amp)**2>1.e-6 else None
        bins=[dict(**common,field=field,**z) for field,v in [('reference',bands),('device',other)] for z in v]
    return out,bins
def mismatch(test,base):
    x=test.ravel();y=base.ravel();nx=np.linalg.norm(x);ny=np.linalg.norm(y)
    score=np.vdot(y,x)/(nx*ny);ph=np.angle(score)
    shape=np.linalg.norm(x*np.exp(-1j*ph)/nx-y/ny)
    assert abs(shape**2-2*(1-abs(score)))<1.e-10
    return dict(fidelity=float(abs(score)**2),uniform_phase_deg=math.degrees(ph),raw_l2=float(np.linalg.norm(x-y)),
           aligned_l2=float(np.linalg.norm(x*np.exp(-1j*ph)-y)),normalized_aligned_l2=float(shape),
           passive_power_bound=math.sqrt(max(0.,1.-abs(score)**2)),norm_difference=float(nx-ny))
def comparisons(rows):
    by=defaultdict(list);pairs=defaultdict(dict);contrast=[];resolved=[];step=[];fields=[]
    for a in rows:
        if a['kind']=='backend_check':continue
        k=(a['board'],a['route_id'],a['sequence'],a['dx_um'],a['n'],a['mode_sha'])
        by[k].append(a)
        if a['board'] in ('O1','O2') and a['route_id']=='26' and a['n']==192 and a['dx_um']==.25:pairs[a['dz_um']][a['board']]=a
    for h,side in sorted(pairs.items()):
        if len(side)<2:continue
        v,w=side['O2'],side['O1'];assert abs(v['total_length_um']-w['total_length_um'])<1.e-6
        for sc in SCOPES:
            delta=lambda suffix:v[sc+suffix]-w[sc+suffix]
            assert abs(delta('_excess_db')-delta('_raw_db')+delta('_ruler_db'))<1.e-10
            contrast.append(dict(dz_um=h,scope=sc,id=v['id'],O2=v['label'],O1=w['label'],shell_accessible=v['shell_accessible'],
                      O2_minus_O1_db=delta('_excess_db'),raw_delta_db=delta('_raw_db'),ruler_delta_db=delta('_ruler_db'),
                      max_single_reference_db=max(abs(t[sc+'_ruler_db']) for t in side.values()),
                      readout_sum_db=v[sc+'_readout_db']+w[sc+'_readout_db']))
    for k,a in by.items():
        if len(a)<2:continue
        g=sorted(a,key=lambda q:q['dz_um'])
        assert len({q['dz_um'] for q in g})==len(g)
        for i,coarse in enumerate(g[1:],1):
            for name,fine in [('finest_measured',g[0]),('adjacent',g[i-1])]:
                if name=='finest_measured' and k[1]=='26' and abs(fine['dz_um']-.5)>1.e-10:continue
                r=dict(board=k[0],route_id=k[1],dx_um=k[3],n=k[4],comparison=name,
                       sequence=k[2],coarse_id=coarse['id'],fine_id=fine['id'],coarse_step_um=coarse['dz_um'],
                       fine_step_um=fine['dz_um'],coarse_label=coarse['label'],fine_label=fine['label'])
                assert abs(coarse['total_length_um']-fine['total_length_um'])<1.e-6
                with np.load(R/coarse['trajectory'],allow_pickle=False) as c,np.load(R/fine['trajectory'],allow_pickle=False) as f:
                    assert np.array_equal(c['x_um'],f['x_um']) and np.array_equal(c['sequence'],f['sequence'])
                    for tag,s in [('device','field'),('reference','reference_field')]:
                        fields.append(dict(**r,field=tag,**mismatch(c[s],f[s])))
                for sc in SCOPES:
                    delta=lambda suffix:coarse[sc+suffix]-fine[sc+suffix]
                    raw=delta('_raw_db');ref=delta('_ruler_db');diff=delta('_excess_db')
                    assert abs(diff-raw+ref)<1.e-10
                    variations=coarse[sc+'_readout_db']+fine[sc+'_readout_db']
                    rec=dict(**r,scope=sc,raw_change_db=raw,matched_ruler_change_db=ref,
                              excess_change_db=diff,sum_endpoint_ranges_db=variations,
                              abs_change_plus_ranges_db=abs(diff)+variations,
                              passes_005=abs(diff)<=EPS,passes_005_with_endpoint_range=abs(diff)+variations<=EPS)
                    for axis in ('oddX','oddY'):
                        x,y=coarse[axis+'_phase_deg'],fine[axis+'_phase_deg']
                        rec[axis+'_phase_change_deg']=wrap(x-y) if x is not None and y is not None else None
                    step.append(rec)
    for sc in SCOPES:
        data=[a for a in contrast if a['scope']==sc];fine=[v for v in data if v['dz_um']==.5]
        if not fine:continue
        low=fine[0]
        for z in data:
            gap=z['O2_minus_O1_db']-low['O2_minus_O1_db']
            rdr=z['readout_sum_db']+low['readout_sum_db'] if z is not low else 0.
            resolved.append(dict(**z,versus_step_050_db=gap,
                raw_component_db=z['raw_delta_db']-low['raw_delta_db'],ruler_component_db=low['ruler_delta_db']-z['ruler_delta_db'],
                joint_endpoint_range_db=rdr,comparison_abs_with_readout_db=abs(gap)+rdr,
                sign_matches_fine=z['O2_minus_O1_db']*low['O2_minus_O1_db']>0,passes_005=abs(gap)<=EPS))
    return contrast,resolved,step,fields
def update(done):
    cases=signatures(done)
    if not cases:return
    f=D/'drift_processed.json';signature=dict(program=sha(Path(__file__)),case_hashes=sorted([m['outputs'][p+'trajectory.npz'] for k,d,m,p,q,l,t in cases]))
    if f.exists() and load(f)['source']==signature and (D/'controls.csv').is_file():return
    allrows=[];spectrum=[];science=[]
    for k,d,m,p,q,l,t in cases:
        tag=m['outputs'][p+'trajectory.npz'];j=D/'post'/f'{k}_{p}checked.json'
        stamp=dict(program=signature['program'],field=tag,json=m['outputs'][p+'answer.json'],timing=m['outputs'][p+'device.json'])
        if j.exists() and load(j)['stamp']==stamp:
            a=load(j);item=a['row'];bands=a['bands']
        else:
            item,bands=inspect(k,d,m,p,q,l,t)
            save(j,dict(stamp=stamp,row=item,bands=bands))
        allrows.append(item);spectrum.extend(bands)
    pairs,deltas,steps,fields=comparisons(allrows)
    for k in sorted({a['id'] for a in allrows if a['kind']=='step_test'}):
        y=[a for a in allrows if a['id']==k]
        assert len(y)==2
        bad=any(v[sc+'_readout_db']>EPS for v in y for sc in SC)
        science.append(dict(id=k,status='UNCONVERGED' if bad else 'PARTIALLY_VALIDATED',
              evidence=(D/'controls.csv').relative_to(R).as_posix(),
              reason='只检验独立标量 FFT 的步长影响。输出面、直导、复场和功率判据分列，无单档绝对收敛结论。'))
    for stem,rows in [('controls',allrows),('spectra',spectrum),('contrast',pairs),('pair_budget',deltas),
                      ('error_budget',steps),('field_change',fields)]:
        if rows:table(D/(stem+'.csv'),rows)
    if science:table(B/'cuda_step.science.csv',science)
    save(f,dict(source=signature,fields=len(allrows),max_parseval_error=max(q['reference_parseval_abs_error'] for q in allrows),
       interpretation=['No propagation performed by this script. All fields and the recorded straight are matched in each archived device calculation.',
       'Kinetic phase wrap permits resonance. It neither proves causation nor defines an instability of an exact unitary FFT step.',
       'Shell width is varied over five choices. Power comparison uses twice the width on each side and divides by the exact bin count.',
       'The 0.5 um benchmark is the finest tested here. Changes and end-plane ranges measure sensitivity. They are not rigorous bounds on continuum loss.',
       'Global optical phase is removed only for the shape and overlap diagnostics. The unaligned L2 difference remains reported.',
       'The passive power bound is the normalized pure-state trace distance. It is not a measured coupling coefficient.']))
if __name__=='__main__':
    from reduce import done
    update(done())
