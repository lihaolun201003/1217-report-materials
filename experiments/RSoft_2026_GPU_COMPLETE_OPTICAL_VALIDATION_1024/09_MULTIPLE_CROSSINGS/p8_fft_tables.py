"""Consolidate native-independent complex transfer data after common-scheduler receipts."""
from p8_common import *
import numpy as np
def verify(rec,job,name):
    p=JOBS/job[3:]/name
    assert sha(p)==rec.done[job]['outputs'][name],(job,name)
    return p
def summarize(vals):
    values=np.array([float(x) for x in vals if x not in (None,'')],float)
    if not values.size:return {}
    assert np.isfinite(values).all()
    return dict(count=len(values),minimum_db=float(np.min(values)),maximum_db=float(np.max(values)),
        span_db=float(np.ptp(values)),median_db=float(np.median(values)),
        positive_n=int((values>0).sum()),negative_n=int((values<0).sum()),absolute_above_005db=int((abs(values)>.005).sum()))
def reference(job):return (JOBS/job[3:]).relative_to(ROOT.parent).as_posix()
def fft_tables(rec):
    singles=[];phase=[];shifts=[];sweeps=[];combos=[];sectors=defaultdict(dict);deltas=[]
    for f in ['fft_plan.csv','fft_additional_plan.csv']:
        if not (ROOT/f).exists():continue
        for r in rows(ROOT/f):
            job=r['id'];name=job[3:];q=rec.load(name,'analysis.json')
            if not q:continue
            inp=jread(JOBS/name/'input.json')
            assert uid(inp)==q['identity']==r['identity']
            assert q['internal_cut_max_error']<2e-10 and q['scalar_parity_test']<2e-12
            active=[int(inp[k]['event']) for k in ('a','b')]
            label=name[4];tier=q['tier'];key=(label,tier)
            assert label in 'GVHR'
            sectors[key][q['parity']]=job
            meta=dict(job=job,group=label,board=r['board'],events=active,tier=tier,parity=q['parity'],physical_separation_um=q['physical_separation_um'])
            m=q['nominal'];p=q['projected_at_midpoint']
            out={**meta,'dx_um':q['dx'],'ds_um':q['ds'],'half_width_um':q['box'],'absorber_depth_um':q['cap'],'actual_unperturbed_gap_um':q['gap_um'],
               'legacy_delta_max_db':max((abs(x) for x in q['legacy_errors_db'].values()),default=None),'midcut_error':q['internal_cut_max_error'],
               'parity_residual':q['scalar_parity_test'],'source':reference(job)+'/analysis.json','samples':q['sampled_shifts'],**m}
            for sc in ('fund','guided'):
                if sc+'_interaction_db' not in m:continue
                k=sc+'_interaction_db';j=sc+'_joint_db'
                assert abs(m[k]-(m[j]-m[sc+'_a_db']-m[sc+'_b_db']))<1e-9
                out[sc+'_projected_mid_interaction_db']=p[k]
                out[sc+'_projected_mid_joint_db']=p[j]
                out[sc+'_full_minus_projected_db']=m[k]-p[k]
                out[sc+'_above_005db_at_nominal']=abs(m[k])>.005
            singles.append(out)
            values=cread(verify(rec,job,'delay.csv.gz'));assert len(values)==q['sampled_shifts']
            shifts.extend(dict(**meta,**s) for s in values)
            for sc in ('fund','guided'):
                k=sc+'_interaction_db'
                if k not in values[0]:continue
                # Do not pool different board geometries or amplitudes.
                vals=[z[k] for z in values]
                sweeps.append(dict(**meta,scope=sc,minimum_shift_um=values[0]['shift_um'],maximum_shift_um=values[-1]['shift_um'],
                    **summarize(vals)))
            if q['parity']=='even':
                group=defaultdict(list)
                for z in rows(verify(rec,job,'mixture.csv.gz')):group[float(z['odd_power'])].append(z)
                for frac,items in group.items():
                    for sc in ('fund','guided'):
                        k=sc+'_interaction_db';good=[s for s in items if s[k]]
                        if not good:continue
                        extreme=lambda s:float(s[k])
                        phase.append(dict(**meta,scope=sc,incident_odd_x_power=frac,
                             min_phase_deg=min(good,key=extreme)['phase_deg'],max_phase_deg=max(good,key=extreme)['phase_deg'],
                             **summarize([v[k] for v in good])))
            rec.quality_group(name,'PARTIALLY_VALIDATED','fft_cluster_endpoints.csv',
              '独立标量正向传播。内部截面恒等式、奇偶对称性和无增益检查通过。不能据此归入双向矢量串扰。')
    for (label,tier),q in sorted(sectors.items()):
        if set(q)!={'even','odd'}:continue
        even=np.load(verify(rec,q['even'],'transfer.npz'));odd=np.load(verify(rec,q['odd'],'transfer.npz'))
        assert np.array_equal(even['delay_um'],odd['delay_um'])
        delay=even['delay_um'];mats=np.zeros((len(delay),4,3,3),complex)
        mats[:,:,:2,:2]=even['maps'];mats[:,:,2:,2:]=odd['maps']
        sigma=np.linalg.svd(mats,compute_uv=False)
        assert np.max(sigma)<1.+1e-8
        k=int(np.argmin(abs(delay)));assert abs(delay[k])<1e-15
        assert np.max(abs(mats[k,:,:2,:2]-even['full']))<1e-11
        names=['fund','odd_x','odd_y'];arms=['blank','A','B','AB']
        dest=ROOT/'modal_maps'/('transfer_'+label+tier+'.npz')
        if not dest.exists():
            b=io.BytesIO()
            np.savez_compressed(b,shift_um=delay,transfer=mats,modes=names,arms=arms,convention='[gap increment,arm,output,input], forward only, complex field amplitude')
            store(dest,b.getvalue())
        with np.load(dest) as f:assert np.array_equal(f['transfer'],mats)
        for j,a in enumerate(arms):
            for i,launch in enumerate(names):
                amp=mats[k,j,:,i];power=np.abs(amp)**2
                combos.append(dict(group=label,tier=tier,arm=a,launch=launch,receiver_fund=float(power[0]),
                    receiver_odd_x=float(power[1]),receiver_odd_y=float(power[2]),total_transmitted_guided=float(power.sum()),
                    amplitude_real=amp.real.tolist(),amplitude_imag=amp.imag.tolist(),
                    max_singular_value_at_nominal=float(sigma[k,j,0]),max_singular_value_over_sweep=float(np.max(sigma[:,j])),
                    source=dest.relative_to(ROOT.parent).as_posix(),even_run=q['even'],odd_run=q['odd']))
        even.close();odd.close()
    by={(r['group'],r['tier'],r['parity']):r for r in singles}
    for a in singles:
        ref={'F':'M','U':'F','W':'M','FW':'F','UW':'U','L':'F','T':'F'}.get(a['tier'])
        key=(a['group'],ref,a['parity'])
        if not ref or key not in by:continue
        b=by[key];d=dict(group=a['group'],board=a['board'],events=a['events'],before=ref,after=a['tier'],parity=a['parity'])
        for scope in ('fund','guided'):
            for tag in ('joint_db','interaction_db','a_db','b_db'):
                k=scope+'_'+tag
                if k not in a or k not in b:continue
                d['delta_'+k]=a[k]-b[k]
                d['pass_005_'+k]=abs(a[k]-b[k])<=.005
        deltas.append(d)
    for f,v in [('fft_cluster_endpoints.csv',singles),('fft_spacing_samples.csv.gz',shifts),('fft_spacing_limits.csv',sweeps),
             ('fft_input_phase_sensitivity.csv',phase),('fft_three_mode_power.csv',combos),('fft_neighbor_grid_changes.csv',deltas)]:
        if v:table(f,v)
    return singles
