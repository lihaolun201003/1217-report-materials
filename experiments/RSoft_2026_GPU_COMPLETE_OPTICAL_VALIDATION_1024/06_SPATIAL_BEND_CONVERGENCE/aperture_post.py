"""Read back same-aperture tests, scalar fields and prospective short-route checks."""
from aggregate import *
from suffix_post import db,wrap
from record import atomic
A=B/'terminal_models';F=A/'apertures'
def verify(items,p):
    data=[];proof=[];science=[]
    for n in [24,28,32]:
        key=f'bfit_aperture_sem_{n}'
        if key not in items:continue
        d,m=items[key]
        for f in ('diagnostics.json','fields.npz','results.csv'):assert sha(d/f)==m['outputs'][f]
        z=load(d/'diagnostics.json');raw=read(d/'results.csv')
        assert z['code']==sha(P/'aperture_sem.py') and z['code'] in m['source_hashes'].values()
        assert z['profile']==sha(F/'plan.json') and z['archive']==m['outputs']['fields.npz']
        assert z['cases']==len(raw)==30 and z['max_full_power_error']<1.e-9 and z['gram_error']<1.e-9
        assert sha(d/'input.json')==m['inputs']['input.json']
        ev=(d/'results.csv').relative_to(R).as_posix()
        proof.append(dict(id=key,**z,evidence=ev,source_sha=m['outputs']['results.csv']))
        for q in raw:
            for k in ('trap','rect','gauss','gll','full'):
                assert abs(val(q,k+'_db')-db(q[k+'_out'],q[k+'_in']))<1.e-11
            assert val(q,'n_basis')==n and val(q,'half_width')==p['resolutions'][q['dim']][0]
            data.append(dict(**q,id=key,evidence=ev,source_sha=m['outputs']['results.csv'],accepted_until_epoch=m['end']))
        science.append(dict(id=key,status='PARTIALLY_VALIDATED',evidence=ev,
              reason='同位置同截幅标量场核对，原整窗偏差及裁窗结果同时保留。对照仅覆盖末段。'))
    return data,proof,science
def loss_check(data,p,new):
    original={(v['history'],v['route_id']):v for v in read(A/'historical.csv') if v['scope']=='window'}
    panel={(v['input'],v['target']):v for v in load(A/'plan.json')['targets']}
    hist=[];pros=[];native={q['id']:q for q in new}
    for q in data:
        key=q['history'],q['target']
        old=original.get(key);target=panel[key]
        def check(loss):
            e0=val(q,'full_db')-loss;e=val(q,'trap_db')-loss
            maximum=max(abs(val(q,k+'_db')-loss) for k in ('trap','rect','gauss','gll'))
            return dict(actual_db=loss,original_error_db=e0,matched_error_db=e,
                abs_error_reduction=1.-abs(e/e0) if abs(e0)>1.e-10 else None,
                max_abs_four_errors_db=maximum,worst_agreement=maximum<=EPS,
                integration_stable=val(q,'integration_spread_db')<=p['independent_integration_db'],
                original_within005=abs(e0)<=EPS,matched_within005=abs(e)<=EPS)
        if old and q['dim']==('U' if old['grid']=='U' else 'M'):
            assert val(old,'length_um')==val(q,'matched_length_um')
            assert old['source']==q['profile_sha']
            hist.append(dict(**q,native_grid=old['grid'],version=old['version'],**check(val(old,'raw_transfer_db'))))
        if target['kind']=='terminal':
            for k in target['native']:
                t=native.get(k)
                if k.split('_')[-1]!=q['dim']:continue
                row=dict(**q,native_id=k,registered=target['state_at_registration'][k],available=t is not None)
                if t:
                    assert t['incident_sha256']==target['incident_sha']
                    assert val(t,'pad_um')==val(q,'half_width')
                    dz=val(q,'matched_length_um')-val(t,'z_end_um')
                    loss=db(t['end_window'],t['input_window'])
                    row.update(matched_station_um=dz,blind=val(t,'begin_epoch')>q['accepted_until_epoch'] and row['registered']=='NOT_STARTED',
                        native_sha=t['monitor_sha256'],native_field=t['field_sha256'],valid_readout=t['status']=='PARTIALLY_VALIDATED' and abs(dz)<.05,
                        **check(loss))
                pros.append(row)
    return hist,pros
def shape(q,d,expected_sha,station,who):
    import numpy as np
    from verify_migration import pb
    k=q['shape_key'];n=int(q['n_basis']);grid=q['dim']
    raw=F/str(n)/'fields.npz'
    file=F/'shape_cache'/(who+'_'+str(n)+'.json')
    if file.is_file():
        v=load(file)
        if v['metric_sha']==sha(Path(__file__)) and v['field_sha']==expected_sha and v['source_sha']==q['source_sha']:
            return v
    assert sha(d/'out.fld')==expected_sha
    x,y,w,z=pb.read_field(d/'out.fld')
    assert abs(z-station)<.05 and len(x)==int(q['sample_count']) and np.max(abs(x-y))<1.e-11
    assert abs(x[-1]-val(q,'half_width'))<1.e-10 and abs(x[1]-x[0]-val(q,'spacing'))<1.e-10
    with np.load(raw,allow_pickle=False) as fields:
        g=fields['sample_'+grid];U=fields[k+'_out'].reshape(n,n)
        wave=g@U@g.T
    dx=x[1]-x[0]
    assert abs(np.linalg.norm(wave)**2*dx*dx-val(q,'rect_out'))<1.e-9
    # Analytic one-parameter best phase aligned without any mode-wise fit.
    def unit(f):return f/np.linalg.norm(f)
    orig=unit(w);sem=unit(wave)
    phase=float(np.angle(np.vdot(sem,orig)));sem*=np.exp(1j*phase)
    fidelity=float(abs(np.vdot(orig,sem))**2)
    assert abs(np.linalg.norm(orig-sem)**2-2*(1-math.sqrt(fidelity)))<1.e-10
    assert abs(np.linalg.norm(orig)**2-1)<1.e-9
    def energy(f):return float(np.vdot(f,f).real)
    previous=pb.BASIS
    try:
        if pb.BASIS!=P/'jobs/v_even':
            pb.ortho_projector.cache_clear();pb.BASIS=P/'jobs/v_even'
        projector,area,dev=pb.ortho_projector(tuple(x),tuple(y))
        b=projector.conj().T/math.sqrt(area)
        assert np.max(abs(b.conj().T@b-np.eye(3)))<1.e-9
        v0=projector@orig.ravel()/math.sqrt(area)
        v1=projector@sem.ravel()/math.sqrt(area)
        e0=orig.ravel()-b@v0;e1=sem.ravel()-b@v1
        e2=energy(e1-e0);assert abs(energy(orig-sem)-e2-energy(v0-v1))<1.e-9
        qx=wrap(float(np.angle(v1[1]/v1[0],deg=True)-np.angle(v0[1]/v0[0],deg=True))) if abs(v0[1])**2>1.e-6 else None
        qy=wrap(float(np.angle(v1[2]/v1[0],deg=True)-np.angle(v0[2]/v0[0],deg=True))) if abs(v0[2])**2>1.e-6 else None
    finally:
        if pb.BASIS!=previous:pb.ortho_projector.cache_clear();pb.BASIS=previous
    other=abs(np.vdot(e0,e1))**2/(energy(e0)*energy(e1)) if min(energy(e0),energy(e1))>1.e-10 else None
    info=dict(history=q['history'],target=q['target'],case=who,n_basis=n,grid=grid,dx=dx,z_um=z,half_width=x[-1],
          field_sha=expected_sha,source_sha=q['source_sha'],metric_sha=sha(Path(__file__)),native_shape=str(d/'out.fld'),
          entry=k,sampled_field_data=raw.relative_to(R).as_posix(),phase_alignment_deg=math.degrees(phase),
          complex_fidelity=fidelity,normalized_l2_error=np.linalg.norm(orig-sem),omitted_subspace_fidelity=other,
          native_fund_fraction=abs(v0[0])**2,sem_fund_fraction=abs(v1[0])**2,
          fund_fraction_shift_db=db(abs(v1[0])**2,abs(v0[0])**2),
          native_guided_fraction=energy(v0),sem_guided_fraction=energy(v1),
          guided_fraction_shift_db=db(energy(v1),energy(v0)),oddX_phase_error_deg=qx,oddY_phase_error_deg=qy,
          mismatch_power=energy(orig-sem),mismatch_inside_modes=energy(v1-v0),mismatch_outside_modes=e2,
          outside_modes_share=e2/energy(orig-sem),native_outside_modes=energy(e0),sem_outside_modes=energy(e1))
    if n==32 and who.startswith('prior_'):
        file_arrays=file.with_suffix('.npz')
        def write(temp):
            with temp.open('wb') as fp:
                np.savez_compressed(fp,x=x,y=y,native=orig,spectral=sem,other_native=e0.reshape(orig.shape),other_spectral=e1.reshape(orig.shape))
        atomic(file_arrays,write)
        info.update(field_array=file_arrays.relative_to(R).as_posix(),array_sha=sha(file_arrays))
    save(file,info)
    return info
def update(new,items):
    if not (F/'plan.json').exists():return
    plan=load(F/'plan.json')
    rows,quality,science=verify(items,plan)
    if not rows:return
    history,pros=loss_check(rows,plan,new)
    by={x['key']:x for x in plan['inputs']};lookup={q['id']:q for q in new}
    fields=[];marks=[]
    for q in history:
        src=by[q['history']]
        fields.append(shape(q,Path(src['path']),src['shape_sha'],src['station_um'],'prior_'+q['history']))
    for q in pros:
        if q['available'] and q['valid_readout']:
            src=lookup[q['native_id']]
            fields.append(shape(q,R/src['path'],src['field_sha256'],val(src,'z_end_um'),src['id']))
    by=defaultdict(dict)
    for q in history:by[q['history']][int(q['n_basis'])]=q
    for name,u in by.items():
        if len(u)!=3:continue
        e=[val(u[n],'matched_error_db') for n in (24,28,32)]
        worst=max(v['max_abs_four_errors_db'] for v in u.values())
        change=max(abs(e[i+1]-e[i]) for i in (0,1))
        stable=all(v['integration_stable'] for v in u.values())
        good=abs(worst)<=EPS and change<=EPS and stable
        marks.append(dict(history=name,target=u[32]['target'],version=u[32]['version'],native_grid=u[32]['native_grid'],
             basis24_error_db=e[0],basis28_error_db=e[1],basis32_error_db=e[2],max_adjacent_change_db=change,
             max_error_three_bases_four_integrals_db=worst,integration_stable=stable,
             aperture_observable_check=good,eligible_for_replacement=False))
    for name,values in [('quality',quality),('reconstructed',rows),('historical',history),
                         ('forecasts',pros),('shapes',fields),('readout_checks',marks)]:
        if values:table(F/(name+'.csv'),values)
    table(B/'aperture.science.csv',science)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
