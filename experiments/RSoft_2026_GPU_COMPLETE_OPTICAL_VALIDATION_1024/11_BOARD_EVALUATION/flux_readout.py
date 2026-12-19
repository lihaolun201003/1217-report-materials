"""Compare finite core transfer, surface overlap, sampled detector and actual BeamPROP data without subtraction."""
from board_base import *
from flux_window import MODE,Full,geometry,table,PAIRS,CONFIG,SEM,norm,np
from native_projection import read_field,read_monitor,basis_files,BASIS,BFILES,surface
from scipy.interpolate import RegularGridInterpolator
from functools import lru_cache
P5=NEW/'05_REAL_3D_PROXIMITY'
def publish(name,observations):
    deps=[f'board_flux{s}_{m}'for s in PAIRS for m in CONFIG]
    deps+=[f'board_projection{s}_{t}'for s,t in observations]
    params=[f'{s}_{t}'for s,t in observations]
    return feed(name,[(name,'flux_readout.py',params,['checks.json','closure.csv','operators.npz','readout.csv','input_modes.csv','source_check.csv',
       'native_contrast.csv','history_sensitivity.csv','sources.csv','catalog_items.json'],dict(lane='num',ram=660,priority=16.5,group='board_flux',limit=1,deps=deps))])
def qpow(v):return float(np.vdot(v,v).real)
def status(d):
    task=jread(d/'task.json')
    assert task['rc']==0 and task['state']=='COMPLETED'
    return task
def gauge(M,beta):
    return M*np.sqrt(beta[None,:]/beta[:,None])
def geomread(s,t):
    lead=JOB/f'mix{s}_{t}_src';f=lead/'meta.json'
    meta=jread(f);p=meta['local_window'];h=meta['x_um']
    def line(z):
        a,b=[p['boundary_'+k+z]for k in ('min','max')]
        return np.linspace(round(a,8),round(b,8),round((b-a)/h)+1)
    return meta,h,line(''),line('_y'),f
def sample_planes(R,s,f,X,Y,h,short,files):
    # Input and output reference planes are source-normal. All columns are raw scalar field amplitudes.
    g,meta=geometry(s);b=R['beta'];L=g['L'];q=g['q'];A=g['A'];c=g['c']
    assert np.allclose(g['R'],R['R'])and abs(float(R['L'])-L)<1.e-8
    x=X.ravel();y=Y.ravel();w=h*h
    src,_=f(x,y)
    basis=surface(X[0],Y[:,0]).reshape(3,-1)
    normalized=basis/norm(basis,axis=1)[:,None]/h
    signs=np.sign(np.real(np.diag((normalized.conj()@src.T)*w)))
    assert min(abs(np.diag((normalized.conj()@src.T)*w)))>.95
    gram=src@src.T*w
    planes={}
    for key,z,d in [('in',0.,g['d']),('out',L,g['end_d'])]:
        u=x-d[0];v=y-d[1];qr=c[0]*u+c[1]*v
        W=np.array([op((v,u))for op in short],dtype=complex)
        W=W/norm(W,axis=1)[:,None]/h
        W*=np.exp(1j*(2.*np.pi/1.31*1.5)*qr)
        F,_=f(A[0,0]*u+A[0,1]*v,A[1,0]*u+A[1,1]*v)
        phase=np.exp(1j*b[:,None]*qr)
        Y2=np.exp(1j*b[None,:]*z/q)
        As=(W.conj()@src.T)*w*np.exp(1j*b[None,:]*z)
        Ar=(W.conj()@(F*phase).T)*w*Y2
        planes[key]=dict(source=As,receiver=Ar,gram=W.conj()@W.T*w,shape=F@F.T*(q*w),detector=W)
    return src,gram,signs,planes
def observed(s,t,mixed,meta,X,Y,h,files):
    # Project only the input. Preserve measured paired active and blank records unmodified.
    if mixed:
        dd={k:JOB/f'mix{s}_{t}_{k}'for k in ('src','live','blank','summary','join')}
        f=dd['src']/'out.fld';record,=cread(dd['summary']/'summary.csv');q,=cread(dd['join']/'evidence.csv')
        incident=sha(f);assert incident==q['sha_fld']==record['incident_hash']
        scale=float(q['window'])/float(q['guided_launch'])
        ref=dd['summary']/'summary.csv'
        active,blank=[float(record[f'{q}_endpoint_db'])for q in ('active','blank')]
        local=float(record['local_margin_db']);whole=float(record['whole_blank_margin_db'])
        paths=[f,ref,dd['join']/'evidence.csv',dd['src']/'out.mon',dd['src']/'task.json',dd['summary']/'task.json']
        status(dd['summary']);status(dd['join'])
        for side in ('live','blank'):
            assert sha(dd[side]/'incident.fld')==incident
    else:
        old=meta['old_tier']
        dd={side:P5/'exposure_checks'/f'bpm_test_{s}_{old}_{side}'for side in ('live','blank')}
        f=dd['live']/'incident.dat';ref=P5/'exposure_pairs.csv'
        record,=[r for r in cread(ref) if r['source']==str(s) and r['tier']==old]
        assert sha(f)==sha(dd['blank']/'incident.dat')
        # Exposure tables use incident Y-monitor power as the denominator.
        scale=1./float(record['oddY_initial'])
        active,blank,local,whole=[float(record[k])for k in ('active_db','blank_db','margin_db','all_path_margin_db')]
        paths=[f,ref]
    x,y,u,_=read_field(f)
    if np.array_equal(X[0],x)and np.array_equal(Y[:,0],y):wv=u.ravel()
    else:wv=RegularGridInterpolator((y,x),u,bounds_error=False,fill_value=0.)((Y,X)).ravel()
    supply=qpow(wv)*h*h
    # At most a small discrepancy for a compact or sampled prefix. Retain it as a diagnostic.
    assert .3<supply<1.1
    launch=wv*np.sqrt(scale/supply)
    at_entry=[];measure={}
    for side,target in zip(('live','blank'),(active,blank)):
        p=dd[side]
        status(p)
        paths.extend([p/'out.mon',p/'out.fld',p/'task.json',p/'design.ind'])
        for k in BFILES:assert sha(BASIS/k)==sha(p/k)
        v=read_monitor(p/'out.mon',14 if mixed else 11)
        x,y,E,z=read_field(p/'out.fld')
        assert np.array_equal(x,X[0])and np.array_equal(y,Y[:,0])and abs(z-meta['real_geometry']['L'])<.05
        factor=scale/v[0,2]
        check=db(v[-1,8:11].sum()*factor)
        assert abs(check-target)<.001,(side,target,check)
        at_entry.append(v[0])
        measure[side]=dict(field=E.ravel()*np.sqrt(factor/supply),native_db=target,first_db=db(factor*v[0,8:11].sum()),
            window_check_db=db(qpow(E)*h*h/supply/v[-1,2]),end_monitor=v[-1],factor=factor)
    assert np.allclose(at_entry[0],at_entry[1])
    v=at_entry[0];source=np.sqrt(v[[1,3,4]]*scale/v[2])*np.exp(1j*np.deg2rad(v[5:8]))
    files.extend(paths)
    return launch,source,measure,dict(supply=supply,scale=scale,active_native_db=active,blank_native_db=blank,
        native_local_margin_db=local,native_whole_margin_db=whole,native_background_pass=min(local,whole)>=10.,field_hash=sha(f))
def modesets(a,b):
    assert len(a)==len(b)==3
    return {'projected':a,'monitor':b,'only_fund':a*[1,0,0],'only_X':a*[0,1,0],'only_Y':a*[0,0,1],
             'only_odd':a*[0,1,1],'odd_flipped':a*[1,-1,-1],'fund_reset':np.array([norm(a),0,0],complex),
             'unit_fund':np.array([1.,0.,0.]),'unit_X':np.array([0.,1.,0.]),'unit_Y':np.array([0.,0.,1.])}
def calc(s,t,types,full,op,files,inputs,records,contrasts,profiles,checks):
    meta,h,x,y,f=geomread(s,t);files.append(f)
    X,Y=np.meshgrid(x,y);short=basis_files()
    source,gram,signs,planes=sample_planes(op,s,full,X,Y,h,short,files)
    for mixed in types:
        mode='mixed' if mixed else 'extended_Y'
        launch,nominal,direct,info=observed(s,t,mixed,meta,X,Y,h,files)
        anchor=dict(board='Z1778',source=s,receiver=PAIRS[s],tier=t,launch=mode,step_um=h,length_um=meta['real_geometry']['L'])
        pfix=f'n{s}_{t}_{mode}'
        a=np.linalg.solve(gram,source@launch*h*h)
        b=nominal*signs
        g=a@source;res=launch-g
        power=np.real(np.vdot(a,gram@a));residual=qpow(res)*h*h
        assert abs(power+residual-info['scale'])<1.e-8
        fields={'SEM_entrance':a,'native_entrance_in_SEM_signs':b,'gram':gram}
        inputs.append(dict(**anchor,**info,source_gram_error=norm(gram-np.eye(3)),captured=power,complement=residual,
            projected_fund_power=abs(a[0])**2,projected_odd_X_power=abs(a[1])**2,projected_odd_Y_power=abs(a[2])**2,
            X_phase_deg=np.angle(a[1]/a[0],deg=True)if a[0]else None,Y_phase_deg=np.angle(a[2]/a[0],deg=True)if a[0]else None,
            signs=signs.tolist(),projected_vs_monitor_relative=norm(a-b)/norm(a),absolute_valid=False))
        for key,pl in planes.items():
            for name in ('source','receiver','gram','shape'):fields[key+'_'+name]=pl[name]
        for side,d in direct.items():
            out=planes['out']['detector'].conj()@d['field']*h*h
            start=planes['in']['detector'].conj()@launch*h*h
            own=db(qpow(out));input_own=db(qpow(start))
            fields[side+'_file_projection']=out
            checks.append(dict(**anchor,role=side,raw_readout_db=d['native_db'],independent_readout_db=own,
                 difference_db=own-d['native_db'],file_in_db=input_own,native_in_db=d['first_db'],
                 input_difference_db=input_own-d['first_db'] if input_own is not None and d['first_db'] is not None else None,
                 restored_power_error_db=d['window_check_db'],detector_gram=norm(planes['out']['gram']-np.eye(3)),absolute_valid=False))
        beta=op['beta'];K=gauge(op['K_receiver'],beta);Ks=gauge(op['K_source'],beta)
        M=planes['out']['receiver'];Z=planes['out']['source']
        for key,c in modesets(a,b).items():
            emitted=K@c
            receive=M@emitted;bg=Z@c
            live=receive+bg
            vf=gauge(op['projection_by_receiver'],beta)@c
            vf0=gauge(op['projection_by_source'],beta)@c
            amplitude=max(norm(vf),norm(vf0),1.e-23)
            incoherent=qpow(receive)+qpow(bg)
            inner=np.vdot(bg,receive);interference=2.*abs(inner)
            sample=dict(**anchor,assumption=key,incident_modal_norm2=qpow(c),core_source_db=db(qpow(Ks@c)),core_receiver_db=db(qpow(emitted)),
               input_surface_db=db(qpow(gauge(op['start_flux'],beta)@c)),output_surface_db=db(qpow(gauge(op['end_flux'],beta)@c)),
               corrected_surface_by_source_db=db(qpow(vf0)),corrected_surface_by_receiver_db=db(qpow(vf)),closure_rel=norm(vf-vf0)/amplitude,
               monitor_scattered_db=db(qpow(receive)),monitor_blank_db=db(qpow(bg)),monitor_naive_sum_db=db(incoherent),
               monitor_coherent_db=db(qpow(live)),monitor_relative_phase_deg=np.angle(inner,deg=True),
               monitor_floor_phase_db=db(max(0.,incoherent-interference)),monitor_ceiling_phase_db=db(incoherent+interference),
               monitor_fund_db=db(abs(live[0])**2),monitor_X_db=db(abs(live[1])**2),monitor_Y_db=db(abs(live[2])**2),
               absolute_valid=False)
            records.append(sample)
            if key in ('projected','monitor'):
                contrasts.append(dict(**sample,**info,active_modeled_minus_raw_db=sample['monitor_coherent_db']-info['active_native_db'],
                  blank_modeled_minus_raw_db=sample['monitor_blank_db']-info['blank_native_db'],nominal_port_db=None,
                  status='PARTIALLY_VALIDATED'if info['native_background_pass'] and abs(sample['monitor_coherent_db']-info['active_native_db'])<=1.else'UNRESOLVED'))
                for name,v in [('active',live),('blank',bg),('scattered',receive),('core',emitted),('flux',vf)]:fields[key+'_'+name]=v
        for k,z in fields.items():profiles[pfix+'_'+k]=z
        print(anchor,info,flush=True)
def main():
    files=[Path(__file__),HERE/'board_base.py',HERE/'flux_fields.py',HERE/'flux_window.py',HERE/'angular_basis.py',
           HERE/'native_projection.py',HERE/'paired_control.py',MODE,SEM/'spectral.py',*(BASIS/f for f in BFILES)]
    data=table(MODE);full=Full(data);archive={};closure=[];checks=[];inputs=[];records=[];contrasts=[];items=[]
    history=[];ops={}
    for s in PAIRS:
        for t in CONFIG:
            d=JOB/f'flux{s}_{t}';status(d);z=jread(d/'checks.json')
            for n in ('checks.json','operators.npz','components.csv','task.json'):files.append(d/n)
            with np.load(d/'operators.npz',allow_pickle=False)as f:
                a={k:f[k]for k in f.files}
            ops[s,t]=a
            closure.append(z)
            for k in ('K_source','K_receiver','projection_by_source','projection_by_receiver','start_flux','end_flux','closure','beta','R'):
                archive[f'n{s}_{t}_{k}']=a[k]
        for t in ('C','M','F'):
            for key in ('K_source','K_receiver','projection_by_source','projection_by_receiver','start_flux','end_flux'):
                g,h=ops[s,t][key],ops[s,'U'][key]
                for k,l in enumerate(('fund','X','Y')):
                    a,b=g[:,k],h[:,k]
                    history.append(dict(source=s,receiver=PAIRS[s],tier=t,reference='U',component=key,in_mode=l,
                        value_db=db(qpow(a)),refined_db=db(qpow(b)),relative_operator_change=norm(a-b)/norm(b),change_db=db(qpow(a)/qpow(b)),absolute_valid=False))
    requests={(int(t.split('_')[0]),t.split('_')[1])for t in sys.argv[1:]}
    assert requests
    for s in PAIRS:
        for t in ('C','M','F','W','U','Mcompact'):
            types=[False]if t in ('C','M','F','W')else []
            if (s,t)in requests:types.append(True)
            if types:calc(s,t,types,full,ops[s,'U'],files,inputs,records,contrasts,archive,checks)
    np.savez_compressed('operators.npz',**archive)
    for n,v in [('closure',closure),('source_check',checks),('input_modes',inputs),('readout',records),('native_contrast',contrasts),
                  ('history_sensitivity',history)]:cwrite(n+'.csv',v)
    for n in ('operators.npz','closure.csv','source_check.csv','input_modes.csv','readout.csv','native_contrast.csv','history_sensitivity.csv'):
        items.append(dict(section='interguide'if n in ('operators.npz','closure.csv','history_sensitivity.csv')else 'real_structure',
            kind='finite_flux_'+n.split('.')[0],name=n,board='Z1778',units='um, complex amplitude, dB, fraction, deg',
            scope='312→324 and 530→666, common source-normal finite straight intervals',
            tier='scalar_reciprocity_with_native_readout',status='PARTIALLY_VALIDATED'if n in ('closure.csv','history_sensitivity.csv')else 'UNRESOLVED',
            notes='Flux identity is independently tested. Finite monitor is separate from end-face overlap. No complete transfer or calibration.'))
    jwrite('catalog_items.json',items);cwrite('sources.csv',manifest(files))
    out=dict(operators=len(ops),inputs=len(inputs),predictions=len(records),raw_branches=len(checks),
       worst_gram=max(r['maximum_gram_residual']for r in closure),worst_flux_error=max(r['relative_flux_error']for r in closure),
       maximum_refined_flux_error=max(r['relative_flux_error']for r in closure if r['tier']=='U'),
       refined_operator_max_delta_db=max(abs(r['change_db'])for r in history if r['tier']=='F'),
       worst_independent_file_projection_db=max(abs(r['difference_db'])for r in checks),
       worst_file_window_closure_db=max(abs(r['restored_power_error_db'])for r in checks),
       finite_model='Born scattered guided contribution K_r plus isolated source tail, monitored in actual rectangular basis with nominal tilt index 1.5',
       status='UNRESOLVED',endpoint=False,
       caution='Finite guided-mode sum excludes radiation from both incident and scattered fields. A detector overlap need not indicate transfer to a guided channel.')
    jwrite('checks.json',out);print(out)
if __name__=='__main__':main()
