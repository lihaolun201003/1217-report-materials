"""Check each P3 phasor pair using the independent per-port projection shared with 03.
A compact guide or a failed incident floor remains a diagnostic even if the raw ratio is finite.
"""
from p1h_yaw import *
sys.path.insert(0,str(B))
import projection as pp
from crossing_replay import fd_pair
from functools import lru_cache
def divide(v,p):
    return float(v/p)if v is not None and p is not None and p>1.e-20 else None
def difference(x,y):
    return x-y if None not in (x,y) else None
def dec(x):
    return 10.*math.log10(x)if x is not None and x>1.e-25 else None
def close(v,threshold):
    return v is not None and abs(v)<=threshold
def clear(x):
    if isinstance(x,np.ndarray):return clear(x.tolist())
    if isinstance(x,np.generic):return clear(x.item())
    if isinstance(x,float)and not math.isfinite(x):return None
    if isinstance(x,dict):return {k:clear(v)for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [clear(v)for v in x]
    return x
def verify_record(d,ident):
    j=jread(d/'task.json')
    assert j['state']=='COMPLETED' and j['rc']==0 and j['id']==ident and not j['missing']
    assert sha(d/'design.ind')==j['inputs']['design.ind']
    if ident.startswith(('p1h_y','p1h_c')):
        m=jread(d/'meta.json');assert j['inputs']['design.ind']==m['declared_ind_sha256']
        assert m['physical_key']==j['physical_input_key']
        files={n:h for n,h in j['inputs'].items() if re.fullmatch(r'mode_..\.m\d\d',n)}
        assert len(files)==36 and uid(files)==m['mode_files_sha256']
        assert all(sha(d/n)==v for n,v in files.items())
    for f in j['expects']:
        assert sha(d/f)==j['outputs'][f],(ident,f)
    return j
def row_meta(d,m,j,p,dt,late,middle,early):
    v=pp.evaluate(d,p,m,dt);x,y,t,s=pp.tangent(d,p['field'],p['phi'],m['half'],m['pol'])
    b=pp.cached(tuple(x),tuple(y))
    u=b.calculate(t)
    # Integrate also directly in the unrotated lab coordinates. This is an identity
    # check for handedness and field transforms, not an independent propagation.
    xr,yr,arr,_=pp.g.port(d,p['field'])
    if m['half']:
        pp.g.PARITY_Y=np.array([-1,1,-1,1,-1,1])*(1 if m['pol']==1 else -1)
        yr,arr,der=pp.g.signs(yr,arr)
    assert np.array_equal(xr,x)and np.array_equal(yr,y)
    ex,ey,ez,hx,hy,hz=arr
    a=math.radians(p['phi'])
    sx=.5*np.real(ey*hz.conj()-ez*hy.conj())
    sz=.5*np.real(ex*hy.conj()-ey*hx.conj())
    projected=math.sin(a)*sx+math.cos(a)*sz
    lab=pp.g.integrate(projected,x,y)
    assert abs(lab-u['net'])<=1.e-10*max(1,abs(lab))
    raw_signed=u['net']
    cidx=p['net']
    q=[r[cidx]for r in (late,middle,early)]
    rr=dict(id=j['id'],role='pair'if m['active']else'control',angle=m['angle'],grid_um=m['h'],
            case=m.get('registered_case',m.get('series','')),kind=m.get('kind','shared_witness'),
            theta_deg=m.get('yaw_deg',m.get('rot',0)),dt_um=dt,**p,**v,
            raw_bfund=u['negative_fund'],flux=q[0],flux_prev=q[1],flux_early=q[2],
            flux_span=float(np.ptp(q)),behind_source=late[m['rear_id']],
            signed_lab_integral=lab,rotation_identity_error=lab-raw_signed,
            plane_flux_relative_error=divide(raw_signed-q[0],abs(q[0])),
            quadrature_relative_error=divide(v['quad_dft']-raw_signed,abs(raw_signed)),
            observed_model_power= v['fwd']-v['bwd'],raw_model_power=u['positive']-u['negative'],
            through_axis_clear=p['clearance_um']>0,unqualified_absolute_power=True)
    return rr
def read(d,ident):
    j=verify_record(d,ident);m=jread(d/'meta.json')
    t,q=pp.twindows(d,m['ct']);dt=pp.timestep(d)
    records=[]
    for p in m['probes']:
        assert p['field'] is not None
        records.append(row_meta(d,m,j,p,dt,*q))
    assert len(records)==12
    inputs={r['ordinal']:r for r in records if r['port']=='P1'}
    for r in records:
        i=inputs[r['ordinal']]
        purity=divide(i['bfund'],i['bwd']);back=divide(abs(i['behind_source']),abs(i['flux']))
        good=bool(i['flux']<0 and i['bwd']>1.e-12 and purity is not None and purity>.98 and back is not None and back<.1)
        r.update(incident_guided=i['bwd'],incident_fund=i['bfund'],incident_flux=-i['flux'],
              input_fund_fraction=purity,behind_fraction=back,incident_pass=good,absolute_calibrated=False)
        for tag,field,pin in [('fund','fund','bfund'),('guided','fwd','bwd'),('fund_ls','fund_ls','bfund_ls'),('guided_ls','fwd_ls','bwd_ls'),
              ('fund_raw','raw_fund','raw_bfund'),('guided_raw','raw_forward','raw_backward')]:
            r[tag+'_ratio']=divide(r[field],i[pin])
        r['raw_flux_ratio']=divide(r['net_dft'],-i['net_dft'])
        for field in ('flux','flux_prev','flux_early'):r[field+'_ratio']=divide(r[field],-i[field])
    info=dict(task=ident,raw_monitor_sha=j['outputs']['out.tmn'],raw_design_sha=j['inputs']['design.ind'],
         fields=uid({n:h for n,h in j['outputs'].items() if n.startswith('out_m')and n.endswith('.dat')}),
         DFT_files=sum(n.startswith('out_m')and n.endswith('.dat')for n in j['outputs']),
         digest=sha(d/'task.json'),raw_dir=d.relative_to(ROOT).as_posix(),actual_dt_ct_um=dt,monitors=len(t),
         elapsed_s=j['elapsed'],source_check=[bool(i['incident_pass'])for i in inputs.values()])
    return m,clear(records),info
def pair(rows):
    by={(r['role'],r['port'],r['ordinal']):r for r in rows};out=[]
    for p in ['P1','P2','P3','P4']:
        for j in range(3):
            a,b=[by[k,p,j]for k in ROLES]
            assert a['distance_um']==b['distance_um'] and a['phi']==b['phi'] and a['xyz']==b['xyz']
            launch=a['incident_pass'] and b['incident_pass']
            geometry=a['through_axis_clear']and b['through_axis_clear']
            for scope in ('fund','guided'):
                old,new=[r[scope+'_ratio']for r in (a,b)]
                old_ls,new_ls=[r[scope+'_ls_ratio']for r in (a,b)]
                old_raw,new_raw=[r[scope+'_raw_ratio']for r in (a,b)]
                values=dict(case=a['case'],angle=a['angle'],grid_um=a['grid_um'],theta_deg=a['theta_deg'],kind=a['kind'],port=p,
                  ordinal=j,distance_um=a['distance_um'],scope=scope,launch_pass=launch,geometry_pass=geometry,clearance_um=a['clearance_um'],
                  control_id=a['id'],pair_id=b['id'],blank_output_ratio=old,active_output_ratio=new,blank_ratio_ls=old_ls,
                  active_ratio_ls=new_ls,blank_ratio_raw=old_raw,active_ratio_raw=new_raw,absolute_calibrated=False)
                if p=='P2':
                    inferred,alternate,no_yee,net,dft=[loss(b[k],a[k])for k in (scope+'_ratio',scope+'_ls_ratio',scope+'_raw_ratio','flux_ratio','raw_flux_ratio')]
                    flux_il=[loss(b[k+'_ratio'],a[k+'_ratio'])for k in ('flux','flux_prev','flux_early')]
                    change=span(flux_il)
                    err=difference(inferred,alternate);valid=launch and geometry and inferred is not None
                    stable=close(change,.005)and close(err,.005)
                    values.update(relative_IL_db=inferred,relative_ls_db=alternate,relative_uncorrected_db=no_yee,net_flux_IL_db=net,
                       dft_net_IL_db=dft,fit_difference_db=err,three_window_flux_IL_span_db=change,
                       local_status='UNRESOLVED' if not valid else 'PARTIALLY_VALIDATED' if stable else 'UNCONVERGED')
                else:
                    bg=[dec(v)for v in (old,old_ls)];signal=dec(new);alt=dec(new_ls)
                    floor=max(bg)if None not in bg else None
                    margins=[difference(v,floor)for v in (signal,alt)]
                    margin=min(margins) if None not in margins else None
                    fit=difference(signal,alt);detected=launch and geometry and margin is not None and margin>=10 and close(fit,1.)
                    values.update(raw_candidate_db=signal,raw_alt_candidate_db=alt,blank_envelope_db=floor,minimum_margin_db=margin,
                        fit_difference_db=fit,screened_relative_candidate_db=signal if detected else None,
                        local_status='PARTIALLY_VALIDATED' if detected else 'UNRESOLVED')
                out.append(values)
    for v in out:
        rows0=[q for q in out if q['port']==v['port']and q['scope']==v['scope']]
        key='relative_IL_db'if v['port']=='P2'else'screened_relative_candidate_db'
        change=span([q.get(key)for q in rows0])
        first=all(q['local_status']=='PARTIALLY_VALIDATED' for q in rows0)
        stage='UNRESOLVED' if any(q['local_status']=='UNRESOLVED' for q in rows0)else 'PARTIALLY_VALIDATED' if first and close(change,.005 if v['port']=='P2'else 1.) else 'UNCONVERGED'
        v.update(plane_span_db=change,all_planes_present=first,status=stage)
    return out
def process(tag):
    folder=Y/'read'/tag
    assert Path.cwd().resolve()==folder.resolve()
    trials=[];paths=[];all_obs=[];dets=[]
    for suffix in ['c','a']:
        d=Y/'runs'/(tag+suffix)
        m,values,info=read(d,'p1h_'+tag+suffix)
        trials.append(m);paths.append(d/'out.tmn');all_obs.extend(values);dets.append(info)
    assert trials[0]['registered_case']==trials[1]['registered_case']
    paired=pair(all_obs)
    scalar=fd_pair(*paths,[])
    output(folder/'port_values.csv',clear(all_obs));output(folder/'paired.csv',clear(paired));output(folder/'scalar.csv',clear(scalar))
    status=Counter(v['status']for v in paired if v['ordinal']==1)
    report=dict(tag=tag,utc=utc(),case=trials[0]['registered_case'],kind=trials[0]['kind'],raw=dets,statuses=status,
        max_rotation_error=max(abs(q['rotation_identity_error'])for q in all_obs),
        source_files={str(p):sha(p)for p in [Path(__file__),Path(pp.__file__),ROOT/'02_POWER_NORMALIZATION/poynting.py',
                 ROOT/'02_POWER_NORMALIZATION/yee.py',Path(pp.g.__file__),Path(pp.g.q.__file__)]},
        diagnostics='Tilted Yee correction is a model. Net flux and directed mode projection are different observables. A source floor or aperture overlap failure blocks acceptance. Only scalar histories are compared with the legacy readout.')
    save(folder/'analysis.json',clear(report));print(tag,status)
def witness():
    # Reanalyse a released distant-plane witness, including every complex file.
    previous=cread(B/'observations.csv');table=[]
    for suffix in ['off','on']:
        d=B/'jobs'/('bisect_45_180_P1_'+suffix);ident='port_'+d.name
        m,vals,q=read(d,ident)
        for r in vals:
            ref=next(v for v in previous if v['id']==ident and v['port']==r['port']and int(v['ordinal'])==r['ordinal'])
            errors={}
            for field in ['flux','net_dft','quad_dft','fwd','bwd','fund','bfund','fit_gram','orthogonality_remainder']:
                errors[field]=abs(float(ref[field])-r[field])
            assert max(errors.values())<1e-8
            table.append(dict(id=ident,port=r['port'],ordinal=r['ordinal'],center_um=r['distance_um'],
                  tilt=r['theta_deg'],signed_flux=r['flux'],incident_fund_fraction=r['input_fund_fraction'],
                  incident_pass=r['incident_pass'],max_abs_error=max(errors.values()),rotation_identity=r['rotation_identity_error'],
                  actual_monitor_sha=q['raw_monitor_sha'],fields_digest=q['fields'],declared_design=q['raw_design_sha']))
    output(Y/'bisect_witness.csv',table)
    print('independent witness planes',len(table),'max difference',max(r['max_abs_error']for r in table))
if __name__=='__main__':
    if '--witness'in sys.argv:witness()
    else:process(sys.argv[1])
