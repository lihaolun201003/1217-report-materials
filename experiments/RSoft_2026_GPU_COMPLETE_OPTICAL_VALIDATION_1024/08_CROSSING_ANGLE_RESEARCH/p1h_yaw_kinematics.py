"""Independent P1 phase and envelope diagnostics for original and compensated launches.
The image-free comparisons use original complex Ey files, one job at a time.
"""
from p1h_yaw_launch import *
def infer(planes,folder,meta,phase):
    scans=[]
    for rec in sorted(planes,key=lambda r:r['ordinal']):
        x,y,f,_=pp.g.field(ROOT/rec['phasor_path'])
        ix=abs(x)<=2.8;iy=abs(y)<=2.8
        scans.append((rec,x[ix],y[iy],f[iy][:,ix]))
    reps=[]
    for (r,x,y,u),(q,xx,yy,v)in zip(scans,scans[1:]):
        assert np.array_equal(x,xx)and np.array_equal(y,yy)
        theta=radians(float(meta['yaw_deg']));h=float(meta['h'])
        op=float(q['distance_um'])-float(r['distance_um']);assert op>0
        predicted=r['kx_theory']*sin(theta)+r['kz_theory']*cos(theta)
        z=np.vdot(v,u);principal=float(np.angle(z));axis=op*predicted
        ref=(axis-principal)/(2*pi);n=int(round(ref));beta=(principal+2*pi*n)/op
        assert abs(beta-predicted)<=pi/op+1.e-8
        transverse=.5*(r['slope_pair_rad_um']+q['slope_pair_rad_um'])
        kx=beta*sin(theta)-transverse*cos(theta)
        kz=beta*cos(theta)+transverse*sin(theta)
        k_phase=degrees(atan2(kx,kz));k_group=degrees(atan2(sin(kx*h),sin(kz*h)))
        dc=float(r['ey_power_center_um'])-float(q['ey_power_center_um'])
        drift=degrees(atan2(-dc,op))
        coherence=float(abs(z)/np.sqrt(np.vdot(u,u).real*np.vdot(v,v).real))
        reps.append(dict(id=r['id'],role=r['role'],grid=h,angle_deg=meta['angle'],target_deg=meta['yaw_deg'],driver_deg=phase,
             r_near_center_um=r['distance_um'],r_far_center_um=q['distance_um'],delta_s_um=op,
             principal_delta_rad=principal,predicted_delta_rad=axis,principal_error_rad=float(np.angle(np.exp(1j*(principal-axis)))),
             phase_lift_cycles=n,lift_relative_to_model=True,nearest_alias_distance_rad_um=2*pi/op,
             estimated_beta_rad_um=beta,model_beta_rad_um=predicted,beta_error_rad_um=beta-predicted,transverse_slope_rad_um=transverse,
             kx_observed_rad_um=kx,kz_observed_rad_um=kz,kx_model_rad_um=r['kx_theory'],kz_model_rad_um=r['kz_theory'],
             phase_angle_interpreted_deg=k_phase,phase_angle_model_deg=r['phase_tilt_deg'],group_angle_interpreted_deg=k_group,
             group_angle_model_deg=r['group_tilt_deg'],envelope_drift_local_u_um=dc,centroid_slope_angle_deg=drift,
             complex_pair_coherence=coherence,source_intersection=bool(r['aperture_intersects_constant_z_source']or q['aperture_intersects_constant_z_source']),
             note='Finite core Ey moment only. Lifted axial wave number assumes the nearest branch of the homogeneous dispersion relation.'))
    return reps
def extra_observations(specs):
    ob={}
    for op in set(r['id'][4:-1]for r in specs):
        file=Y/'read'/op/'port_values.csv'
        if not file.exists():continue
        for r in rows(file):
            if r['port']=='P1':ob[(r['id'],int(r['ordinal']))]=r
    return ob
def num(v):
    return float(v)if v is not None and v!=''else None
def comparison(raw,corr,specs):
    before={(r['id'],int(r['ordinal'])):r for r in raw}
    corrected={r['id']:r for r in specs}
    diffs=[]
    for r in corr:
        k=r['id'];plan=corrected[k];old=plan['baseline']
        s=before[(old,r['ordinal'])]
        g0=float(s['slope_pair_rad_um']);g1=r['slope_pair_rad_um'];p0=num(s['modal_purity']);p1=num(r['modal_purity'])
        diffs.append(dict(id=k,control=old,role=r['role'],ordinal=r['ordinal'],yaw_deg=r['yaw_deg'],driver_deg=plan['phase_driver_after_deg'],
              physical_source_and_monitor_unchanged=plan['identical_except_target'],h=r['h'],
              before_gradient=g0,after_gradient=g1,reduction_abs_gradient=abs(g0)-abs(g1),reduction_fraction=1-abs(g1/g0)if abs(g0)>1.e-8 else None,
              before_purity=p0,after_purity=p1,purity_gain=p1-p0 if p0 is not None and p1 is not None else None,
              before_gate=s['modal_input_gate'],after_gate=r['modal_input_gate'],
              source_intersection=r['aperture_intersects_constant_z_source'],inside_source_core=r['cut_inside_core'],
              before_moment_um=s['ey_power_center_um'],after_moment_um=r['ey_power_center_um'],
              group_tilt_before_deg=s['group_tilt_deg'],group_tilt_after_deg=r['group_tilt_deg'],
              before_phase_model=s['P1_slope_theory'],after_phase_model=r['P1_slope_theory'],approved_for_loss_or_XT=False,
              raw_before=s['phasor_sha'],raw_after=r['phasor_sha']))
    return diffs
def tri559(jobs):
    records=[];base=B/'triangle/wave_559_180.csv'
    if not base.exists():return records
    for spec in rows(base):
        k=spec['id']
        if k not in jobs:continue
        state,js=jobs[k]
        d=ROOT/js['cwd'];m=jread(d/'meta.json')
        if str(m['route'])!='559':continue
        s=(d/'design.ind').read_text()
        assert sha(d/'design.ind')==spec['hash']
        a=attrs(s.split('segment 1')[0]);angle=float(a['launch_angle']);h=float(m['h'])
        dt=pp.timestep(d)if state=='COMPLETED'else DTS[h]
        theo=estimate(h,dt,angle)
        for p in m['probes']:
            if p['port']!='559_in':continue
            local=p['phi']-180;lo=radians(local)
            predicted=theo['kz_theory']*sin(lo)-theo['kx_theory']*cos(lo)
            r=dict(id=k,state=state,source_type=a['launch_type'],mode_file=a.get('launch_file'),h=h,dt=dt,source_angle=angle,
              ordinal=p['ordinal'],source_z_um=float(a['launch_position_z']),p1_z_um=p['xyz'][2],min_z_clearance_um=p['xyz'][2]-float(a['launch_position_z'])-m['aperture']*abs(sin(lo)),
              local_arm_angle_deg=local,phase_local_reference_rad_um=predicted,**theo,diagnostic='short tangent model, not a prediction of curved guide modal purity')
            if state=='COMPLETED':
                q=jread(d/'task.json');name=f"out_m{p['field']}_f1_ey.dat"
                assert q['id']==k and q['inputs']['design.ind']==spec['hash']and q['outputs'][name]==sha(d/name)
                x,y,ey,_=pp.g.field(d/name);r.update(gradient(x,y,ey,2.8),raw_sha=q['outputs'][name])
            records.append(r)
    if records:output(Y/'triangle_559_tangent.csv',records)
    return records
def process(refresh=False):
    jobs=load_jobs();all_raw=cread(A/'p1h_yaw_incident_phase.csv')
    compensation=cread(Y/'compensation_inputs_4.csv');by=defaultdict(list)
    measurements=extra_observations(compensation)
    def convert(r):
        q=dict(r)
        for k in ['ordinal']:q[k]=int(r[k])
        for k in ['kx_theory','kz_theory','slope_pair_rad_um','distance_um','ey_power_center_um']:q[k]=float(r[k])
        q['aperture_intersects_constant_z_source']=asbool(q['aperture_intersects_constant_z_source'])
        return q
    for r in all_raw:by[r['id']].append(convert(r))
    corr=[];phasecorr={};issues=[]
    for r in compensation:
        k=r['id']
        if jobs.get(k,[''])[0]!='COMPLETED':continue
        try:
            d=ROOT/r['cwd'];theta=float(r['phase_driver_after_deg'])
            phasecorr[k]=theta
            data=readrole(r,d,measurements,theta);corr.extend(data);by[k]=data
        except Exception as e:issues.append(dict(case=k,reason=repr(e),detail=traceback.format_exc()))
    reports=[]
    for k,data in by.items():
        try:
            d=ROOT/jobs[k][1]['cwd'];m=jread(d/'meta.json');cache=Y/'slope_cache'/(k+'_axis.json')
            key=[sha(Path(__file__)),uid(data)]
            obj=jread(cache)if cache.is_file()and not refresh else {}
            if obj.get('key')!=key:
                obj=dict(key=key,rows=infer(data,d,m,phasecorr.get(k,m['yaw_deg'])));save(cache,obj)
            reports.extend(obj['rows'])
        except Exception as e:issues.append(dict(case=k,reason=repr(e),detail=traceback.format_exc()))
    if reports:output(A/'p1h_yaw_incident_wavevector.csv',reports)
    if corr:output(Y/'phase_compensated_readback.csv',corr)
    if corr:output(A/'p1h_phase_compensation.csv',comparison(all_raw,corr,compensation))
    try:tri=tri559(jobs)
    except Exception as e:
        tri=[];issues.append(dict(case='triangle559',reason=repr(e),detail=traceback.format_exc()))
    output(Y/'axis_checks_issues.csv',issues,['case','reason','detail'])
    print('axial checks',len(reports),'P1 compensated',len(corr),'triangle native',sum('raw_sha'in z for z in tri),'issues',len(issues))
    if issues and refresh:raise ValueError(issues[:2])
if __name__=='__main__':process('--verify'in sys.argv)

