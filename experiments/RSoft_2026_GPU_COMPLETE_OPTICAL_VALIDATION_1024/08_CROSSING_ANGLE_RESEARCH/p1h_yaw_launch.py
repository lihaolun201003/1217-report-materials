"""Inspect finite-width source intersections and the incident Ey phase slope.
Uses the central Ey field on the inward-travelling P1 arm, read in the exported
P1 local u coordinate whose outward normal is the reverse of the driver.
"""
from p1h_arrival_check import *
from p1h_yaw_measure import pp
from math import sin,cos,asin,atan2,radians,degrees,pi
import sys
def estimate(h,dt,theta,driver=None,n=NEFF):
    lam=1.31
    a=radians(theta);b=radians(driver if driver is not None else theta)
    k=2*pi*n/lam;s=(n*h/dt*sin(pi*dt/lam))**2
    kx=k*sin(b);ax=s-sin(.5*h*kx)**2
    assert 0<ax<1
    kz=2*asin(math.sqrt(ax))/h
    walk=degrees(atan2(sin(kx*h),sin(kz*h)))
    slope=kz*sin(a)-kx*cos(a)
    # Positive-phase root inside the first Brillouin zone.
    def residual(x):return sin(.5*h*x*sin(a))**2+sin(.5*h*x*cos(a))**2-s
    lo,hi=0.,pi/h/max(cos(a),sin(a))
    assert residual(lo)<0<residual(hi)
    for _ in range(72):
        mid=(lo+hi)/2
        if residual(mid)>0:hi=mid
        else:lo=mid
    wave=.5*(lo+hi)
    assert abs(residual(wave))<1.e-12
    scheduled=degrees(asin(wave*sin(a)/k))
    walk2=degrees(atan2(sin(wave*h*sin(a)),sin(wave*h*cos(a))))
    return dict(kx_theory=kx,kz_theory=kz,P1_slope_theory=slope,
                phase_tilt_deg=degrees(atan2(kx,kz)),group_tilt_deg=walk,group_walkoff_deg=walk-theta,
                aligned_phase_beta=wave,phase_comp_launch_angle_deg=scheduled,
                phase_comp_group_walkoff_deg=walk2-theta,assumed_index=n)
def cut(meta,p,src):
    theta=radians(meta['yaw_deg']);phi=radians(float(p['phi']))
    x,_,z=p['xyz'];xs,zs=src
    dist=p['distance_um'];w=meta['aperture']
    dz=abs(sin(phi))*w
    behind=p['port']=='rear'
    low=z-zs-dz;high=z-zs+dz
    hit=low<=1.e-9 and high>=-1.e-9
    u=(z-zs)/sin(phi)if hit and abs(sin(phi))>1.e-12 else None
    xhit=(x+u*cos(phi))if u is not None else None
    norm=(xhit-xs)*cos(theta)if xhit is not None else None
    return dict(port=p['port'],ordinal=p['ordinal'],distance_um=dist,phi_deg=p['phi'],
        xc_um=x,zc_um=z,source_x_um=xs,source_z_um=zs,minimum_z_minus_source_um=low,maximum_z_minus_source_um=high,
        aperture_source_cut=hit,monitor_local_u_at_cut_um=u,lab_x_at_cut_um=xhit,source_local_x_at_cut_um=norm,
        intersects_source_core=(norm is not None and abs(norm)<=3.5+1.e-8),
        window_source_homogeneous_halfspace=((-high if behind else low)>1.e-8))
def static():
    limits=[];summary=[]
    target=Y/'compensation_inputs_4.csv'
    comp={r['baseline']:r['id']for r in rows(target)}if target.exists()else {}
    registered=load_jobs()
    for r in rows(Y/'roles_96.csv'):
        d=ROOT/r['cwd'];s=(d/'design.ind').read_text()
        assert sha(d/'design.ind')==r['declared_ind_sha256']
        m=jread(d/'meta.json')
        g=attrs(s.split('segment 1')[0])
        loc=attrs(s.split('launch_field 1')[-1].split('end launch_field')[0])
        theta=m['yaw_deg']
        assert all(g[k]==v for k,v in loc.items()if k.startswith('launch'))
        assert float(g.get('launch_angle',0))==theta and g['launch_type']=='LAUNCH_WGMODE'
        if theta:assert int(g['fdtd_launch_direction'])==3 and int(g['launch_tilt'])==1
        launch=(float(g.get('launch_position',0)),float(g['launch_position_z']))
        assert abs(launch[0]+m['source_radius']*sin(radians(theta)))<1.e-8
        assert abs(launch[1]+m['source_radius']*cos(radians(theta)))<1.e-8
        label=dict(id=r['id'],registered_case=r['registered_case'],role=r['role'],angle=r['angle'],h=r['h'],yaw_deg=theta)
        h=float(r['h']);nom=estimate(h,DTS[h],theta)
        assert abs(estimate(h,DTS[h],theta,nom['phase_comp_launch_angle_deg'])['P1_slope_theory'])<1.e-9
        nom.update(envelope_nclad=estimate(h,DTS[h],theta,n=1.5)['P1_slope_theory'],
                   envelope_ncore=estimate(h,DTS[h],theta,n=1.5065)['P1_slope_theory'])
        probes=list(m['probes'])+[dict(port='rear',ordinal=-1,xyz=m['behind_xyz'],distance_um=15.5,phi=180+theta)]
        ctr=0;crossed=[];by={}
        for p in probes:
            result=cut(m,p,launch)
            name=f"{result['port']}.{result['ordinal']}"
            by[name]=result
            if result['aperture_source_cut']:crossed.append(name)
            ctr+=int(result['intersects_source_core'])
            limits.append(dict(**label,**result))
        summary.append(dict(**label,**nom,source_x_um=launch[0],source_z_um=launch[1],dt_planned=DTS[h],
              source_plane_intersections=crossed,source_core_intersections=ctr,
              back_power_in_one_half_space=by['rear.-1']['window_source_homogeneous_halfspace'],
              p1_full_clear_count=sum(by[f'P1.{j}']['window_source_homogeneous_halfspace']for j in range(3)),
              compensated_input=comp.get(r['id']),compensated_input_submitted=comp.get(r['id']) in registered,
              scope='homogeneous Yee sensitivity only, no modal correction claimed'))
    assert len(limits)==96*13
    output(Y/'launch_cut_1248.csv',limits);output(Y/'launch_phase_model_96.csv',summary)
    return dict(roles=len(summary),windows=len(limits))
def gradient(x,y,ey,w):
    u=np.abs(x)<=w;v=np.abs(y)<=w
    f=ey[v][:,u]
    dx=np.diff(x)
    assert np.max(abs(dx-np.mean(dx)))<1.e-8
    lx=x[u]
    pair=np.sum(f[:,1:]*np.conj(f[:,:-1]))
    norm=np.sum(abs(f[:,1:])*abs(f[:,:-1]))
    assert abs(pair)>0 and norm>0
    wt=np.sum(abs(f)**2,axis=0)
    center=np.sum(lx*wt)/np.sum(wt)
    # Independent weighted phase regression, permitting a per-y intercept.
    ph=np.unwrap(np.angle(f),axis=1)
    ww=abs(f)**2
    xbar=np.sum(lx*ww,axis=1)/np.sum(ww,axis=1)
    yr=np.sum(ph*ww,axis=1)/np.sum(ww,axis=1)
    xr=lx[None,:]-xbar[:,None]
    fit=np.sum(ww*xr*(ph-yr[:,None]))/np.sum(ww*xr*xr)
    err=ph-yr[:,None]-fit*xr
    return dict(slope_pair_rad_um=float(np.angle(pair)/np.mean(dx)),slope_fit_rad_um=float(fit),
        slope_pair_coherence=float(abs(pair)/norm),fit_residual_rad_rms=float(np.sqrt(np.sum(ww*err**2)/np.sum(ww))),
        ey_power_center_um=float(center),halfwidth_um=w,used_x=int(np.sum(u)),used_y=int(np.sum(v)))
def readrole(r,d,obs,physical_angle=None):
    k=r['id'];m=jread(d/'meta.json')
    receipt=jread(d/'task.json')
    assert receipt['id']==k and receipt['state']=='COMPLETED'and receipt['rc']==0 and not receipt['missing']
    assert receipt['inputs']['design.ind']==sha(d/'design.ind')
    h=float(m['h']);dt=pp.timestep(d);theta=float(m['yaw_deg'])
    calc=estimate(h,dt,theta,physical_angle)
    findings=[]
    for p in m['probes']:
        if p['port']!='P1':continue
        q=obs.get((k,p['ordinal']),{})
        file=f"out_m{p['field']}_f1_ey.dat"
        assert sha(d/file)==receipt['outputs'][file]
        x,y,ey,_=pp.g.field(d/file)
        p0=gradient(x,y,ey,2.8)
        others=[gradient(x,y,ey,w)for w in [2.,2.4,3.,3.4]]
        cut0=cut(m,p,(-m['source_radius']*sin(radians(theta)),-m['source_radius']*cos(radians(theta))))
        findings.append(dict(id=k,role=m['role'],yaw_deg=theta,angle_deg=m['angle'],h=h,dt=dt,signal='Ey_P1',ordinal=p['ordinal'],distance_um=p['distance_um'],
           **p0,**calc,measured_minus_prediction=p0['slope_pair_rad_um']-calc['P1_slope_theory'],
           range_over_halfwidths=np.ptp([a['slope_pair_rad_um']for a in others+[p0]]),
           min_over_halfwidths=min(a['slope_pair_rad_um']for a in others+[p0]),max_over_halfwidths=max(a['slope_pair_rad_um']for a in others+[p0]),
           aperture_intersects_constant_z_source=cut0['aperture_source_cut'],cut_inside_core=cut0['intersects_source_core'],
           modal_purity=q.get('input_fund_fraction'),modal_input_gate=q.get('incident_pass'),phasor_path=(d/file).relative_to(ROOT).as_posix(),
           phasor_sha=receipt['outputs'][file],interpretation='residual transverse phase gradient, not a calibrated power estimate'))
    assert len(findings)==3
    return findings
def process(refresh=False):
    checkrows=[];issues=[];jobs=load_jobs()
    obs={(r['id'],int(r['ordinal'])):r for r in rows(A/'p1h_yaw_observed.csv')if r['port']=='P1'}
    code=sha(Path(__file__))
    for r in rows(Y/'roles_96.csv'):
        k=r['id']
        if jobs.get(k,[''])[0]!='COMPLETED':continue
        d=ROOT/r['cwd'];cache=Y/'slope_cache'/(k+'.json')
        try:
            key=[code,sha(d/'task.json'),uid([obs.get((k,j))for j in range(3)])]
            c=jread(cache)if cache.exists()and not refresh else {}
            if c.get('key')!=key:
                c=dict(key=key,records=readrole(r,d,obs));save(cache,c)
            checkrows.extend(c['records'])
        except Exception as e:
            issues.append(dict(id=k,reason=repr(e),detail=traceback.format_exc()))
    output(Y/'slope_issues.csv',issues,['id','reason','detail'])
    if checkrows:output(A/'p1h_yaw_incident_phase.csv',checkrows)
    stats=dict(P1_planes=len(checkrows),issues=len(issues))
    print('Ey phase checks',stats)
    if issues and refresh:raise ValueError(issues[:2])
    return stats
if __name__=='__main__':
    if '--static'in sys.argv:print(static())
    process('--verify'in sys.argv)

