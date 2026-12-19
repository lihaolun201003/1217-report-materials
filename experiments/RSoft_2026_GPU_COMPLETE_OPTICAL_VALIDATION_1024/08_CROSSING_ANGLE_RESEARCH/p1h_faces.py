"""Static GL launch, aperture and axial pair audit at the actual .ind positions."""
from p1h_waveform import *
from math import sin,cos,radians,hypot
def geometry(t,body):
    g=attrs(body.split('segment 1')[0])
    launch=attrs(body.split('launch_field 1')[-1].split('end launch_field')[0])
    main=attrs(body.split('segment 1')[1].split('end segment')[0])
    assert launch['launch_pathway']=='1'
    for k in ['begin.x','end.x','begin.y','end.y']:assert float(main[k])==0
    result=dict(launch_local=launch['launch_type'],launch_file=launch.get('launch_file',''),pathway=1,
                axial_core_begin_um=float(main['begin.z']),axial_core_end_um=float(main['end.z']))
    if t['engine']=='beamprop':
        assert launch['launch_type']=='LAUNCH_FILE'
        file=ROOT/t['deck']
        result.update(launch_sha=sha(file.parent/launch['launch_file']),nominal_source_um=float(main['begin.z']),
                     nominal_end_um=float(main['end.z']),launch_check='BeamPROP local FILE on pathway 1. No time-domain monitors.',
                     operation='positive_z_scalar_forward',point_of_use='BPM stationary simulation only')
        return result,[],[]
    assert all(g[k]==launch[k]for k in ['launch_position_z','launch_type','launch_pathway'])
    assert g['launch_type']=='LAUNCH_WGMODE'
    src=float(g['launch_position_z']);theta=radians(float(t['angle']))
    z0,z1=float(g['domain_min']),float(g['domain_max'])
    xm,xp=float(g['boundary_min']),float(g['boundary_max'])
    assert z0<src<0<z1
    result.update(launch_check='GL launch_type, launch_pathway, launch_position_z agree. No FILE excitation.',
       nominal_source_um=src,domain_min_um=z0,domain_max_um=z1,source_from_domain_edge_um=src-z0,
       z_PML_external_um=float(g['fdtd_pml_width_z']),source_center_other_core_clearance_um=abs(src)*sin(theta)-3.5,
       point_of_use='GL input declarations only. Native waveform confirmation independent.')
    groups={};names=monitor_names(body);needed=set()
    for n,q in names:
        phi=radians(float(q.get('phi',0)))
        x,z,w=map(float,[q['begin.x'],q['begin.z'],q['begin.width']])
        mask=int(q['monitoroutputmask'])
        assert mask in (128,1024)and float(q.get('theta',0))==0 and float(q['begin.y'])==0
        file=q.get('monitor_file','')
        if file:needed.add(file)
        label='net'if mask==128 else file or 'default'
        key=x,z,phi,w
        k=groups.setdefault(key,{})
        assert label not in k
        k[label]=n
    missing=sorted(file for file in needed if not (ROOT/t['deck']).with_name(file).is_file())
    assert not (t['registered']and missing),(t,missing)
    result.update(needed_mode_files=sorted(needed),unstaged_mode_files=missing)
    ports=[];axial={};ymin,ymax=float(g['boundary_min_y']),float(g['boundary_max_y'])
    for (x,z,phi,w),ids in groups.items():
        is_straight=abs(x)<1.e-8
        dep=(0 if is_straight else theta)
        other=theta if is_straight else 0
        onaxis=abs(x*cos(dep)-z*sin(dep))
        align=abs(sin(phi-dep))
        if is_straight:
            assert align<1.e-7 and onaxis<1.e-7,(t,x,z,phi,onaxis,align)
        a=x*cos(other)-z*sin(other)
        excursion=w/2*abs(cos(phi-other))
        gap=abs(a)-excursion-3.5
        dx,dz=abs(cos(phi))*w/2,abs(sin(phi))*w/2
        boundary=min(x-dx-xm,xp-x-dx,z-dz-z0,z1-z-dz)
        touches=bool(z-dz-1.e-9<=src<=z+dz+1.e-9)
        xcut=x+(z-src)*cos(phi)/sin(phi) if touches and abs(sin(phi))>1.e-10 else None
        face=('axial_'if is_straight else 'branch_')+('pos'if z>0 or(z==0 and x>0)else 'neg')
        direction=1 if cos(phi-dep)>0 else -1
        ports.append(dict(face=face,x=x,z=z,phi_deg=math.degrees(phi),normal_sign=direction,width=w,
                          y_domain_min=ymin,y_domain_max=ymax,transverse_axis_error_um=onaxis,direction_sine_error=align,
                          inactive_reference=(t['role']=='control'),other_ideal_core_line_distance_um=abs(a),
                          signed_aperture_other_core_gap_um=gap,free_of_other_core=gap>1.e-8,
                          distance_to_domain_xz_edge_um=boundary,entire_window_inside_xz=boundary>=-1.e-9,
                          touches_source_plane=touches,x_at_source_plane_um=xcut,
                          source_core_intersection=(xcut is not None and abs(xcut)<=3.5),
                          z_minus_source_um=z-src,source_plane_along_z_clearance_um=z-dz-src,
                          n_channels=len(ids),cIndex_by_quantity=ids))
        if is_straight:
            assert (z,direction)not in axial and w==16
            axial[(z,direction)]=ids
    zneg=sorted([z for z,d in axial if d==1 and z<0],reverse=True)
    zpos=sorted([z for z,d in axial if d==1 and z>0])
    assert src<min(zneg)<0<min(zpos)
    result.update(P1_z_um=zneg,P2_z_um=zpos,P1_source_spacing_um=sorted(z-src for z in zneg),
       nominal_end_um=max(zpos),max_axial_source_to_output_um=max(zpos)-src,unique_faces=len(ports),monitor_count=len(names),
       min_pair_planar_clearance_um=min(p['signed_aperture_other_core_gap_um']for p in ports),
       min_domain_xz_clearance_um=min(p['distance_to_domain_xz_edge_um']for p in ports),
       source_core_intersections=sum(p['source_core_intersection']for p in ports),
       min_face_z_rel_source_um=min(p['source_plane_along_z_clearance_um']for p in ports),
       largest_center_error_um=max(p['transverse_axis_error_um']for p in ports),
       largest_sine_error=max(p['direction_sine_error']for p in ports))
    bindings=[]
    for j,zp in enumerate(zpos):
        zm=min(zneg,key=lambda x:abs(x+zp))
        if t['family']!='H':assert abs(zm+zp)<1.e-7
        a,b=axial[(zm,1)],axial[(zp,1)];back=axial.get((zm,-1),{})
        for signal in ('net','default','mode_ey.m00'):
            if signal not in a or signal not in b:continue
            bindings.append(dict(ordinal=j,P1_z_um=zm,P2_z_um=zp,dz_input=zm-src,dz_outputs=zp-src,
                 signal=signal,cindex_p1=a[signal],cindex_p2=b[signal],cindex_p1_return=back.get(signal),
                 gap_um=min(abs(zm),zp)*sin(theta)-.5*w*abs(cos(theta))-3.5))
    assert len([p for p in bindings if p['signal']=='net'])==len(zpos)
    return result,ports,bindings
def subjects():
    timing={(r['family'],r['case_id'],r['role']):r for r in rows(A/'p1h_arrival_H_P1.csv')}
    natives={r['id']:r for r in rows(GL/'p1h_all_native.csv')}
    for r in rows(GL/'p1h_all_input_references.csv'):
        z=timing.get((r['family'],r['case_id'],r['role']),{})
        k=r['task']
        yield dict(family=r['family'],case_id=r['case_id'],role=r['role'],task=k,engine=r['engine'],
                   angle=r['angle_deg'],h=r['grid_um'],deck=r['current_design'],deck_sha=natives[k]['design_2026_sha256'],registered=True,
                   ct=z.get('ct'),dt=z.get('dt'),group_index=z.get('group_index'),
                   timing=z.get('timing_stage','stationary_no_ct'))
    for r in rows(A/'p1h_arrival_P4_156.csv'):
        yield dict(family='P4',case_id=r['case_id'],role=r['role'],task=r['task'],engine='fullwave',
                   angle=r['angle'],h=r['h'],deck=r['ind_path'],deck_sha=r['ind_sha'],registered=(r['actual_reserved']=='True'),
                   ct=r['ct'],dt=r['dt'],group_index=r['group_index'],timing=r['decision'])
    ext=cread(TIME/'extended_roles.csv')
    for r in ext:
        if r['role']=='control':continue
        for role,e in [('control',next(p for p in ext if p['role']=='control')),('pair',r)]:
            yield dict(family='H',case_id=r['case_id']+'_340',role=role,task=e['id'],engine='fullwave',
                angle=r['angle_deg'],h=r['h'],deck=e['cwd']+'/design.ind',deck_sha=e['new_sha'],registered=True,
                ct=e['new_ct_um'],dt=r['dt'],group_index=ng(float(r['h']),float(r['dt']),NEFF),timing='extended_H_340')
def build():
    entries=[];ports=[];links=[];seen=set()
    for t in subjects():
        file=ROOT/t['deck']
        assert sha(file)==t['deck_sha'],t
        assert (t['family'],t['case_id'],t['role'])not in seen
        seen.add((t['family'],t['case_id'],t['role']))
        data,prop,bind=geometry(t,file.read_text())
        entries.append(dict(**t,**data))
        key={k:t[k]for k in ('family','case_id','angle','h','role','task')}
        ports.extend(dict(**key,**p)for p in prop);links.extend(dict(**key,**p)for p in bind)
    output(A/'p1h_steady_plan.csv',entries)
    output(TIME/'steady_physical_faces.csv',ports)
    output(TIME/'steady_through_map.csv',links)
    return dict(roles=len(entries),faces=len(ports),axial_bindings=len(links))
if __name__=='__main__':print(build())

