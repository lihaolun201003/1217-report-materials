"""Raw scalar verification of the 03 constant-ramp extensions and small-angle site inputs.
Reads declared .ind geometry and signed monitor histories. No .tmn truncation of DFT fields.
"""
from p1h_ramp import *
OUT=TIME/'finish'
LOCK=B/'transient/finish_lock.csv'
MESH=B/'transient/mesh_lock.csv'
def strip_mesh(x):
    return re.sub(rb'(?m)^[ \t]*(?:grid_size|grid_size_y|step_size)[ \t]*=.*?\r?\n',b'',x)
def checks(r,jobs):
    k=r['id'];ref=r['ref']
    d0,d1=[ROOT/jobs[j][1]['cwd']for j in [ref,k]]
    prior,next_=(d0/'design.ind').read_bytes(),(d1/'design.ind').read_bytes()
    old,new=sha(prior),sha(next_)
    dat=[r.get('old_sha',r.get('ref_sha')),r.get('new_sha',r.get('sha'))]
    assert dat==[old,new],(k,dat,old,new)
    strip=lambda x:re.sub(rb'(?m)^[ \t]*fdtd_(?:stop|ramp)_time[ \t]*=.*?\r?\n',b'',x)
    mesh='match_all_except_spatial_step'in r
    if mesh:assert strip_mesh(prior)==strip_mesh(next_),(k,ref)
    else:assert strip(prior)==strip(next_),(k,ref)
    modes={f.name:sha(f)for f in d1.glob('*.m??')}
    assert len(modes)>=6 and all(sha(d0/f)==h for f,h in modes.items())
    body=next_.decode('ascii');g=attrs(body.split('segment 1')[0])
    launch=attrs(body.split('launch_field 1')[-1].split('end launch_field')[0])
    assert all(g[x]==v for x,v in launch.items() if x.startswith('launch_'))
    assert g['launch_type']=='LAUNCH_FILE'and g['launch_file']in modes and float(g.get('launch_angle',0))==0
    src=float(g['launch_position_z']);ct=float(g['fdtd_stop_time']);ramp=float(g['fdtd_ramp_time'])
    assert ct==float(r.get('new_ct',r.get('ct')))and ramp==float(r['ramp_ct'])
    assert g['fdtd_stop_time_auto']=='0'
    monitors=monitor_names(body);planes=defaultdict(list)
    h=float(r['h']);theta=math.radians(float(r['angle']))
    assert all(float(g[t])==h for t in ('grid_size','grid_size_y','step_size'))
    for c,a in monitors:
        if int(a['monitoroutputmask'])!=128 or abs(float(a['begin.x']))>1.e-7:continue
        z=float(a['begin.z']);phi=float(a['phi']);w=float(a['begin.width'])
        if z<src:continue
        assert (z<0 and phi==180)or(z>0 and phi==0)
        key=round(abs(z),8)
        gap=abs(z)*math.sin(theta)-w*.5*abs(math.cos(theta))-3.5
        planes[key].append((c,z,gap))
    assert len(planes)==3
    aa=sorted(planes)
    payload=[]
    for j,x in enumerate(aa):
        (a,zm,gap),(b,zp,_)=sorted(planes[x],key=lambda x:x[1])
        assert abs(zm+zp)<1.e-8
        payload.append(dict(ordinal=j,c1=a,c2=b,z1=zm,z2=zp,gap=gap,source_z=src,source_to_input=zm-src,through_distance=zp-zm))
    return dict(id=k,ref=ref,tag=r.get('tag',r.get('time_tag')),angle=r['angle'],h=h,
          role='pair'if k.endswith('_on')else 'control',ct=ct,ramp=ramp,source_z=src,wave_file=g['launch_file'],
          modes=len(modes),modes_uid=uid(modes),incident_ey_sha=modes[g['launch_file']],original_unchanged_except_stop_ramp=not mesh,
          controlled_intervention='spatial_step_only'if mesh else 'stop_or_ramp_time_only',same_geometry_with_fixed_timing=sha(strip_mesh(next_)),
          active_ind_sha=new,legacy_ind_sha=old,physical_geometry_and_receivers_sha=sha(strip(next_)),
          ordinal_map=payload,smallest_core_gap=min(t['gap']for t in payload),p1_min_from_source=min(t['source_to_input']for t in payload))
def preflight():
    jobs=load_jobs();lock=cread(LOCK)
    smooth=cread(B/'transient/ramp_lock.csv')
    extra=[r for r in smooth if r['id'].startswith('port_smooth_')]
    mesh=cread(MESH)if MESH.is_file()else []
    targets=[checks(r,jobs)for r in lock+extra+mesh]
    assert len(lock)==24 and sum(r['tag']=='siteCW'for r in targets)==16
    assert len({r['id']for r in targets})==len(targets)
    output(OUT/'preflight.csv',targets)
    obj=dict(finish_sha=sha(LOCK),ramp_sha=sha(B/'transient/ramp_lock.csv'),mesh_sha=sha(MESH)if mesh else None,targets=targets)
    save(OUT/'preflight.json',obj)
    return obj
def readrole(r,d):
    k=r['id'];time,get,doc,masks=scalar(d,k,r['active_ind_sha'])
    assert abs(time[-1]-r['ct'])<1.
    file=r['wave_file']
    assert sha(d/file)==r['incident_ey_sha']
    details=[];sample={}
    for bind in r['ordinal_map']:
        a,b=bind['c1'],bind['c2'];j=bind['ordinal']
        assert masks[a]==masks[b]==128
        source,through=-get(a),get(b)
        obs,loss=report(time,source,through)
        levels=[]
        for port,v in [('P1',source),('P2',through)]:
            stamp=dict(r,ordinal=j,raw_sha=doc['outputs']['out.tmn'],
                     tail_96period_db_span=obs['tail_96period_db_span'])
            fit0,_=fit(stamp,port,time,v)
            levels.append(fit0)
        first,last=levels
        details.append(dict(id=k,tag=r['tag'],angle=r['angle'],h=r['h'],role=r['role'],ct=r['ct'],ramp=r['ramp'],
             **bind,**obs,P1_t50_own_ct=first['t50_own_ct'],P1_t90_own_ct=first['t90_own_ct'],
             P2_t50_own_ct=last['t50_own_ct'],P2_t90_own_ct=last['t90_own_ct'],
             P2_t99_own_ct=last['t99_own_ct'],estimated_P2_full_window_ct=last['plateau_first_window_estimate'],
             estimated_margin_after_full96=time[-1]-last['nominal_end_plus_96_periods'],
             support_RMS_ct=last['sine4_2tau_rms_ct'],role_check=through_screen(obs,r['role']=='pair'),
             raw_sha=doc['outputs']['out.tmn'],ind_sha=doc['inputs']['design.ind'],input_file_sha=r['incident_ey_sha']))
        sample[j]=(time,source,through,loss)
    return details,sample
def pair(r0,r1,P,Q):
    positions=lambda v:[{k:u for k,u in t.items()if k not in ('c1','c2')}for t in v['ordinal_map']]
    assert positions(r0)==positions(r1)and r0['modes_uid']==r1['modes_uid']
    derived=[]
    for bind in r0['ordinal_map']:
        j=bind['ordinal']
        (t,s0,y0,l0),(u,s1,y1,l1)=P[j],Q[j]
        assert np.array_equal(t,u)
        tag=subtract(t,l0,l1)
        raw=decibels(y0,y1);src=decibels(s0,s1)
        keep=t>=t[-1]-96*PER
        err=np.nanmax(abs((l0-l1-raw+src)[keep]))
        assert err<1.e-8
        derived.append(dict(pair=r1['id'],control=r0['id'],angle=r0['angle'],h=r0['h'],ct=r0['ct'],ramp=r0['ramp'],tag=r0['tag'],
            **bind,active_c1=r1['ordinal_map'][j]['c1'],active_c2=r1['ordinal_map'][j]['c2'],
            **tag,tail_ratio_96_min_db=float(np.nanmin((l0-l1)[keep])),tail_ratio_96_max_db=float(np.nanmax((l0-l1)[keep])),
            raw_output_IL_db=float(raw[-1]),input_variation_db=float(src[-1]),raw_output_96_db_span=span(t,raw,96),
            input_96_db_span=span(t,src,96),same_definition_error_db=err,
            note='Signed net P2/P1, relative blank minus active. Raw P2 and P1-only terms also reported. No mode sorting.'))
    return derived
def calculate(g,runs,jobs,refresh):
    complete={r['role']:r for r in runs if jobs[r['id']][0]=='COMPLETED'}
    files={role:ROOT/jobs[r['id']][1]['cwd']for role,r in complete.items()}
    if not complete:return dict(roles=[],pairs=[])
    cache=OUT/'cache'/(g+'.json')
    key=[sha(Path(__file__)),sha(A/'p1h_ramp.py'),sha(A/'p1h_waveform.py'),uid(runs),
             *[sha(d/'task.json')for d in files.values()]]
    if not refresh and cache.exists():
        previous=jread(cache)
        if previous['key']==key:return previous
    signals={};proof=[]
    for role,v in complete.items():
        detail,sample=readrole(v,files[role]);proof.extend(detail);signals[role]=sample
    pairs=[]
    if len(signals)==2:pairs=pair(complete['control'],complete['pair'],signals['control'],signals['pair'])
    result=dict(key=key,roles=proof,pairs=pairs)
    save(cache,result);return result
def summarize(samples,matched):
    assert len(samples)==6 and len(matched)==3
    control=matched[0]['control'];active=matched[0]['pair']
    il=[r['tail_il_db']for r in matched]
    dL=float(np.ptp(il));okraw=all(r['role_check']=='Pass_axial_signal_only'for r in samples)
    dt=max(r['tail_il_96period_db_span']for r in matched)
    margin=min(r['estimated_margin_after_full96']for r in samples)
    return dict(tag=matched[0]['tag'],pair=active,control=control,angle=matched[0]['angle'],h=matched[0]['h'],ct=matched[0]['ct'],
        IL_near_db=il[0],IL_mid_db=il[1],IL_far_db=il[2],range_over_planes_db=dL,
        max_pair_span96_db=dt,max_role_span96_db=max(r['tail_96period_db_span']for r in samples),
        max_absolute_blank_db=max(abs(r['tail_net_db'])for r in samples if r['role']=='control'),
        minimum_margin_post96_ct=margin,all_raw_pass=okraw,all_differential_pass=dt<=.005,
        paired_stable_but_role_check_failed=not okraw and dt<=.005,
        paired_stable_but_role_unsteady=dt<=.005 and any(r['tail_96period_db_span']>.005 for r in samples),
        pass_axial_only=okraw and dt<=.005 and dL<=.005 and margin>=0,
        relative_axis_time_only=True)
def compare_03(proof):
    registered={(r['id'],int(r['ordinal'])):r for r in rows(B/'transient/arrival.csv')}
    joined=[]
    for p in proof:
        m=registered.get((p['id'],p['ordinal']))
        if not m:continue
        errors={}
        for t in ['t50_input','t50_output','t90_input','t90_output','tail_net_db','tail_32period_db_span','tail_96period_db_span']:
            assert (p[t]is None)==(m[t]==''),(p['id'],t)
            if p[t]is not None:errors[t+'_error']=abs(float(m[t])-p[t])
        assert m['native_sha']==p['raw_sha']
        assert max(errors.values())<1.e-7,(p['id'],errors)
        joined.append(dict(id=p['id'],ordinal=p['ordinal'],raw_sha=p['raw_sha'],max_error=max(errors.values()),**errors))
    return joined
def compare_grid(targets,paired):
    batch=defaultdict(list);group_by={r['id']:r for r in targets}
    for r in targets:
        if r['role']!='pair':continue
        group=(r['same_geometry_with_fixed_timing'],r['modes_uid'])
        batch[group].append(r)
    data={(r['pair'],r['ordinal']):r for r in paired};result=[]
    for stamp,members in batch.items():
        rows0=sorted(members,key=lambda r:r['h'],reverse=True)
        for a,b in zip(rows0,rows0[1:]):
            assert a['angle']==b['angle']and a['ct']==b['ct']and a['h']>b['h']
            blank=[group_by[x['id'].rsplit('_',1)[0]+'_off']for x in [a,b]]
            assert blank[0]['same_geometry_with_fixed_timing']==blank[1]['same_geometry_with_fixed_timing']
            for j in range(3):
                u,v=[data.get((x['id'],j))for x in [a,b]]
                observed=u is not None and v is not None
                delta=v['tail_il_db']-u['tail_il_db']if observed else None
                result.append(dict(coarse=a['id'],finer=b['id'],tag=a['tag'],angle=a['angle'],ct=a['ct'],h0=a['h'],h1=b['h'],ordinal=j,
                    common_ind_except_mesh=stamp[0],common_modes=stamp[1],delta_paired_il_db=delta,observed=observed,
                    within_0p005_dB=abs(delta)<=.005 if observed else None,domain='one adjacent mesh difference only'))
    if result:output(OUT/'three_plane_adjacent_grids.csv',result)
    return result
def process(refresh=False):
    path=OUT/'preflight.json'
    doc=jread(path)if path.exists()and not refresh else {}
    if doc.get('finish_sha')!=sha(LOCK)or doc.get('ramp_sha')!=sha(B/'transient/ramp_lock.csv')or doc.get('mesh_sha')!=(sha(MESH)if MESH.exists()else None):doc=preflight()
    jobs=load_jobs();groups=defaultdict(list)
    for r in doc['targets']:groups[r['id'].rsplit('_',1)[0]].append(r)
    proof=[];paired=[];summary=[];issues=[];joined=[]
    for g,runs in groups.items():
        try:
            data=calculate(g,runs,jobs,refresh)
            proof.extend(data['roles']);paired.extend(data['pairs'])
            if data['pairs']:summary.append(summarize(data['roles'],data['pairs']))
        except Exception as e:
            issues.append(dict(case=g,reason=repr(e),detail=traceback.format_exc()))
    try:joined=compare_03(proof)
    except Exception as e:issues.append(dict(case='03_comparison',reason=repr(e),detail=traceback.format_exc()))
    if proof:output(OUT/'measured_faces.csv',proof)
    if paired:output(OUT/'paired_IL_faces.csv',paired)
    if summary:output(OUT/'three_plane_results.csv',summary)
    if joined:output(OUT/'independent_overlap.csv',joined)
    mesh=compare_grid(doc['targets'],paired)
    output(OUT/'issues.csv',issues,['case','reason','detail'])
    q=dict(planned_groups=len(groups),observed_roles=len(proof)//3,matched_pairs=len(summary),
      observed_planes=len(proof),tested_against_primary=len(joined),issues=len(issues),
      primary_comparison_error=max([r['max_error']for r in joined],default=None),
      grid_pair_planes=len(mesh),grid_plane_count_observed=sum(int(r['observed'])for r in mesh))
    save(OUT/'status.json',q);print('finish',q)
    if issues and refresh:raise ValueError(issues[:2])
if __name__=='__main__':process('--verify'in sys.argv)

