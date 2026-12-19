"""Paired source tests for the local block, global source, and launch z.
This postprocessor never launches a native solver.
"""
from p1h_pipeline import *
def entry(obs,idx):
    a=np.asarray(obs['monitor'])
    guided=float(a[0,[1,3,4]].sum())
    target=float(a[0,[1,3,4][idx]])
    return dict(fund0=float(a[0,1]),x_odd0=float(a[0,3]),y_odd0=float(a[0,4]),window0=float(a[0,2]),
       target_power=target,target_over_window=ratio(target,a[0,2]),target_over_projected=ratio(target,guided),
       target_entry_pass=bool(a[0,2]>0 and target/a[0,2]>.9995))
def first_cross(t,x,level):
    w=np.flatnonzero(x>=level)
    if not len(w):return None
    i=w[0]
    if i==0:return float(t[0])
    return float(t[i-1]+(t[i]-t[i-1])*(level-x[i-1])/(x[i]-x[i-1]))
def position(tables,values,recs,selections,science):
    positions=[];paired=[];contrasts=[]
    lookup={};rawdata={}
    for r in tables:
        k=r['task'];tag=(float(r['grid_um']),r['scope'],int(r['declared_z']),r['role'])
        if k not in values:continue
        lookup[tag]=k
        p=ROOT/recs[k]['cwd'];headers,m=trace(p/'out.tmn',3);rawdata[k]=m
        for plane,n in [(8,9),(10,19),(12,29)]:
            assert int(headers[1][n-1])==1024
            y=m[:,n]**2;t=m[:,0];v=float(y[t>=.82*t[-1]].mean())
            times={f't{pct}_ct_um':first_cross(t,y,pct*.01*v) for pct in (10,25,50,75,90)}
            d=dict(id=k,grid_um=tag[0],declaration=tag[1],requested_z_um=tag[2],role=tag[3],incident_plane_um=-plane,
                   mean_overlap_squared=v,measured_ct_step_um=float(np.median(np.diff(t))),monitor_sha256=values[k]['meta']['output_sha256'],
                   input_gate=bool(v>=.01),**times)
            positions.append(d)
        if k.startswith('p1h_z_'):science.append(dict(id=k,status='PARTIALLY_VALIDATED'if min(a['mean_overlap_squared']for a in positions[-3:])>=.01 else 'UNRESOLVED',
            evidence='08_CROSSING_ANGLE_RESEARCH/p1h_launch_arrival.csv',reason='Input overlap and timing diagnostic. The source z is not inferred from the declaration alone.'))
    maps={(v['id'],v['incident_plane_um']):v for v in positions}
    for h in (.18,.24):
        for declaration in ('L','GL'):
            c=lookup.get((h,declaration,-14,'control'));p=lookup.get((h,declaration,-14,'pair'))
            if c and p:
                q=dict(engine='fullwave',family='P1_position',case_id=f'z_{h:g}_{declaration}_14',angle_deg=60.,grid_um=h,scope=declaration,pair=p,control=c)
                paired.extend(read_pair(q,selections[p],values[c],values[p]))
        for role in ('control','pair'):
            for contrast,y,x in [('global_minus_local_z14',('GL',-14),('L',-14)),('local_plus_1um',('L',-13),('L',-14)),
                                 ('global_plus_1um',('GL',-13),('GL',-14)),('global_minus_local_z13',('GL',-13),('L',-13))]:
                before=lookup.get((h,*x,role));after=lookup.get((h,*y,role))
                if not before or not after:continue
                a=rawdata[before];b=rawdata[after]
                assert a.shape==b.shape and np.array_equal(a[:,0],b[:,0])
                error=np.linalg.norm(a[:,1:]-b[:,1:])/max(np.linalg.norm(a[:,1:]),1e-300)
                same=values[before]['meta']['output_sha256']==values[after]['meta']['output_sha256']
                for d in (-8,-10,-12):
                    a0=maps[before,d];a1=maps[after,d]
                    ds=[delta(a1[f't{q}_ct_um'],a0[f't{q}_ct_um'])for q in (10,25,50,75,90)]
                    good=[v for v in ds if v is not None]
                    contrasts.append(dict(grid_um=h,role=role,test=contrast,incident_plane_um=d,before=before,after=after,
                           raw_tmn_byte_match=same,raw_trace_relative_l2=float(error),arrival_shift_ct_um=ds,
                           median_shift_ct_um=statistics.median(good)if good else None,
                           dt_trace=a1['measured_ct_step_um'],old_mean_power=a0['mean_overlap_squared'],new_mean_power=a1['mean_overlap_squared'],
                           all_input_above_gate=a0['input_gate']and a1['input_gate']))
    write_if_data(A/'p1h_launch_arrival.csv',positions)
    write_if_data(A/'p1h_launch_z_effect.csv',contrasts)
    write_if_data(A/'p1h_launch_z_pairs.csv',paired)
    return positions,paired,contrasts
def bpm_controls(tasks,obs,look,refs,science):
    pairs=cread(X/'p1h_global_pairs.csv')
    launch=[];direct=[];old=[];effects=[];qmap={};status=[]
    unique={};terms={}
    for t in refs:
        task=t['task']
        if task not in obs or task in unique or t['engine']!='beamprop':continue
        folder=ROOT/look[task]['cwd'];receipt=jread(folder/'task.json')
        request=int(t.get('requested_mode')or 0)
        info=entry(obs[task],request)
        scope='local'if task.startswith(('angb_','p1h_b_'))or t['scope']=='local'else 'global'
        line=dict(id=task,case_id=t['case_id'],role=t['role'],declaration=scope,requested_basis=request,
               angle_deg=float(t['angle_deg']),grid_um=float(t['grid_um']),step_um=float(t['dz_um']),**info,
               monitor_sha256=obs[task]['meta']['output_sha256'],terminal_field_sha256=receipt['outputs']['out.fld'],
               effective_launch='requested_entry_verified'if info['target_entry_pass']else 'requested_entry_not_proven')
        launch.append(line);unique[task]=line
        if float(t['angle_deg'])==7.5 and float(t['grid_um'])==.25 and float(t['dz_um'])==.35:
            terms[scope,request,t['role']]=task
    notices=[]
    for role in ('control','pair'):
        for mode0,mode1,label in [(('local',0),('local',1),'local_odd_request'),(('global',0),('global',1),'global_odd_request'),
                  (('local',1),('global',1),'move_odd_to_global'),(('local',0),('global',0),'move_fund_to_global')]:
            k=terms.get((*mode0,role));j=terms.get((*mode1,role))
            if not k or not j:continue
            left=unique[k];right=unique[j]
            a,b=[np.asarray(obs[t]['monitor'])for t in (k,j)]
            assert np.array_equal(a[:,0],b[:,0])
            notices.append(dict(comparison=label,role=role,old_id=k,new_id=j,fund_old=left['fund0'],odd_old=left['x_odd0'],
                 fund_new=right['fund0'],odd_new=right['x_odd0'],identical_monitor_bytes=left['monitor_sha256']==right['monitor_sha256'],
                 identical_terminal_field_bytes=left['terminal_field_sha256']==right['terminal_field_sha256'],
                 peak_absolute_monitor_difference=float(np.max(np.abs(a[:,1:]-b[:,1:])))))
    rolemap={(r['family'],r['case_id'],r['role']):r for r in rows(X/'p1h_global_refs.csv')}
    for q in pairs:
        c=q['control'];p=q['pair'];old_c=q['local_control'];old_p=q['local_pair'];paper=rolemap[q['family'],q['case_id'],'pair']
        pair_ready=c in obs and p in obs;local_ready=old_c in obs and old_p in obs
        paired_gate=pair_ready and unique[c]['target_entry_pass']and unique[p]['target_entry_pass']
        readings={};priors={}
        if pair_ready:
            portions=read_pair(q,paper,obs[c],obs[p])
            for m in portions:
                m['global_source_gate']=paired_gate
                if not paired_gate:
                    m['status']='UNRESOLVED';m['screened_relative_xt_db']=None
                direct.append(m);readings[m['port'],m['observable']]=m
        if local_ready:
            symbols=dict(q,scope='local_only_unverified_file',pair=old_p,control=old_c)
            values=read_pair(symbols,paper,obs[old_c],obs[old_p])
            for m in values:
                old.append(m);priors[m['port'],m['observable']]=m
        if readings and priors:
            for k,v in readings.items():
                x=priors[k];through=k[0]=='P2'
                side=lambda m:m['excess_il_db']if through else db(m.get('cross_ratio'))
                local,glob=side(x),side(v)
                effects.append(dict(family=v['family'],case_id=v['case_id'],angle_deg=v['angle_deg'],grid_um=v['grid_um'],step_um=v['step_um'],
                      port=k[0],observable=k[1],old_control=old_c,old_pair=old_p,control=c,pair=p,
                      local_fund0=unique[old_p]['fund0'],global_fund0=unique[p]['fund0'],local_diagnostic_db=local,
                      global_diagnostic_db=glob,global_minus_local_db=delta(glob,local),station_offset_um=abs(v['port_z_um']-x['port_z_um']),
                      strict_global_scope_status=v['status'],local_source_verified=False,absolute_power_calibrated=False))
        rec=readings.get(('P2','fund'),{})
        result=rec.get('status')or next((s for s in ('FAILED','BLOCKED','RUNNING','NOT_STARTED')if s in [tasks[t]['state']for t in (c,p)]),'UNRESOLVED')
        status.append(dict(**q,local_visible=local_ready,global_visible=pair_ready,entry_control=unique.get(c,{}).get('fund0'),
                entry_pair=unique.get(p,{}).get('fund0'),entry_verified=paired_gate if pair_ready else None,through_il_db=rec.get('excess_il_db'),status=result))
        if pair_ready:
            qmap[c]=result;qmap[p]=result
    for t in launch:
        k=t['id']
        if not k.startswith(('p1h_l_','p1h_w_','p1h_g_')):continue
        evidence='08_CROSSING_ANGLE_RESEARCH/p1h_file_launch.csv'
        decision=qmap.get(k,'PARTIALLY_VALIDATED'if t['target_entry_pass']else'UNRESOLVED')
        science.append(dict(id=k,status=decision,evidence=evidence,reason='Source-scope control. The selected transverse input power and raw terminal hashes are measured separately from the relative through reading.'))
    write_if_data(A/'p1h_file_launch.csv',launch)
    write_if_data(A/'p1h_negative_control.csv',notices)
    write_if_data(A/'p1h_source_effect.csv',effects)
    write_if_data(A/'p1h_global_measurements.csv',direct)
    output(A/'p1h_global_pairs.csv',status)
    write_if_data(A/'p1h_global_mesh.csv',by_mesh(direct))
    write_if_data(A/'p1h_global_step.csv',p2_step(direct))
    gates=[t for t in assess_h(direct,'2026_global')if t['solver']=='BeamPROP']
    output(A/'p1h_H_global_checks.csv',gates)
    return launch,notices,effects,direct,gates
def full(refresh=False):
    tasks=registered_jobs();specs={};refs={}
    for suffix in ('launch_native','global_native','global_original_native','position_native'):
        for v in rows(X/f'p1h_{suffix}.csv'):specs[v['id']]=v
    for suffix in ('global_refs','launch_refs','position_refs','all_input_references'):
        for r in rows(X/f'p1h_{suffix}.csv'):refs.setdefault(r['task'],r)
    for r in rows(X/'p1h_global_refs.csv'):
        k=r['source_task']
        if k not in refs:refs[k]=dict(r,task=k,scope='local',sha256=r['source_sha256'])
    values={};receipts=[];issues=[];science=[]
    for k,r in specs.items():
        if tasks[k]['state']!='COMPLETED':continue
        try:
            item=measured(r,refs[k],refresh)
            values[k]=item['values'];receipts.append(item['details'])
        except Exception as exc:issues.append(dict(id=k,error=repr(exc),trace=traceback.format_exc()))
    l,n,e,d,g=bpm_controls(tasks,values,specs,list(refs.values()),science)
    pos,paired,contr=position(cread(X/'p1h_position_refs.csv'),values,specs,refs,science)
    write_if_data(A/'p1h_sources.science.csv',science,('id','status','evidence','reason'))
    write_if_data(A/'p1h_source_errors.csv',issues,('id','error','trace'))
    write_if_data(A/'p1h_source_receipts.csv',receipts)
    summary=dict(utc=utc(),additional_owned=sum(k.startswith(('p1h_g_','p1h_l_','p1h_w_','p1h_z_')) for k in specs),
         additional_state=Counter(tasks[k]['state']for k in specs if k.startswith(('p1h_g_','p1h_l_','p1h_w_','p1h_z_'))),
         receipts=len(receipts),errors=len(issues),launch_rows=len(l),negative_tests=len(n),launch_effect_observations=len(e),
         global_observations=len(d),global_pairs=Counter(t['family']for t in d if t['port']=='P2'and t['observable']=='fund'),
         matched_global_numeric_gates=sum(t['full_h_numeric_gate']for t in g),position_plane_readouts=len(pos),
         z_crossing_observations=len(paired),position_tests=len(contr),
         interpretation='The local basis file request is not treated as evidence of its application. Source shift is measured by time-series response. No absolute directional powers are inferred.')
    save(A/'p1h_source_status.json',summary)
    print({k:v for k,v in summary.items()if k!='interpretation'})
    if issues:print('SOURCE_READOUT_ISSUES',[(v['id'],v['error'])for v in issues[:5]])
if __name__=='__main__':full('--verify'in sys.argv)
