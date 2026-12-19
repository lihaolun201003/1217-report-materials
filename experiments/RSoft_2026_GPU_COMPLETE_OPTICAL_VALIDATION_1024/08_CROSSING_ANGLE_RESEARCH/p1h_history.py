"""Reprocess original H, P1 and P2 observations at source. No optical run."""
from p1h_measure import *
def key(obs):return (obs['family'],obs['case_id'],obs['port'],obs['observable'],float(obs['port_z_um']),int(obs['window_age']))
def gather():
    stats=Counter();maxerr=defaultdict(float);details=[];legacy=[];checks=[]
    cases=cread(X/'p1h_all_pairs.csv')
    ref={(r['family'],r['case_id'],r['role']):r for r in rows(X/'p1h_all_input_references.csv')}
    def confirm(stage,field,actual,arch,tolerance=1.e-9):
        assert arch!='' and actual is not None,(stage,field,actual,arch)
        diff=abs(float(actual)-float(arch))
        assert diff<tolerance,(stage,field,actual,arch,diff)
        stats[stage+'_'+field]+=1
        maxerr[stage+'_'+field]=max(maxerr[stage+'_'+field],diff)
    def process(pair,parts):
        a=[];d={}
        for role in ('control','pair'):
            r=parts[role];folder=Path(r['raw_dir']);m=read_role(folder,r)
            assert m['meta']['input_sha256']==r['sha256'] and m['meta']['output_sha256']==r['legacy_monitor_sha'],r['case_id']
            d[role]=m['meta']['output_sha256']
            details.append(dict(family=pair['family'],case_id=pair['case_id'],role=role,path=folder,**m['meta']))
            a.append(m)
        values=read_pair(dict(pair,**d),r,*a,version='2020.03')
        legacy.extend(values)
        checks.append(dict(family=pair['family'],case_id=pair['case_id'],control_monitor=d['control'],pair_monitor=d['pair'],observations=len(values)))
        return values
    hsrc={(Path(t['pair']).name,t['observable'],float(t['port_z_um']),int(t['window_age']or 0)):t for t in rows(HC/'native_paired_power.csv')}
    visited=set()
    for q in cases:
        if q['family']!='H':continue
        parts={u:ref['H',q['case_id'],u]for u in ('control','pair')}
        vals=process(q,parts)
        for t in vals:
            if t['port']!='P2':continue
            k=(Path(parts['pair']['raw_dir']).name,t['observable'],t['port_z_um'],t['window_age'])
            orig=hsrc[k];visited.add(k)
            assert Path(orig['control']).name==Path(parts['control']['raw_dir']).name
            for field in ('cross_input_power','straight_input_power','cross_output_power','straight_output_power','excess_il_db'):
                confirm('H',field,t[field],orig[field])
            if q['engine']=='fullwave':
                assert t['incident_readout_gate']==orig['incident_readout_gate']
                confirm('H','output_only_excess_il_db',t['output_only_excess_il_db'],orig['output_only_excess_il_db'])
    assert visited==set(hsrc)and len(visited)==394
    allp1={(r['case_id'],r['role']):r for r in rows(X/'P1_all_890_roles.csv')if r['class_at_close']=='retained_verified'}
    origp1={(r['pair_identity_sha256'],r['port'],r['mode'],float(r['distance_um'])):r for r in rows(D/'crossing_raw_observables.csv')if r['solver']=='FullWAVE'}
    for r in rows(D/'crossing_329_raw_pair_replay.csv'):
        label=next((uid for part,uid,why in json.loads(r['origin_rows'])if part=='P1'),None)
        if not label:continue
        q=dict(family='P1',case_id=label,angle_deg=r['angle_deg'],grid_um=r['grid_um'],scope='retained_verified',engine='fullwave')
        parts={}
        for role in ('control','pair'):
            rid=r[role+'_root'];root=CR[rid]if rid in CR else PHASES[int(rid)]
            parts[role]=dict(allp1[label,role],family='P1',engine='fullwave',raw_dir=root/r[role+'_dir'],legacy_monitor_sha=r[role+'_monitor_sha256'])
        vals=process(q,parts)
        for t in vals:
            k=(r['pair_identity_sha256'],t['port'],t['observable'],t['port_z_um'])
            if k not in origp1:continue
            orig=origp1[k]
            assert t['legacy_gate']==orig['diagnostic_status'],(k,t['legacy_gate'],orig['diagnostic_status'])
            for field,old in [('cross_ratio','tail_pair_ratio'),('straight_ratio','tail_control_ratio'),('excess_il_db','relative_il_db'),('window_change_db','il_tail_change_db'),('historical_aperture_candidate_db','xt_candidate_db')]:
                if orig[old]!='':confirm('P1',field,t[field],orig[old])
    p2roles={(r['case_id'],r['role']):r for r in rows(X/'input_reuse_all.csv')if r['series']=='P2'}
    direct={u:t['case_id']for t in cases if t['family']=='P2'for u in json.loads(t['source_roles'])}
    seen={};p2aliases=[]
    for i,r in enumerate(rows(C/'02_beamprop_angle_sweep/p2_queue.csv'),2):
        lbl=r['stage']+':row'+str(i);cid=direct.get(lbl,lbl)
        k=tuple(r[t+tag]for t in ('control','pair')for tag in ('_design_sha256','_monitor_sha256'))
        if k not in seen:
            q=dict(family='P2',case_id=cid,angle_deg=r['angle_deg'],grid_um=r['grid_um'],scope=r['stage'],engine='beamprop')
            parts={}
            for role in ('control','pair'):
                t=p2roles[lbl,role]
                parts[role]=dict(q,role=role,raw_dir=Path(t['path']).parent,sha256=t['design_sha256'],legacy_monitor_sha=t['older_monitor_sha256'],
                         dz_um=r['step_um'],z_um=r['length_um'],y_um=float(r['pad_um'])*2,pade_order=r['pade_order'])
            vals=process(q,parts);seen[k]=(cid,vals)
        keyname,values=seen[k]
        for t in values:
            pref='fund_'if t['observable']=='fund'else'guided_'
            if t['port']=='P2':
                confirm('P2','excess_il_db',t['excess_il_db'],r[pref+'extra_il_db'])
                if r[pref+'tail_span_il_db']:confirm('P2','tail_span_db',t['tail_span_db'],r[pref+'tail_span_il_db'])
            else:
                confirm('P2','p3_power',t['cross_ratio'],r[pref+'p3_power'],1e-13)
                confirm('P2','p3_blank',t['straight_ratio'],r[pref+'p3_blank_power'],1e-13)
                assert t['legacy_gate']==r[pref+'p3_status']
        p2aliases.append(dict(source_role=lbl,canonical_case_id=keyname,selected_2026=lbl in direct))
    assert len(seen)==241 and Counter(t['family']for t in checks)=={'H':51,'P1':71,'P2':241}
    output(X/'p1h_legacy_receipts.csv',details)
    output(X/'p1h_legacy_values.csv',legacy)
    output(X/'p1h_legacy_checklist.csv',checks)
    output(X/'p1h_legacy_p2_aliases.csv',p2aliases)
    report=dict(utc=utc(),version='2020.03',series_pair_counts=Counter(t['family']for t in checks),source_roles=len(details),
        H_original_measurements_verified=len(visited),P2_references=len(p2aliases),observations=len(legacy),verified_numeric_comparisons=stats,
        maximum_absolute_replay_difference=maxerr,missing_legacy_grid_count_line=[t['case_id']+'/'+t['role']for t in details if t['family']=='P1'and not t['grid_count']],
        unit_note='H and P1 retain different windows. P2 IL uses the last separated monitoring plane. H BeamPROP uses the endpoint. H and P2 include common physical inputs and are not independent replicates. Four P1 MPI logs lack the total grid-count line. The archived re-read uses pinned input, raw monitor hashes, exact paired sample axes, mask, coordinates and auto time step, without inferring the missing counters.')
    save(X/'P1H_HISTORICAL_CHECK.json',report)
    print({k:v for k,v in report.items() if k not in ('unit_note','verified_numeric_comparisons')})
if __name__=='__main__':gather()
