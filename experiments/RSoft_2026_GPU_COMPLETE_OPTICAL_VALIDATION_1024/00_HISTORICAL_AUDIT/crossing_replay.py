"""Independent raw 2020.03 crossing replay. Never upgrades conditional XT to absolute power."""
from audit_common import *
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
import numpy as np
FD=C/'03_fullwave_angle_sweep'
BP=C/'02_beamprop_angle_sweep'
MC=C/'04_mesh_convergence'
TM=C/'06_boundary_time_port_controls'
ACCEPT={'accepted_matched','retained_verified','observed_paired_native','strict_reuse'}
def sig(solver,v):
    assert len(v)==4 and all(re.fullmatch('[0-9a-f]{64}',x)for x in v)
    return sha('|'.join([solver,*v]).encode())
def db(r):return 10*math.log10(r) if r>0 else None
def source_files():
    matched=defaultdict(dict)
    for f in ['P1-4','crossing']:
        for r in rows(D/f'readback/{f}.csv.gz'):
            if r['state']!='ok':continue
            p=Path(r['relative_path'])
            if p.name in ['design.ind','out.mon','out.tmn']:
                matched[r['source_id'],p.parent.as_posix()][p.name]=r['observed_sha256']
    result=defaultdict(list)
    for (id,sub),v in matched.items():
        if 'design.ind' in v and ('out.tmn'in v or 'out.mon'in v):
            result[v['design.ind'],v.get('out.tmn')or v['out.mon']].append((id,sub))
    return result
def identify():
    roles={};details=defaultdict(list);bpm={};sources=defaultdict(list)
    for r in jread(C/'simulation_manifest.json')['cases']:
        if r.get('variants'):
            v=r['variants']
            k=tuple(x for role in ['control','pair'] for x in [v[role]['input_sha256'],v[role]['output_sha256']['out.tmn']])
            roles['P0',r['case_id']]=k
    for r in rows(MC/'p0_native_observables.csv'):details[roles['P0',r['case_id']]].append(r)
    for r in rows(FD/'finalization/p1_fit_handoff.csv'):
        vals=tuple(r[f'{role}_{k}_sha256'] for role in ('control','pair')for k in ('input','native_tmn'))
        assert roles.setdefault(('P1',r['case_id']),vals)==vals
        details[vals].append(r)
    for number,r in enumerate(rows(BP/'p2_queue.csv'),2):
        vals=tuple(r[f'{role}_{k}_sha256'] for role in ('control','pair')for k in ('design','monitor'))
        roles['P2',r['stage']+':row'+str(number)]=vals
        bpm[vals]=r
    attempts={r['reference']:r for r in rows(TM/'p3_closeout_attempts.csv')}
    for r in rows(TM/'p3_closeout_cases.csv'):
        if r['matching_control_attempt'] and r['crossing_attempt']:
            vals=tuple(attempts[r[k]][t] for k in ['matching_control_attempt','crossing_attempt']for t in ['input_sha256','out_tmn_sha256'])
            roles['P3',r['case_id']]=vals
    for r in rows(C/'EXPERIMENT_STATUS.csv'):
        if r['pair_identity_sha256']:
            v=roles[r['phase'],r['case_id']]
            assert sig(r['solver'],v)==r['pair_identity_sha256']
            sources[v].append(r)
    assert len(sources)==329 and sum(any(r['closeout_status']in ACCEPT for r in z)for z in sources.values())==320
    return details,bpm,sources
def parse_tmn(f,bounds=None):
    with f.open(encoding='ascii') as stream:
        indices,mask,cindex=[[int(v)for v in stream.readline().split(':')[1].split()]for _ in range(3)]
        table=np.loadtxt(stream)
    assert np.all(np.isfinite(table)) and np.all(np.diff(table[:,0])>0.) and len(indices)==len(mask)==len(cindex)==table.shape[1]-1
    t=table[:,0]
    ov={num:j for j,(num,m)in enumerate(zip(indices,mask),1) if m==1024}
    panels=[(t>=.82*t[-1]),(t>=.65*t[-1])&(t<.82*t[-1])] if bounds is None else [(t>=l)&(t<h)for l,h in bounds]
    mv=[{n:float(np.mean(table[sel,i]**2))for n,i in ov.items()}for sel in panels]
    return mv,t
def quotient(m,ref,output):
    return [sum(v[n]for n in output)/sum(v[n]for n in ref)for v in m]
def fd_pair(control,device,old,bounds=None):
    c,q=parse_tmn(control,bounds);p,t=parse_tmn(device,bounds)
    assert np.array_equal(q,t)
    existing=defaultdict(list)
    for row in old:existing[row['port'],row['scope'],int(float(row['distance_um']))].append(row)
    result=[]
    for distance,j in [(8,0),(10,10),(12,20)]:
        for port,n in [('P2',1),('P3',3),('P4',5),('P2',31)]:
            six=n==31
            if six and distance!=10:continue
            mode='guided_relative_only' if six else 'fund'
            ref=range(49,55)if six else [j+9]
            out=range(31,37)if six else [j+n]
            low=min(sum(r[i]for i in ref)for r in [*p,*c])
            m0,m1=quotient(p,ref,out)
            b0,b1=quotient(c,ref,out)
            threshold=max(b0,abs(m0-m1),abs(b0-b1))
            state='invalid_incident' if low<.01 else 'relative_candidate' if port=='P2' else 'resolved_in_configuration' if threshold>0 and m0>=10*threshold else 'below_resolution'
            loss=-db(m0/b0) if state=='relative_candidate' else None
            delta=abs(loss+db(m1/b1)) if loss is not None else None
            xt=db(m0) if state=='resolved_in_configuration' else None
            line=db(10*threshold) if port!='P2' and state!='invalid_incident' else None
            check=existing[port,mode,distance]
            for hist in check:
                assert state==hist['status'],(hist['case_id'],port,mode,distance,state,hist['status'])
                for name,v in [('excess_il_db',loss),('tail_delta_db',delta),('xt_candidate_db',xt),('conditional_xt_threshold_db',line)]:
                    if hist[name]:assert v is not None and abs(v-float(hist[name]))<1.e-9,(name,v,hist[name])
            result.append(dict(port=port,mode=mode,distance_um=distance,native_samples=len(t),final_ct_um=float(t[-1]),min_incident=low,
                tail_pair_ratio=m0,tail_control_ratio=b0,relative_il_db=loss,il_tail_change_db=delta,xt_candidate_db=xt,conditional_line_db=line,
                xt_above_line_db=db(m0)-line if line is not None and m0>0 else None,
                diagnostic_status=state,old_records_crosschecked=len(check),absolute_xt_db=None))
    return result
def read_mon(p):
    with p.open(encoding='ascii') as stream:
        labels=[stream.readline().split(':',1)[1].split() for _ in range(5)]
        a=np.loadtxt(stream)
    assert labels[1]==['1','0','1','1','2','2','2'] and a.shape[1]==8 and np.isfinite(a).all() and np.all(np.diff(a[:,0])>0)
    return a
def bpm_pair(control,device,old):
    c=read_mon(control);p=read_mon(device)
    assert np.array_equal(c[:,0],p[:,0])
    tan=math.tan(math.radians(float(old['angle_deg'])))
    sep=p[:,0]*tan-26.
    near=np.flatnonzero(sep>=20.)[-4:]
    assert len(near)>0 and abs(p[near[-1],0]-float(old['output_monitor_z_um']))<1.e-9
    result=[]
    for mode,n in [('fund',1),('guided',3)]:
        def ratio(v,keys):
            return v[near[:,None],np.array(keys[:n])[None,:]].sum(1)/v[0,1]
        for port,cols in [('P2',[1,3,4]),('P3',[5,6,7])]:
            a=ratio(p,cols);b=ratio(c,cols)
            if port=='P2':
                il=-10*np.log10(a/b)
                loss=float(il[-1]);delta=float(np.ptp(il))if len(near)>1 else None
                assert abs(loss-float(old[mode+'_extra_il_db']))<1.e-9
                state='relative_candidate'
                threshold=xt=line=None
            else:
                loss=delta=None
                threshold=max(float(b[-1]),float(np.ptp(a))) if len(near)>1 else None
                state='insufficient_tail' if threshold is None else 'candidate_above_background' if a[-1]>=10*threshold else 'conditional_floor'
                assert state==old[mode+'_p3_status']
                assert abs(float(a[-1])-float(old[mode+'_p3_power']))<1e-13
                xt=db(float(a[-1])) if state=='candidate_above_background' else None
                line=db(10*threshold) if threshold else None
            result.append(dict(port=port,mode=mode,distance_um=float(p[near[-1],0]-26./tan),native_samples=len(p),
                min_incident=float(min(p[0,1],c[0,1])),tail_pair_ratio=float(a[-1]),tail_control_ratio=float(b[-1]),
                relative_il_db=loss,il_tail_change_db=delta,xt_candidate_db=xt,conditional_line_db=line,
                xt_above_line_db=xt-line if xt is not None and line is not None else None,
                diagnostic_status=state,old_records_crosschecked=1,absolute_xt_db=None))
    return result
def main():
    matched=source_files()
    details,bpm,sources=identify()
    records=[];observations=[];time_paths={}
    for i,(v,x) in enumerate(sources.items()):
        r=x[0];sv=r['solver'];evidence=[]
        for key in [v[:2],v[2:]]:
            candidates=matched[key];assert candidates,(key,r)
            id,relative=candidates[0]
            root=PHASES[int(id)] if id.isdigit()else CR[id]
            f=root/relative
            m=f/('out.tmn' if sv=='FullWAVE'else 'out.mon')
            assert sha(f/'design.ind')==key[0]and sha(m)==key[1]
            evidence.append((id,relative,m))
        legacy_ok=any(o['closeout_status']in ACCEPT for o in x)
        meta=dict(pair_identity_sha256=r['pair_identity_sha256'],solver=sv,case_id=r['case_id'],angle_deg=float(r['angle_deg']),grid_um=float(r['grid_um']),historical_pair_retained=legacy_ok)
        rows_out=fd_pair(evidence[0][2],evidence[1][2],details[v])if sv=='FullWAVE'else bpm_pair(evidence[0][2],evidence[1][2],bpm[v])
        if r['case_id'] in ('a60_g0.24','a60_g0.24_time_1.5') and sv=='FullWAVE':
            time_paths[r['case_id']]=[evidence[0][2],evidence[1][2]]
        ports={int(q['distance_um']):q['relative_il_db']for q in rows_out if q['mode']=='fund' and q['port']=='P2' and q['relative_il_db']is not None}
        spread=max(ports.values())-min(ports.values()) if len(ports)==3 else None
        rec=dict(**meta,legacy_status=r['closeout_status'],origin_rows=[[a['phase'],a['case_id'],a['closeout_status']]for a in x],
               control_root=evidence[0][0],control_dir=evidence[0][1],pair_root=evidence[1][0],pair_dir=evidence[1][1],
               control_ind_sha256=v[0],control_monitor_sha256=v[1],pair_ind_sha256=v[2],pair_monitor_sha256=v[3],
               relative_il_fund_db=ports.get(10)if sv=='FullWAVE' else next(iter(ports.values())),
               il_span_8_10_12_um_db=spread,port_screen_pass=spread<=.005 if spread is not None else None,
               absolute_power_calibrated=False)
        records.append(rec)
        observations.extend({**meta,**z}for z in rows_out)
        if (i+1)%50==0:print(utc(),i+1,'pairs replayed',flush=True)
    cwrite('crossing_329_raw_pair_replay.csv',records)
    cwrite('crossing_320_reusable_pairs.csv',[r for r in records if r['historical_pair_retained']])
    cwrite('crossing_raw_observables.csv',observations)
    time_check=[];mesh=[]
    fw={(r['case_id'],r['port'],r['mode'],r['distance_um']):r for r in observations if r['solver']=='FullWAVE'}
    for key,r in fw.items():
        name,port,mode,distance=key
        if name=='a60_g0.24_time_1.5':
            b=fw['a60_g0.24',port,mode,distance]
            d=(r['relative_il_db']-b['relative_il_db']) if r['relative_il_db'] is not None else None
            time_check.append(dict(scheme='fractional_82_to_100_percent',port=port,mode=mode,distance_um=distance,baseline_150_db=b['relative_il_db'],extended_225_db=r['relative_il_db'],change_db=d,
                        il_comparison_pass=abs(d)<=.005 if d is not None else None,xt_base_status=b['diagnostic_status'],xt_extended_status=r['diagnostic_status'],
                        xt_base_margin_db=b['xt_above_line_db'],xt_extended_margin_db=r['xt_above_line_db']))
        if r['angle_deg'] in [45,60,75,90] and r['grid_um']==.1 and distance==10 and name.endswith('_g0.10'):
            a=fw[name[:-4]+'0.12',port,mode,distance]
            field='relative_il_db' if port=='P2'else 'xt_candidate_db'
            valid=a[field] is not None and r[field] is not None
            delta=r[field]-a[field]if valid else None
            tol=.005 if port=='P2' else 1.
            mesh.append(dict(angle_deg=r['angle_deg'],port=port,mode=mode,quantity=field,old_012_db=a[field],new_010_db=r[field],
                         old_line_db=a['conditional_line_db'],new_line_db=r['conditional_line_db'],delta_db=delta,screen=tol,
                         joint_status='UNRESOLVED' if not valid else 'PARTIALLY_VALIDATED' if abs(delta)<=tol else 'UNCONVERGED'))
    assert len(mesh)==16 and len(time_check)==10
    # Constant length windows isolate time evolution. Add integer optical-period spans
    # as a check, keeping the same sample-mean convention as the historical study.
    for old,new in zip(time_paths['a60_g0.24'],time_paths['a60_g0.24_time_1.5']):
        left=np.loadtxt(old,skiprows=3);right=np.loadtxt(new,skiprows=3)
        assert np.array_equal(left,right[:len(left)])
    for scheme,start,early in [('fixed_27um',27.,25.5)]+[(f'fixed_{n}_periods',n*1.31,n*1.31)for n in [8,12,16,20,24,32]]:
        def extract(k,end):
            return fd_pair(*time_paths[k],[],[(end-start,end),(end-start-early,end-start)])
        for a,b in zip(extract('a60_g0.24',150.),extract('a60_g0.24_time_1.5',225.)):
            delta=b['relative_il_db']-a['relative_il_db']if a['relative_il_db']is not None else None
            time_check.append(dict(scheme=scheme,port=a['port'],mode=a['mode'],distance_um=a['distance_um'],baseline_150_db=a['relative_il_db'],extended_225_db=b['relative_il_db'],
                    change_db=delta,il_comparison_pass=abs(delta)<=.005 if delta is not None else None,
                    xt_base_status=a['diagnostic_status'],xt_extended_status=b['diagnostic_status'],xt_base_margin_db=a['xt_above_line_db'],xt_extended_margin_db=b['xt_above_line_db']))
    subset49={r['case_id']:float(r['available_span_db'])for r in rows(TM/'p3_archived_port_spans.csv') if r['port']=='P2'and r['scope']=='fund'}
    extended=[]
    for r in records:
        if r['solver']=='FullWAVE' and r['historical_pair_retained']:
            x=r['case_id']
            if x in subset49:assert abs(r['il_span_8_10_12_um_db']-subset49[x])<1.e-10
            extended.append({**r,'in_49_archived_subset':x in subset49})
    assert len(subset49)==49 and sum(r['in_49_archived_subset'] for r in extended)==49
    cwrite('fullwave_three_plane_screen_79.csv',extended)
    cwrite('crossing_60_time_replay.csv',time_check)
    cwrite('crossing_mesh_replay.csv',mesh)
    summary=dict(raw_unique_pairs=len(records),reusable=Counter(r['solver']for r in records if r['historical_pair_retained']),invalid=Counter(r['legacy_status']for r in records if not r['historical_pair_retained']),
        archived_subset_49_over_005db=sum(y>.005 for y in subset49.values()),
        valid_fullwave_three_plane_over_005db=sum(r['port_screen_pass']==False for r in records if r['historical_pair_retained']),
        valid_fullwave_three_plane_total=sum(r['port_screen_pass'] is not None for r in records if r['historical_pair_retained']),
        observable_rows=len(observations),conditional_xt_states=Counter(r['diagnostic_status']for r in observations if r['port']!='P2'),absolute_xt_calibrated=0,
        scope='Historical within-configuration central overlap or scalar modes only. Cross-solver comparability, absolute power, and grid and time convergence remain separate tests.')
    jwrite('CROSSING_REPLAY.json',summary)
    print(summary)
if __name__=='__main__':
    if os.name=='nt':
        import ctypes
        k=ctypes.windll.kernel32
        k.SetPriorityClass(k.GetCurrentProcess(),0x4000)
    main()

