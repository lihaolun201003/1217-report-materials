"""Read each legacy directed matrix once. Preserve masks, axis identities and linear
powers. A screened footprint is never extrapolated to all source/receiver pairs."""
from sources import *
from gates import stats,accept_pairs,certify_port,tests
import gc,time
STAGE=CACHE/'board_stage.sqlite'
N=1024
OFF=~np.eye(N,dtype=bool)
NAMES={
 'native_abs':('native','IN→OUT 绝对值，需完整证据'),
 'model_abs':('engineering','校准工程绝对值，需全板覆盖'),
 'co_sem':('engineering','同向平行段，含真实前后程，局部覆盖'),
 'co_checked':('engineering','同向平行段，限通过模型内 1 dB 敏感性检验'),
 'trace_s':('engineering','最近作用区，源弧长，双向积分检验通过'),
 'trace_r':('engineering','最近作用区，受端弧长，双向积分检验通过'),
 'trace_s_all':('diagnostic','源弧长，含敏感性不合格项'),
 'trace_r_all':('diagnostic','受端弧长，含敏感性不合格项'),
 'sem_0':('stress','径向谱元，纯基模，排除交叉对'),
 'sem_1':('stress','径向谱元，1% 奇模，排除交叉对'),
 'sem_100':('stress','径向谱元，最强纯奇模，排除交叉对'),
 'shallow':('engineering','仅 G4 强耦合小角交叉，单位局部基模，正向标量'),
 'cross_local':('stress','G4 实际交叉，局部基模，按邻路出端取向，事件功率和'),
 'cross_path':('stress','仅 G4 交叉，附加已登记传播距离权重，忽略后程模式转换'),
 'combined':('stress','交叉对按局部单位基模，其余对按 1% 奇模，异源非相干'),
 'common_sem':('stress','四板共同的无交叉编号对，1% 奇模'),
 'matched_trace_s':('engineering','仅 O0/O2 共同通过的近邻，源弧长'),
 'matched_trace_r':('engineering','仅 O0/O2 共同通过的近邻，受端弧长'),
 'matched_co':('engineering','仅 O0/O2 共同通过的同向直段对'),
 'same_no_counter':('stress','仅 O0/O2 共同剔除含反向平行段的通道对，方向敏感性诊断'),
 'common_near4':('engineering','四板相同编号且同过模型检验的近邻，源弧长')
}
def blank():return np.full((N,N),np.nan,dtype='f8')
def pair_indices(table):
    I=table.source.to_numpy(int)-1;J0=table.receiver.to_numpy(int)-1
    require((I!=J0).all() and (I>=0).all() and (J0>=0).all() and (I<N).all() and (J0<N).all(),'direction ids')
    return I,J0
def power_by_events(tab,key):
    A=np.zeros((N,N));cnt=np.zeros((N,N),dtype='i2')
    i=pair_indices(tab)
    np.add.at(A,i,tab[key].to_numpy(float));np.add.at(cnt,i,1)
    A[cnt==0]=np.nan
    return A,cnt
def project_g4(book):
    ev=src('event_map',"board='G4'")
    geom=src('route_check',"board='G4'").set_index('route')
    hist=src('port_model',"board='G4' and scope='fund'").set_index('route_id').sort_index()
    require(len(geom)==N and geom.matched_legacy_fields.all() and (geom.route_record_sha.sort_index().values==hist.route_hash.values).all(),'G4 route identity')
    require(np.max(abs(hist.length_mm-geom.length_mm))<1e-6,'stations')
    require((ev.primary_route_sha==ev.source.map(geom.legacy_geometry_sha)).all() and (ev.secondary_route_sha==ev.neighbor.map(geom.legacy_geometry_sha)).all(),'arc identity')
    require((ev.original_branch==ev.neighbor_output_local).all() and (ev.original_branch==np.where(ev.alignment==1,'P3','P4')).all(),'outgoing direction')
    v=src('tangent',"board='G4'");v=v[v.branch==np.where(v.alignment==1,'P3','P4')]
    z=ev.merge(v,left_on=['event','arm','source','neighbor','original_branch'],right_on=['event','arm','source','receiver','branch'],suffixes=('','_local'),validate='1:1')
    require(len(z)==len(ev) and (z.groupby('event').size()==2).all(),'two directed terms per crossing')
    require(np.max(abs(z.angle_deg-z.abs_angle_deg))<1e-5,'angle identity')
    g4=CACHE/'g4_projection';q=json.loads(tracked(g4/'projected.json',book))
    plan=json.loads(tracked(g4/'plan.json',book));book.update(plan['inputs'])
    local=pd.DataFrame(q['rows'])
    checked=local[local.screen].set_index(['event','source','receiver'])
    strength=[];method=[];support=[]
    for r in z.itertuples():
        k=(r.event,r.source,r.receiver)
        if r.status=='UNCONVERGED':
            if k in checked.index:
                a=checked.loc[k]
                require(r.original_branch=='P3' and abs(a.angle-r.angle_deg)<1e-5,'targeted strong event')
                strength.append(a.power);method.append('split_step');support.append(True)
            else:strength.append(np.nan);method.append('unresolved');support.append(False)
        elif r.status=='PARTIALLY_VALIDATED' and np.isfinite(r.first_order_guided_db):
            strength.append(lin(r.first_order_guided_db));method.append('Born_tangent');support.append(True)
        else:strength.append(np.nan);method.append('unresolved');support.append(False)
    z['model']=method;z['scenario_ok']=support;z['p_local']=strength
    z['p_local_db']=dba(z.p_local)
    z['effective_mm']=z.station_um*.001+z.receiver.map(hist.length_mm)-z.secondary_station_um*.001
    require((z.station_um*.001<=z.source.map(hist.length_mm)).all() and (z.secondary_station_um*.001<=z.receiver.map(hist.length_mm)).all() and (z.effective_mm>=0).all(),'physical station checks')
    z['p_path']=z.p_local*lin(-.005*z.effective_mm.to_numpy())
    z['p_path_db']=dba(z.p_path);z['amp']=np.sqrt(z.p_local)
    z['all_events_on_pair']=z.groupby(['source','receiver']).scenario_ok.transform('all')
    kept=z[z.all_events_on_pair]
    A,cnt=power_by_events(kept,'p_local')
    B,_=power_by_events(kept,'p_path')
    C,_=power_by_events(kept,'amp')
    L,_=power_by_events(z[z.model=='split_step'],'p_local')
    _,allcnt=power_by_events(z,'scenario_ok')
    out=z[['board','event','source','receiver','shape','angle_deg','station_um','secondary_station_um','effective_mm','alignment','original_branch','status','first_order_guided_db','model','scenario_ok','all_events_on_pair','p_local','p_local_db','p_path','p_path_db','location_mm']]
    return dict(cross_power=A,cross_path_power=B,cross_amplitude_sum_power=C**2,projected_shallow_power=L,
                cross_events=allcnt,cross_scenario_mask=cnt>0),out,local,pd.DataFrame(q['solves'])
def trace_arrays(table):
    out={}
    for chart,short in [('source','s'),('receiver','r')]:
        f=table[table.chart==chart].copy()
        require(not f.duplicated(['source','receiver']).any(),'one representative near station')
        tiers=f[['C_db','M_db','F_db','U_db']].to_numpy(float)
        most=np.where(np.isfinite(tiers[:,3]),np.abs(tiers[:,3]-tiers[:,2]),np.abs(tiers[:,1]-tiers[:,0]))
        drift=np.maximum(most,np.abs(tiers[:,2]-tiers[:,1]))
        require(np.max(abs(drift-f.max_two_recent_db))<1e-8,'propagation step audit')
        aperture=np.maximum(abs(f.three_mode_db-f.cut140_db),abs(f.three_mode_db-f.cut220_db))
        cond=(drift<=1)&(aperture<=1)&(abs(f.three_mode_db-f.reverse_chart_db)<=1)&(abs(f.three_mode_db-f.h24w_db)<=1)&(f.relative_field_change<=1/np.sqrt(10))
        require((cond==f.internal_pass).all(),'trace consistency')
        p=blank();ok=np.zeros_like(OFF);ix=pair_indices(f)
        p[ix]=lin(f.three_mode_db);ok[ix]=cond;out['trace_'+short+'_power']=p;out['trace_'+short+'_pass']=ok
    out['trace_joint_mask']=out['trace_s_pass'] & out['trace_r_pass']
    return out
def masks_legacy(a,tag):
    require(np.array_equal(a['route_ids'],np.arange(1,N+1)),'row and column IDs')
    require(a['near_100um'].shape==OFF.shape and np.all(a['near_100um']==a['near_100um'].T),'geometry symmetry')
    require(np.all(a['crossing_count']==a['crossing_count'].T),'cross symmetry')
    co=a['co_theory_mask'].astype(bool)
    require(np.array_equal(np.isfinite(a['co_sem_guided_power']),co),'partial co mask')
    t=src('sens_'+tag)
    check=np.zeros_like(OFF)
    tmax=t[['h_basis_abs_db','s_basis_abs_db','longitudinal_abs_db','other_kernel_abs_db','n32_abs_db']].max(axis=1).to_numpy(float)
    require(np.max(abs(tmax-t.largest_abs_change_db))<1.e-8,'co consistency')
    check[pair_indices(t)]=np.isfinite(tmax)&(tmax<=1)
    require(np.array_equal(check,a['co_theory_1db_sensitivity_screen']) and not (check&~co).any(),'co sensitivity')
    return check
def load_native(recordlist,tag):
    local=src('local_'+tag)
    raw=np.zeros_like(OFF);screen=np.zeros_like(OFF)
    if len(local):
        raw[pair_indices(local)]=True
        screen[pair_indices(local[local.local_pass.astype(bool)])]=True
    for r in recordlist:
        if r.get('board')!=tag or r.get('layer')!='native' or not r.get('source') or not r.get('receiver'):continue
        a,b=int(r['source'])-1,int(r['receiver'])-1
        if r.get('pout') is not None and np.isfinite(float(r['pout'])):
            raw[a,b]=True
            if r.get('local_screen'):screen[a,b]=True
    out=dict(native_any_local=raw,native_local_screen=screen)
    for scope in ('native','model'):
        power,valid=accept_pairs(recordlist,tag,scope,N)
        out[scope+'_absolute_power']=power;out[scope+'_absolute_valid']=valid
    return out
def receiver_frame(tag,key,P,M,strict=False):
    g,rx,align,counts=stats(P,M,strict)
    summ=dict(board=tag,method=key,layer=NAMES[key][0],scope=NAMES[key][1],**g)
    idx=np.flatnonzero(counts);r=pd.DataFrame()
    if len(idx):
        winners=np.where(M,P,-1.).argmax(axis=0)[idx]
        r=pd.DataFrame(dict(board=tag,method=key,receiver=idx+1,arrivals=counts[idx],sum_power=rx[idx],sum_db=dba(rx[idx]),
            dominant_source=winners+1,dominant_share=np.divide(P[winners,idx],rx[idx],out=np.full(len(idx),np.nan),where=rx[idx]>0),
            aligned_power=align[idx],aligned_db=dba(align[idx])))
    return summ,r
def assess_history():
    facts={}
    release=json.loads(tracked(V4/'release.json',facts))
    db0=V4/'OpticalDB_v4.sqlite'
    digest=hashlib.sha256()
    with db0.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):digest.update(b)
    require(digest.hexdigest()==release['database_sha256'],'v4 snapshot hash')
    facts[rel(db0)]=dict(sha256=digest.hexdigest(),bytes=db0.stat().st_size,mtime_ns=db0.stat().st_mtime_ns)
    with contextlib.closing(sqlite3.connect(db0.as_uri()+'?mode=ro&immutable=1',uri=True)) as c:
        old=pd.read_sql_query('SELECT * FROM matrix_files',c)
        planes=pd.read_sql_query('SELECT key,port,ordinal,raw_guided_db FROM directional_planes WHERE role="branch"',c)
    cov=src('coverage')
    for r in cov.itertuples():
        a=old[old.path.str.endswith(r.matrix)]
        require(len(a)>0 and r.matrix_sha256 in set(a.sha256),'v4 directed matrix pointer '+r.board)
    planes['ordinal']=pd.to_numeric(planes.ordinal).astype(int)
    common=src('planes',"role='branch'").merge(planes,on=['key','port','ordinal'],suffixes=('','_v4'),how='inner',validate='1:1')
    require(len(common)==len(planes) and np.max(abs(pd.to_numeric(common.raw_guided_db_v4)-common.raw_guided_db))<1e-7,'v4 observations')
    return facts,dict(parent=release['name'],parent_sha256=digest.hexdigest(),prior_branch_rows=len(planes),
        current_branch_rows=len(src('planes',"role='branch'")),common_max_abs_db=np.max(abs(pd.to_numeric(common.raw_guided_db_v4)-common.raw_guided_db)),boards=len(cov))
def matrix_legacy(row,book):
    names=['route_ids','near_100um','gap_lo_um','gap_hi_um','coprop_count','counter_count','crossing_count','co_theory_mask',
       'co_sem_guided_power','co_sem_fund_power','co_green_guided_power','co_theory_1db_sensitivity_screen',
       'local_native_observed','local_native_output_screen','local_native_F_output_power','local_native_F_floor_power',
       'absolute_native_valid','absolute_native_guided_power','physical_engineering_valid','physical_engineering_estimate_power','geometry_sha256']
    with matrix(BOARD/row.matrix,book,row.matrix_sha256) as z:
        orig={k:z[k] for k in names}
    require(str(orig['geometry_sha256'].item())==row.layout_sha256,'layout hash')
    for f,field in [('absolute_native_valid','absolute_native_guided_power'),('physical_engineering_valid','physical_engineering_estimate_power')]:
        require(np.array_equal(orig[f].astype(bool),np.isfinite(orig[field])),'legacy mask linked to values')
    return orig
def add_matrix(tag,row,trace,book):
    f=CACHE/f'{tag}.base.npz'
    stamp=CACHE/f'{tag}.base.json'
    signature=sha(json.dumps([tag,row.matrix_sha256,Path(__file__).read_text(encoding='utf8').split('def add_matrix(')[0],
        rel(J/f'sem_press_{tag}/stress.npz'),registry()['directional_arc']['sha256'],registry()['sens_'+tag.lower()]['sha256'],
        sha((CODE/'gates.py').read_bytes())],sort_keys=True,default=str).encode())
    if stamp.exists() and f.exists():
        v=obj(stamp)
        if v['signature']==signature and quick_check(v['refs']):
            book.update(v['refs']);return f,v['quality']
    refs={};old=matrix_legacy(row,refs)
    ck=masks_legacy(old,tag)
    result={k:old[k] for k in ['route_ids','near_100um','gap_lo_um','gap_hi_um','coprop_count','counter_count','crossing_count','co_theory_mask',
       'co_sem_guided_power','co_sem_fund_power','co_green_guided_power','local_native_F_output_power','local_native_F_floor_power','geometry_sha256']}
    result.update(co_checked_mask=ck,legacy_native_observed=old['local_native_observed'],legacy_native_output_screen=old['local_native_output_screen'])
    result.update(trace_arrays(trace))
    result['trace_any_mask']=np.isfinite(result['trace_s_power'])
    require(np.array_equal(result['trace_any_mask'],np.isfinite(result['trace_r_power'])),'same near chart')
    with matrix(J/f'sem_press_{tag}/stress.npz',refs) as sem:
        require(np.array_equal(sem['route_ids'],old['route_ids']),'stress axes')
        valid=sem['stress_mask'].astype(bool)
        require(np.array_equal(valid,OFF & (old['crossing_count']==0)),'SEM mask')
        fund=sem['fund_upper'];odd=sem['odd_upper']
        require(np.array_equal(valid,np.isfinite(fund)) and np.array_equal(valid,np.isfinite(odd)),'envelope coverage')
        result.update(sem_mask=valid,sem_fund_power=fund,sem_odd_power=odd,sem_1pct_power=.99*fund+.01*odd)
    counts=dict(legacy_native_accepted=int(old['absolute_native_valid'].sum()),legacy_model_accepted=int(old['physical_engineering_valid'].sum()),
         co=int(old['co_theory_mask'].sum()),co_checked=int(ck.sum()),near=int(old['near_100um'].sum()),cross_pairs=int((old['crossing_count']>0).sum()),
         cross_events=int(old['crossing_count'].sum()/2),trace=int(result['trace_any_mask'].sum()),trace_checked=int(result['trace_joint_mask'].sum()),
         sem_pairs=int(valid.sum()))
    require(counts['co']==row.partial_co_theory and counts['near']==row.geometric_near and counts['cross_pairs']==row.crossing_pairs,'count reconciliation '+tag)
    require(counts['co_checked']==row.co_within_1db_sensitivity,'co checked counts')
    ix=np.where(old['co_theory_mask'])
    require(np.isfinite(old['co_sem_guided_power'][ix]).all(),'unknown co')
    out=io.BytesIO();np.savez_compressed(out,**result)
    atomic(f,out.getvalue());save(stamp,dict(signature=signature,quality=counts,refs=refs))
    book.update(refs);return f,counts

def port_records(beam,events,local=None):
    """Recover candidates from actual observations. Unsupported fields remain missing.
    New terminal records with calibrated input/output evidence can be passed by JSON."""
    rows=[]
    for tag in src('coverage').board:
        h=src('local_'+tag)
        if len(h):
            margin=h.active_db-h.floor_db
            require(np.max(abs(margin-h.margin_db))<1.e-7 and ((margin>=10)==h.local_pass).all(),'native local background '+tag)
        for i,a in enumerate(h.itertuples()):
            near=dict(board=tag,source=int(a.source),receiver=int(a.receiver),layer='native',origin='local_'+tag+'@'+str(i+1),
              solver='BeamPROP',tier=str(a.tier),station=a.station,pin=1. if pd.notna(a.active_db) else None,
              pout=float(lin(a.active_db)) if pd.notna(a.active_db) else None,matched_blank=bool(pd.notna(a.blank_db)),
              min_margin_db=a.active_db-a.floor_db,local_screen=bool(a.active_db-a.floor_db>=10.),
              terminals='SECTION_TO_OUT' if a.station=='output' else 'SECTION',
              direction_verified=True,normalization='relative')
            rows.append(near)
    for a in beam.itertuples():
        if a.board not in FOCUS:continue
        rows.append(dict(board=a.board,source=int(a.source),receiver=int(a.receiver),layer='native',origin=a.label,solver='BeamPROP',
             tier=a.tier,station=a.kind,pin=1.,pout=a.terminal_power,matched_blank=True,min_margin_db=a.margin_db,
             local_screen=bool(a.local_screen),launch_valid=bool(a.launch_valid),fit_db=a.delta_qr_db,native_log=True,
             terminals='IN_TO_SECTION' if a.launch=='prefix' else 'SECTION',direction_verified=True,identity_verified=True,normalization='relative'))
    for a in src('arc741').itertuples():
        rows.append(dict(board=a.board,source=741,receiver=713,layer='native',origin=a.key,solver='BeamPROP',tier=a.tier,
            station='ramp_curve',pin=1.,pout=float(lin(a.raw_db)),matched_blank=bool(pd.notna(a.blank_db)),min_margin_db=a.margin_db,
            local_screen=bool(a.margin_db>=10 and a.input_ok and abs(a.projection_delta_db)<=1),launch_valid=bool(a.input_ok),
            fit_db=a.projection_delta_db,terminals='SECTION',direction_verified=True,normalization='relative'))
    for a in src('native_shallow',"board='G4'").itertuples():
        rows.append(dict(board=a.board,source=int(a.source),receiver=int(a.neighbor),layer='native',origin='shallow@'+a.label+'_'+a.variant,solver='BeamPROP',
            station='arc',tier=a.variant,pin=a.launched_guided_power,pout=a.detected_power,matched_blank=bool(pd.notna(a.blank_monitor_db)),
            min_margin_db=a.raw_margin_db,fit_db=a.projection_disagreement_db,plane_db=a.port_variation_db,
            local_screen=bool(a.local_signal_pass),terminals='SECTION',direction_verified=bool(a.native_alignment==1),normalization='monitor'))
    for a in src('reverse').itertuples():
        rows.append(dict(board=a.board,source=int(a.source),receiver=int(a.other),layer='model',origin='reverse@'+str(a.level),solver='SEM',
            pin=1.,pout=float(lin(a.back_to_input_guided_db)),terminals='IN_TO_IN',direction_verified=True,normalization='relative'))
    for a in events.itertuples():
        rows.append(dict(board=a.board,source=int(a.source),receiver=int(a.receiver),layer='model',origin='event@'+str(a.event),
          solver=a.model,pin=1.,pout=a.p_local,terminals='SECTION',direction_verified=True,normalization='relative'))
    for a in src('directional_arc',"chart='source'").itertuples():
        rows.append(dict(board=a.board,source=int(a.source),receiver=int(a.receiver),layer='model',origin='nearest@'+str(a.trace_row0),
            solver='three_mode',pin=1.,pout=float(lin(a.three_mode_db)),terminals='IN_TO_OUT',all_interactions=False,direction_verified=True,
            grid_db=a.max_two_recent_db,boundary_db=a.maximum_aperture_drift_db,normalization='relative'))
    if local:rows.extend(local)
    return rows
def reasons(records):
    a=[]
    for row in records:
        v,f=certify_port(row)
        a.append(dict(**row,accepted=v is not None,reasons=f,absolute_ratio=v))
    return pd.DataFrame(a)
def comparison(rx,S):
    out=[];changes=[]
    metrics=['max_pair_db','max_rx_db','mean_db','p95_db','p99_db','aligned_peak_db']
    sets=[('Z1778','O2'),('Z2177','O2'),('Z2177','Z1778')]+[('G4',x) for x in FOCUS[1:]]
    for first,second in sets:
        v=S[S.board==first].set_index('method').join(S[S.board==second].set_index('method'),lsuffix='_1',rsuffix='_2',how='inner')
        for m,a in v.iterrows():
            if pd.isna(a.max_pair_db_2) or pd.isna(a.max_pair_db_1):continue
            old=rx[(rx.board==first)&(rx.method==m)].set_index('receiver')
            new=rx[(rx.board==second)&(rx.method==m)].set_index('receiver')
            t=old[['sum_db','dominant_source','arrivals']].join(new[['sum_db','dominant_source','arrivals']],how='inner',lsuffix='_1',rsuffix='_2')
            delta=t.sum_db_2-t.sum_db_1
            fixed=(m in ['common_sem','matched_trace_s','matched_trace_r','matched_co','common_near4','same_no_counter']
                  or (bool(a.complete_1) and bool(a.complete_2)))
            change={k:float(a[k+'_2']-a[k+'_1']) for k in metrics}
            out.append(dict(first=first,second=second,method=m,layer=a.layer_1,same_directed_support=fixed,
                common_rx=len(t),rise_1db=int((delta>1).sum()),drop_1db=int((delta< -1).sum()),
                rise_3db=int((delta>3).sum()),drop_3db=int((delta< -3).sum()),
                peak_rise_db=delta.max(),peak_rise_id=delta.idxmax() if len(delta) else None,peak_drop_db=delta.min(),
                peak_drop_id=delta.idxmin() if len(delta) else None,**change))
            if first=='Z1778' and second=='O2':
                t=t.reset_index();t['method']=m;t['first']=first;t['second']=second;t['change_db']=delta.values
                changes.append(t)
    return pd.DataFrame(out),pd.concat(changes,ignore_index=True)
def audit_numeric(s):
    x=s.set_index(['board','method']);rows=[]
    for r in src('sem_qa').itertuples():
        a=x.loc[(r.board,'sem_1')]
        require(a.source==r.sem_source and a.receiver==r.sem_receiver and a.max_rx_id==r.sem_peak_rx,'SEM id')
        delta=np.array([a.max_pair_db-r.sem_pair_max_db,a.max_rx_db-r.sem_inbound_max_db,a.mean_db-r.sem_inbound_mean_db,
             a.p95_db-r.sem_inbound_p95_db,a.p99_db-r.sem_inbound_p99_db,a.aligned_peak_db-r.sem_aligned_magnitude_max_db])
        rows.append(dict(board=r.board,model='sem_1',n=len(delta),max_diff_db=max(abs(delta))))
    for r in src('arc_summary',"[case]='three_mode'").itertuples():
        k='trace_s_all' if r.chart=='source' else 'trace_r_all'
        a=x.loc[(r.board,k)]
        require(a.source==r.source and a.receiver==r.receiver and a.max_rx_id==r.victim and a.covered_pairs==r.covered_pairs,'nearest id')
        delta=np.array([a.max_pair_db-r.pair_peak_db,a.max_rx_db-r.rx_peak_db,a.mean_db-r.rx_mean_db,a.p95_db-r.rx_p95_db,a.p99_db-r.rx_p99_db])
        rows.append(dict(board=r.board,model=k,n=len(delta),max_diff_db=max(abs(delta))))
    check=pd.DataFrame(rows)
    require(check.max_diff_db.max()<1.e-7,'linear power statistical replay '+str(check.max_diff_db.max()))
    return check
NAMES.update({'cross_same_phase':('stress','同一对的多处交叉假定幅度同相，不同源仍按功率加和'),
              'combined_path':('stress','混合压力情景，交叉项使用历史传播距离权重')})
def radius_shares(z):
    """Fraction of the model receiver power contributed by strong events."""
    T=z[z.all_events_on_pair].copy()
    T['shallow']=T.p_local.where(T.model=='split_step',0.)
    rx=T.groupby('receiver',as_index=False).agg(cross_events=('event','size'),cross_power=('p_local','sum'),strong_power=('shallow','sum'),p_path=('p_path','sum'))
    rx['strong_share']=rx.strong_power/rx.cross_power
    return rx
def build(beam,extra=None):
    tests()
    book,previous=assess_history();xc,events,shallow,solves=project_g4(book)
    records=port_records(beam,events,extra)
    covered=src('coverage');T=src('directional_arc')
    cache={};quality={}
    for c in covered.itertuples():
        key=c.board
        cache[key],quality[key]=add_matrix(key,c,T[T.board==key],book)
    common={k:OFF.copy() for k in ['common_sem','common_near4','matched_trace','matched_co','same_no_counter']}
    for key in FOCUS:
        with np.load(cache[key],allow_pickle=False) as u:
            common['common_sem']&=u['sem_mask']
            val=u['trace_joint_mask'];common['common_near4']&=val
            if key in ['O2','Z1778']:
                common['same_no_counter']&=u['sem_mask']&(u['counter_count']==0)
                common['matched_co']&=u['co_checked_mask'];common['matched_trace']&=val
    report=[];tables=[];manifest=[];methods=[];strong=[];rank=[]
    for c in covered.itertuples():
        k=c.board
        with np.load(cache[k],allow_pickle=False) as raw:a=dict(raw.items())
        a.update(load_native(records,k))
        counts=dict(quality[k],native_valid=int(a['native_absolute_valid'].sum()),model_valid=int(a['model_absolute_valid'].sum()),
                    observed=int(a['native_any_local'].sum()),observed_screen=int(a['native_local_screen'].sum()))
        require(counts['legacy_native_accepted']<=counts['native_valid'] and counts['legacy_model_accepted']<=counts['model_valid'],'review incoming legacy claims')
        specs={
          'native_abs':('native_absolute_power','native_absolute_valid'),'model_abs':('model_absolute_power','model_absolute_valid'),
          'co_sem':('co_sem_guided_power','co_theory_mask'),'co_checked':('co_sem_guided_power','co_checked_mask'),
          'trace_s_all':('trace_s_power','trace_any_mask'),'trace_r_all':('trace_r_power','trace_any_mask'),
          'trace_s':('trace_s_power','trace_joint_mask'),'trace_r':('trace_r_power','trace_joint_mask'),
          'sem_0':('sem_fund_power','sem_mask'),'sem_1':('sem_1pct_power','sem_mask'),'sem_100':('sem_odd_power','sem_mask')}
        if k in FOCUS:
            a['common_sem_mask']=common['common_sem'];a['common_near4_mask']=common['common_near4']
            specs.update(common_sem=('sem_1pct_power','common_sem_mask'),common_near4=('trace_s_power','common_near4_mask'))
            if k in ['O2','Z1778']:
                a['matched_co_mask']=common['matched_co'];a['matched_trace_mask']=common['matched_trace']
                a['same_no_counter_mask']=common['same_no_counter']
                specs.update(same_no_counter=('sem_1pct_power','same_no_counter_mask'),matched_trace_s=('trace_s_power','matched_trace_mask'),matched_trace_r=('trace_r_power','matched_trace_mask'),
                             matched_co=('co_sem_guided_power','matched_co_mask'))
            if k=='G4':
                a.update(xc)
                require(np.array_equal(a['crossing_count'],a['cross_events']),'crossing event → matrix')
                a['shallow_mask']=np.isfinite(a['projected_shallow_power'])
                specs.update(shallow=('projected_shallow_power','shallow_mask'),cross_local=('cross_power','cross_scenario_mask'),
                    cross_path=('cross_path_power','cross_scenario_mask'),cross_same_phase=('cross_amplitude_sum_power','cross_scenario_mask'))
                require(not (a['sem_mask'] & a['cross_scenario_mask']).any(),'no duplicate treatment of crossings')
                a['combined_mask']=a['sem_mask']|a['cross_scenario_mask']
                a['combined_power']=np.where(a['sem_mask'],a['sem_1pct_power'],a['cross_power'])
                a['combined_path_power']=np.where(a['sem_mask'],a['sem_1pct_power'],a['cross_path_power'])
            else:
                require(counts['cross_events']==0,'zero-crossing classification')
                a['combined_power']=a['combined_path_power']=a['sem_1pct_power'];a['combined_mask']=a['sem_mask']
            specs.update(combined=('combined_power','combined_mask'),combined_path=('combined_path_power','combined_mask'))
        def one(key,p,m):
            strict=key in ('native_abs','model_abs','combined','combined_path')
            P=a[p];M=a[m].astype(bool,copy=False);a[m]=M
            s,b=receiver_frame(k,key,P,M,strict)
            report.append(s);methods.append(dict(board=k,method=key,power=p,valid_for_scope=m,whole_required=strict,layer=NAMES[key][0],scope=NAMES[key][1]))
            if len(b) and s['max_pair_db'] is not None:tables.append(b)
            if key in ['sem_0','sem_1','sem_100','trace_s','trace_r','co_checked','combined','shallow','cross_local','combined_path','native_abs','model_abs'] and M.any():
                flat=np.flatnonzero(M);v=P.flat[flat];cut=min(10,len(flat))
                sel=flat[np.argpartition(-v,cut-1)[:cut]]
                for num,u in enumerate(sel[np.argsort(-P.flat[sel])],1):
                    i,j=np.unravel_index(u,P.shape)
                    rank.append(dict(board=k,method=key,pair_rank=num,source=i+1,receiver=j+1,xt_db=db(P[i,j]),power=P[i,j],
                        gap_lo_um=a['gap_lo_um'][i,j],gap_hi_um=a['gap_hi_um'][i,j],crossings=a['crossing_count'][i,j],
                        co_segments=a['coprop_count'][i,j],counter_segments=a['counter_count'][i,j]))
        for key,(p,m) in specs.items():one(key,p,m)
        target=DBDIR/(k+'.npz')
        buf=io.BytesIO();np.savez_compressed(buf,**a)
        data=buf.getvalue();atomic(target,data)
        manifest.append(dict(board=k,matrix=target.name,sha256=sha(data),bytes=len(data),layout_sha256=c.layout_sha256,
              rows=N,columns=N,off_diagonal=N*(N-1),**counts))
        print(k,'near',counts['near'],'trace',counts['trace_checked'],'co',counts['co_checked'],'native',counts['observed'],flush=True)
        del buf,data,a;gc.collect()
    S=pd.DataFrame(report);R=pd.concat(tables,ignore_index=True)
    D,L=comparison(R,S)
    tables_out=dict(board_summary=S,board_receivers=R,board_comparison=D,board_change_by_receiver=L,board_masks=pd.DataFrame(methods),
        board_manifest=pd.DataFrame(manifest),board_hotspots=pd.DataFrame(rank),g4_event_terms=events,g4_projected=shallow,g4_solves=solves,
        g4_receiver_terms=radius_shares(events),evidence_candidates=reasons(records),parent_audit=[previous],board_numeric_audit=audit_numeric(S),
        board_files=source_rows(book))
    f=STAGE.with_suffix('.tmp')
    if f.exists():f.unlink()
    with contextlib.closing(sqlite3.connect(f)) as conn:
        for name,tab in tables_out.items():pack(conn,name,tab)
        conn.commit()
    f.replace(STAGE)
    return S
def readstage(table,where='',params=()):
    with contextlib.closing(sqlite3.connect(STAGE.as_uri()+'?mode=ro',uri=True)) as conn:
        return pd.read_sql_query('SELECT * FROM '+table+(' WHERE '+where if where else ''),conn,params=params)
if __name__=='__main__':
    import cpu_read as c
    from hotspots import choose
    aa,_=c.collect(True)
    aa.extend(c.beam_pair('G4_%d_F'%ev) for ev,_,_ in choose())
    from attachments import terminals
    extra=terminals({})
    out=build(pd.DataFrame([j['pair'] for j in aa]),extra)
    print(out[(out.board.isin(FOCUS))&(out.method=='combined')][['board','max_pair_db','max_rx_db','mean_db','p95_db','p99_db']].to_string(index=False))
