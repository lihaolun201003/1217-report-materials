"""Incremental independent reading of completed native and FFT records.
No solver invocation. One local lock serialises invocations from any working directory.
"""
from pathlib import Path
import os,sys,time,sqlite3,csv,math,re,json,traceback,msvcrt
from functools import lru_cache
from collections import Counter
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
sys.dont_write_bytecode=True
P=Path(__file__).resolve().parent;R=P.parent;B=R/'07_COMPLETE_ROUTE_PROPAGATION'
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import table,read,load,save,sha,V
sys.path.insert(0,str(V/'scripts'))
CACHE=P/'analysis_cache';CACHE.mkdir(exist_ok=True)
def done():
    db=sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').resolve().as_uri()+'?mode=ro',uri=True,timeout=10)
    q=db.execute("SELECT id,spec,details FROM jobs WHERE (id GLOB 'bpm_*' OR id GLOB 'bnum_*' OR id GLOB 'phase_bend_*' OR id GLOB 'fab_*' OR id GLOB 'bfit_*') AND state='COMPLETED' ORDER BY end").fetchall()
    db.close()
    return {k:(R/json.loads(s)['cwd'],json.loads(r)) for k,s,r in q if not k.startswith('bpm_v_')}
def read_old(f):return read(f) if f.exists() else []
def collect_numeric(items,keep):
    out=keep[:];complete={x['id'] for x in keep}
    for k,(d,m) in items.items():
        if not k.startswith('bnum_') or k in complete:continue
        out.extend(num_rows(k,d,m))
    if len(out)>len(keep):
        table(P/'numeric_observations.csv',out)
        col={}
        for r in out:
            k=r['id'];family=r['family']
            col[k]=dict(id=k,status='PARTIALLY_VALIDATED',evidence=r['evidence'],
                reason='Independent scalar FFT validation vs archived solution' if family.startswith('check_') else
                   'Independent scalar FFT, modal and power gates checked. No native or continuum claim.')
        table(P/'numeric.science.csv',col.values())
    return out
def num_rows(k,d,m):
    assert m['rc']==0 and m['outputs']['complete.json']==sha(d/'complete.json')
    info=load(d/'complete.json')
    assert m['inputs']['input.json']==sha(d/'input.json')
    task=load(d/'input.json')
    assert info['source']==task['source']
    version=info.get('numerics')
    if version:
        file=P/'quarter/revision_2/release.json'
        assert sha(file)==version['qualification']
        gate=load(file)
        assert gate['jobs'][d.name]['input_sha']==m['inputs']['input.json']
        assert gate['jobs'][d.name]['id']==k
        assert gate['quarter_sha']==version['quarter_sha']==sha(P/'quarter_reference.py')
        assert gate['v2_sha']==version['worker_sha']==info['code_sha256']==sha(P/'numeric_worker_v2.py')
        assert gate['validation_sha']==version['validation_sha']==sha(P/'quarter/revision_2/quarter_validation.csv')
        assert gate['dispatcher_sha']==version['dispatcher_sha']==sha(P/'numeric_worker.py')
    by={a['key']:a for a in task['items']}
    assert set(by)=={a['key'] for a in info['items']}
    out=[]
    for checkpoint in info['items']:
        p=d/checkpoint['path']
        assert sha(p)==checkpoint['sha256']
        x=load(p);a=by[checkpoint['key']]
        assert x['key']==a['key'] and x['verified'] and set(a['members'])==set(x['values'])
        retry=x.get('full_domain_fallback')
        if version:
            assert x['numerics']==version and a['family']=='process_3d'
            assert a['cfg'] in gate['calibrated_cfg']
            if retry:assert sha(d/retry['path'])==retry['sha256']
        for member,value in x['values'].items():
            assert len(value)==2 and all(math.isfinite(z) for z in value)
            out.append(dict(id=k,name=member,scenario=x['scenario'],family=x['family'],fund_db=value[0],guided_db=value[1],
               key=x['key'],dx_um=a['cfg']['dx'],ds_um=a['cfg']['ds'],length_mm=a['length_mm'] if len(a['members'])==1 else next(z/1000 for z,h in a['ends'] if h==member),
               max_replay_error_db=x['max_replay_error_db'],elapsed_batch_s=m['elapsed'],
               evidence=p.relative_to(R).as_posix(),sha256=checkpoint['sha256'],worker_sha=info['code_sha256'],
               straight_reference_calibration=version['qualification'] if version else None,
               quarter_even_reference=bool(version and not retry),quarter_fallback=bool(retry)))
    return out
def load_np():
    global np,pb,readmon
    import numpy as np
    import postbeam as pb
    from verify_migration import readmon
    pb.BASIS=P/'jobs/v_even'
    pb.read_monitor=read_bp
    # bounded reference reuse, valid only for this invocation
    pb.ortho_projector=lru_cache(maxsize=2)(pb.ortho_projector.__wrapped__)
@lru_cache(maxsize=3)
def read_bp(d):
    x=readmon(d/'out.mon')
    assert x.shape[1]==8
    return x
def dashboard(k,d,m,a):
    assert m['rc']==0 and m['state']=='COMPLETED'
    assert m['inputs']['design.ind']==a['design_sha256']==sha(d/'design.ind')
    for b,h in a['basis_sha256'].items():
        assert h==m['inputs'][b]==sha(d/b)
    assert m['cmd']==a['cmd'] and m['expects']==a['expected']
    for b in a['expected']:assert m['outputs'][b]==sha(d/b)
    log=(d/'log.txt').read_text(encoding='utf-8',errors='replace')
    assert 'SimTool: BeamPROP' in log and 'Version: 2026' in log
    err=re.findall(r'.*(?:error:|fatal|license checkout failed|license error|not authorized|invalid symbol).*',log,re.I)
    assert not err,err
    bad=[x for x in log.splitlines() if 'warning' in x.lower() and 'file name mapping' not in x.lower()]
    dimensions=re.findall(r'NX=(\d+),?\s*NY=(\d+)',log)
    cfg=a['settings']
    # A PML control only counts if the requested exterior is actually resolved.
    width=cfg.get('pml_width_x',cfg.get('pml_width_um'))
    if width is not None:
        assert len(dimensions)>=2,dimensions
        assert all(abs(int(dimensions[-1][i])-int(dimensions[0][i])-2*width/cfg['dx'])<=1 for i in range(2)),(dimensions,width)
    fld=pb.field_name(d);g=a.get('details',{})
    measurement={}
    if g.get('receipt_required'):
        from repair_kbar import receipt
        receipt_row=receipt(d/'out.run',cfg['kbar_neff'])
        assert receipt_row['receipt_sha']==m['outputs']['out.run']
        assert g['pilot_sha']==sha(P/'kbar/probe/observations.csv')
        measurement=dict(**receipt_row,replaces=g['replaces'],carrier_receipt_checked=True)
    return dict(id=k,group=a['group'],name=a['name'],tier=a['tier'],reference=a['reference'],**measurement,
              board=g.get('board'),route_id=g.get('route_id'),pair=g.get('pair'),family=g.get('family'),lane=m['lane'],
              input_sha256=a['design_sha256'],sequence_sha256=a['sequence_sha256'],monitor_sha256=m['outputs']['out.mon'],
              field_sha256=m['outputs'][fld],path=d.relative_to(R).as_posix(),version=re.search(r'Version:\s*([^\n]+)',log)[1].strip(),
              log_sha256=sha(d/'log.txt'),non_mapping_warnings=' | '.join(bad)[:480],reported_transverse_meshes=json.dumps(dimensions),
              threads_requested=m['threads'],threads_peak=m.get('threads_peak'),elapsed_s=m['elapsed'],cpu_s=m.get('cpu_seconds'),
              begin_epoch=m['start'],end_epoch=m['end'],dx_um=cfg['dx'],dz_um=cfg['dz'],pad_um=cfg['pad'],
              bc=cfg.get('bc','BC_STBC'),pml_width_um=width,lead_um=cfg.get('lead',100),profile_length_um=cfg['length_um'])
def spot(d,a):
    cfg=a['settings']
    f=readmon(d/'out.mon') if a['group']=='vertical' else read_bp(d)
    p=pb.powers(f)
    assert f[0,0]==0
    mixed=a['group'] in ('tail','handoff','transfer610','fixed_mix','efmix')
    assert p[0,0]>.9999 if not mixed else p[0,1]>.999
    z=cfg['length_um'];step=cfg['dz']
    assert abs(f[-1,0]-z)<=step+.15,(f[-1,0],z)
    assert np.max(np.abs(np.diff(f[:,0])-step))<=.15
    assert np.min(p)>0
    v=dict(input_fund=p[0,0],input_guided=p[0,1],input_window=p[0,2],rows=len(p),z_end_um=f[-1,0],z_error_um=f[-1,0]-z,
           end_fund=p[-1,0],end_guided=p[-1,1],end_window=p[-1,2],end_oddX=f[-1,3],end_oddY=f[-1,4],
           peak_window=np.max(p[:,2]),max_power_excess=np.max(p[:,1]-p[:,2]),min_window=np.min(p[:,2]),
           peak_odd=np.max(f[:,3]+f[:,4]))
    if f.shape[1]==8:v.update(end_phase_fund_deg=f[-1,5],end_phase_x_deg=f[-1,6],end_phase_y_deg=f[-1,7])
    if mixed:
        g=a['details'];assert sha(d/'incident.dat')==g['incident_sha256']
        raw=(f[0,7]-f[0,5]+180)%360-180
        v.update(mixed_trial=g['trial'],incident_sha256=g['incident_sha256'],input_y_odd=f[0,4],
          input_y_odd_phase_deg=raw,mixed_phase_error_deg=(raw-g['target_phase_y_deg']+180)%360-180,
          mixed_power_error=max(abs(g['target_oddY']-f[0,4]),abs(g['expected_fund']-p[0,0])))
        if a['group']=='transfer610':
            x=(f[0,6]-f[0,5]+180)%360-180
            v.update(input_x_odd=f[0,3],input_x_odd_phase_deg=x,
                x_phase_error_deg=(x-g['relative_x_deg']+180)%360-180,
                target_x_power_error=f[0,3]-g['target_oddX'],target_y_power_error=f[0,4]-g['target_oddY'])
    return f,v
def vert_proj(path,offset):
    from field_stream import crop
    relative,y,field,window,z=crop(path,offset)
    project,area,dev=pb.ortho_projector(tuple(relative),tuple(y))
    modes=abs(project@field.ravel())**2
    assert modes.sum()<=window+1.e-8 and np.isfinite(window)
    return dict(gram_dev=dev,file_fund=modes[0],file_guided=modes.sum(),file_oddX=modes[1],file_oddY=modes[2],
                file_window=window,z_file_um=z)
def lab_pair(d,a,rd,b,f):
    cfg=a['settings'];r=readmon(rd/'out.mon')
    X,Y=pb.powers(f),pb.powers(r)
    dz=cfg['dz'];n=int(round(75/dz))+1
    assert np.allclose(np.diff(f[-n:,0]),dz) and np.allclose(np.diff(r[-n:,0]),dz)
    ratio=pb.db(X[-n:]/X[0],Y[-n:]/Y[0])
    h=cfg['height_um']
    af=vert_proj(d/'out.fld',h);bf=vert_proj(rd/'out.fld',0)
    assert abs(af['z_file_um']-f[-1,0])<.02 and abs(bf['z_file_um']-r[-1,0])<.02
    data=dict(height_um=h,cartesian_75um_samples=n,**af)
    for i,k in enumerate(['fund','guided','window']):
        data[k+'_db']=ratio[-1,i]
        data['monitor_shift_'+k+'_db']=np.ptp(ratio[:,i])
        data['ref_'+k]=Y[-1,i]
        data['field_monitor_'+k+'_db']=float(pb.db(af['file_'+k],bf['file_'+k]))-ratio[-1,i]
    for k in ['fund','guided']:
        data['normalized_shape_'+k+'_db']=data['field_monitor_'+k+'_db']-data['field_monitor_window_db']
    data['conversion_db']=data['fund_db']-data['guided_db']
    return data
def traces(row,d,a,dr,f):
    cfg=a['settings'];z0=cfg.get('lead',100)
    seq=a['sequence'];k=a['id'];g=a.get('details',{})
    parts=z0+np.array(g.get('part_ends_um',[]))
    s=z0+np.cumsum([0]+[x[0] for x in seq])
    indices=np.minimum(np.searchsorted(f[:,0],s),len(f)-1)
    idx=np.unique(np.r_[0,indices,np.arange(0,len(f),max(1,len(f)//3200)),len(f)-1])
    r=read_bp(dr)[idx]
    assert np.array_equal(r[:,0],f[idx,0])
    npz=CACHE/(k+'.npz')
    np.savez_compressed(npz,monitor=f[idx],straight=r,stations_um=s,part_ends_um=parts,
                        sequence=np.asarray(seq),indices=idx)
    row.update(trace_path=npz.relative_to(R).as_posix(),trace_sha256=sha(npz))
    if a['group']=='whole':
        import route_history
        identity=dict(board=g.get('board'),route_id=g.get('route_id'),version='2026',tier=a['tier'],monitor_sha256=row['monitor_sha256'])
        save(CACHE/(k+'_sections.json'),route_history.matrix(f,seq,cfg,identity))
        if a['name']=='Z1778_118':
            table(B/'phase118'/('trace_'+a['tier']+'.csv'),route_history.profile_118(f,seq,cfg,a['tier'],'2026'))
    cuts=[]
    for i,j in enumerate(indices):
        cur=f[j];m=cur[[1,3,4]];angles=cur[5:8].copy()
        amp=np.sqrt(m)*np.exp(1j*np.deg2rad(angles))
        labels=['fund','x','y']
        cut=dict(task_id=k,board=g.get('board'),route=g.get('route_id'),tier=a['tier'],boundary=i,
            station_um=s[i]-z0,sample_um=cur[0]-z0,station_error_um=cur[0]-s[i],window=cur[2],
            next_kx=seq[i][1] if i<len(seq) else 0.,next_ky=seq[i][2] if i<len(seq) else 0.,
            final_guide=float(m.sum()),out_of_three=float(cur[2]-m.sum()))
        for index,label in enumerate(labels):
            cut.update({label+'_power':m[index],label+'_phase_deg':angles[index],label+'_re':amp[index].real,
                  label+'_im':amp[index].imag,label+'_phase_usable':bool(m[index]>=1e-8)})
        cuts.append(cut)
    return cuts
def reduce_native(k,d,m,a,ref):
    row=dashboard(k,d,m,a)
    basis_dir=R/a['details']['reference_basis_dir'] if a.get('details',{}).get('reference_basis_dir') else P/'jobs/v_even'
    if pb.BASIS!=basis_dir:
        assert basis_dir.resolve().is_relative_to(R)
        assert all(sha(basis_dir/file)==h for file,h in a['basis_sha256'].items())
        pb.ortho_projector.cache_clear()
        pb.BASIS=basis_dir
    cfg=a['settings']
    f,z=spot(d,a);row.update(z);cuts=[]
    if a['ref']:
        # Rulers remain diagnostic even when a weak numerical reference loss cancels in a ratio.
        row['reference_drift_db']=float(-10*np.log10(row['end_fund']/row['input_fund']))
        if a['group']=='vertical':
            point=vert_proj(d/'out.fld',0)
        else:
            point=pb.project(d/pb.field_name(d))
        assert abs(point['z_file_um']-row['z_end_um'])<.15
        row.update(point)
        if 'height_um' in cfg:row['height_um']=cfg['height_um']
        row['status']='PARTIALLY_VALIDATED'
        row['reason']='直导参考测量，保留自身数值漂移。'
    elif a['group']=='threads':
        row['status']='PARTIALLY_VALIDATED'
        row['reason']='同输入多线程性能对照。'
    else:
        assert ref
        dr,mr=ref;b=load(dr/'case.json')
        assert b['ref'] and b['basis_sha256']==a['basis_sha256']
        assert m['argv'][0].lower()==mr['argv'][0].lower()
        assert mr['outputs']['out.mon']==sha(dr/'out.mon')
        row.update(ref_path=dr.relative_to(R).as_posix(),reference_sha256=mr['outputs']['out.mon'])
        if row.get('carrier_receipt_checked'):
            from repair_kbar import receipt
            rv=receipt(dr/'out.run',cfg['kbar_neff'])
            assert rv['reference_k_read']==row['reference_k_read']
            assert rv['receipt_sha']==mr['outputs']['out.run']
            row.update(ref_receipt_sha=rv['receipt_sha'])
        if a['group']=='vertical':
            row.update(lab_pair(d,a,dr,b,f))
        else:
            for key in ('dx','dz','bc','pad','order','wa_solve','vector','pol','shift','core_side_um','kbar_neff','kbar_dynamic'):
                assert b['settings'].get(key)==cfg.get(key),(k,key)
            assert abs(b['settings'].get('pml_width_x',b['settings'].get('pml_width_um',0))-cfg.get('pml_width_x',cfg.get('pml_width_um',0)))<1e-8
            output_lead=a.get('details',{}).get('output_lead_um',cfg.get('lead',100))
            row.update(pb.compare(d,dr,output_lead,cfg['length_um'],cfg['dz']))
            row['length_mm']=(cfg['length_um']-cfg.get('lead',100)-output_lead)*.001
            row['propagation_db']=row['length_mm']*.005
            if a['group'] in ('whole','width') or (a['group']=='device' and a['name'] in ('6ea50494bf4209ca7a7e','128d3afc96369b0500a8','V450','7a6d4befd1a35f7ebd51')):
                cuts=traces(row,d,a,dr,f)
        err=max(abs(row['normalized_shape_'+s+'_db']) for s in ['fund','guided'])
        span=max(row['monitor_shift_'+s+'_db'] for s in ['fund','guided'])
        row['status']='PARTIALLY_VALIDATED'
        row['reason']='同版直导去嵌并复算出口模态功率。网格链另见汇总。'
        if max(err,span)>.005:
            row.update(status='UNCONVERGED',reason='出口投影差或监视面极差超过0.005 dB。')
    if max(row['peak_window']-1,row['max_power_excess'])>.0005:
        row.update(status='UNCONVERGED',reason='线性功率检查超出0.0005。')
    if a['group'] in ('tail','handoff','transfer610','fixed_mix','efmix'):
        if not a['ref']:assert b['details']['incident_sha256']==a['details']['incident_sha256']
        if abs(row['mixed_phase_error_deg'])>.5 or row['mixed_power_error']>.0005:
            row.update(status='UNCONVERGED',reason='混模输入相位或功率超出预定义的 0.5°、0.0005 复现筛选值。')
        if a['group']=='transfer610' and (abs(row['x_phase_error_deg'])>.5 or
              any(abs(row['target_'+k.lower()+'_power_error'])>max(1e-7,.01*a['details']['target_odd'+k]) for k in ('X','Y'))):
            row.update(status='UNCONVERGED',reason='610 尾段复场的 X 相位或奇模相对功率复现偏差过大。')
    if a['group']=='efmix':
        protocol=B/'modal_pose/native/protocol.json'
        assert a['details']['protocol_sha']==sha(protocol)
        launched=load(protocol)
        assert m['inputs']['incident.dat']==a['details']['incident_sha256']
        assert sha(R/a['details']['source'])==m['inputs']['incident.dat']
        assert abs(f[0,3])<1.e-7
        if abs(row['mixed_phase_error_deg'])>launched['input_phase_deg'] or row['mixed_power_error']>launched['input_power_tolerance']:
            row.update(status='UNCONVERGED',reason='合成 Y 奇模输入未达到独立预报中固定的功率或相位要求。')
        row.update(launch_profile=a['details']['trial'],source_vector_sha=m['inputs']['incident.dat'])
    if a['group']=='fixed_mix' and a['name'].startswith('r'):
        row.update(reason='原始符号参考波数两次请求输出完全相同。仅作设置未生效的负对照。',carrier_receipt_checked=False)
    if a['group']=='fixed_mix' and a['name'].startswith('probe_'):
        row.update(reason='参考波数输入方法对照。实际值见 kbar/probe/observations.csv。')
    return row,cuts
def simple(x):
    return {k:(v.item() if hasattr(v,'item') else v) for k,v in x.items()}
def waiting_on_reference(items,measured):
    """Audit finished devices now, never consume a straight still being written."""
    complete={q['id'] for q in measured}
    rows=[]
    for k,(d,m) in items.items():
        if not k.startswith('bpm_') or k in complete or not (d/'case.json').is_file():continue
        a=load(d/'case.json')
        if not a['reference'] or a['reference'] in complete:continue
        f=CACHE/(k+'_unpaired.json')
        try:
            if f.exists() and load(f)['monitor_sha256']==m['outputs']['out.mon']:
                q=load(f)
            else:
                if 'np' not in globals():load_np()
                info=dashboard(k,d,m,a)
                _,raw=spot(d,a)
                q=simple(dict(**info,**raw,deembedded=False))
                save(f,q)
            row={v:q[v] for v in ('id','reference','group','tier','rows','z_end_um','peak_window','max_power_excess',
                   'input_fund','end_fund','end_guided','end_window','monitor_sha256','field_sha256')}
            row.update(status='PARTIALLY_VALIDATED',pairing='AWAIT_REFERENCE',reason='已复核输入与原始功率。参考作业完成复核后再去嵌。',path=f.relative_to(R).as_posix())
        except Exception as err:
            row=dict(id=k,reference=a['reference'],status='UNRESOLVED',reason=repr(err)[:240])
            (CACHE/(k+'_unpaired_error.txt')).write_text(traceback.format_exc(),encoding='utf-8')
        rows.append(row)
    table(P/'waiting_reference.csv',rows,None if rows else ['id','reference','status','reason'])
    return rows
def collect_native(items,prev,budget):
    out=[q for q in prev if not (
       (q['group']=='fixed_mix' and q['name'].startswith(('r','probe_')) and q['reason']=='直导参考测量，保留自身数值漂移。') or
       (q['group'] in ('fixed_mix','fixed05') and q['name'].startswith('decimal_') and not q.get('receipt_sha')))]
    stale=len(out)<len(prev)
    seen={x['id'] for x in out}
    errors=[];cut=[];t=time.monotonic()
    pending=[]
    for k,(d,m) in items.items():
        if k in seen or not k.startswith('bpm_'):continue
        if not (d/'case.json').exists():continue
        a=load(d/'case.json')
        if a['reference'] and a['reference'] not in items:continue
        pending.append((k,d,m,a))
    # A finished device may predate its longer common straight. Validate rulers
    # first so an interrupted round never leaves a paired record without a ruler.
    for k,d,m,a in sorted(pending,key=lambda item:bool(item[3]['reference'])):
        if a['reference'] and a['reference'] not in seen:continue
        if time.monotonic()-t>budget:break
        try:
            if 'np' not in globals():load_np()
            row,cs=reduce_native(k,d,m,a,items.get(a['reference']))
            entry=simple(row)
            save(CACHE/(k+'.json'),entry)
            out.append(entry);cut.extend(cs);seen.add(k)
        except Exception as e:
            errors.append(dict(id=k,status='UNRESOLVED',reason='复核未通过，详查诊断。'+repr(e)[:160],
              evidence=(CACHE/(k+'_error.txt')).relative_to(R).as_posix()))
            (CACHE/(k+'_error.txt')).write_text(traceback.format_exc(),encoding='utf-8')
    if 'pb' in globals() and pb.BASIS!=P/'jobs/v_even':
        pb.ortho_projector.cache_clear()
        pb.BASIS=P/'jobs/v_even'
    if cut:
        f=B/'interface_complex.csv'
        covered={x['task_id'] for x in cut}
        table(f,[x for x in read_old(f) if x['task_id'] not in covered]+cut)
    if stale or errors or len(out)>len(prev):
        table(P/'postprocess_errors.csv',errors,['id','status','reason','evidence'])
        table(P/'native_2026.csv',out)
        science=[dict(id=r['id'],status=r['status'],evidence=(CACHE/(r['id']+'.json')).relative_to(R).as_posix(),reason=r['reason']) for r in out]
        table(P/'native.science.csv',science+errors)
    return out
def main():
    lock=(CACHE/'reading.lock').open('a+b');lock.seek(0)
    try:msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
    except OSError:print('Already reducing data');return
    try:
        items=done()
        if (P/'inflight.py').exists():
            import inflight
            inflight.update()
            if (P/'workload_review.py').exists():
                import workload_review
                workload_review.update()
        keep=read_old(P/'numeric_observations.csv')
        measurements=collect_numeric(items,keep)
        before=read_old(P/'native_2026.csv')
        values=collect_native(items,before,70 if '--incremental' in sys.argv else float('inf'))
        waiting=waiting_on_reference(items,values)
        external=[k for k in items if not k.startswith(('bpm_','bnum_'))]
        snapshot=CACHE/'auxiliary_ledger.json'
        if len(before)!=len(values) or len(keep)!=len(measurements) or '--incremental' not in sys.argv or not snapshot.exists() or load(snapshot)!=external:
            if (P/'aggregate.py').exists():
                sys.path.insert(0,str(P))
                import aggregate
                aggregate.update(items)
                save(snapshot,external)
        if (P/'material_catalog.py').is_file():
            import material_catalog
            material_catalog.update()
        print('reviewed',len(values),'BeamPROP tasks and',len(measurements),'FFT readouts,',len(waiting),'pending reference')
    finally:
        lock.close()
if __name__=='__main__':main()
