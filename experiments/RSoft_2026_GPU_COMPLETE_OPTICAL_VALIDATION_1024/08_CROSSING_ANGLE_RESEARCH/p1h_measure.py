"""Independent reductions of the frozen H, P1 and P2 protocols for both solver generations.
P1 uses fractional windows. H uses two disjoint eight-period physical intervals. P2
uses the last four separated planes. No result is converted to absolute crosstalk.
"""
import os,sys
from pathlib import Path
A=Path(__file__).resolve().parent;X=A/'reconstructed';ROOT=A.parent
sys.path.insert(0,str(ROOT/'00_HISTORICAL_AUDIT'))
from audit_common import *
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
import numpy as np
HC=P/'H_crossing_loss_convergence'
def commit(path,data):
    path=Path(path).resolve()
    assert path.is_relative_to(X)or path.parent==A and path.name.startswith('p1h')
    path.parent.mkdir(exist_ok=True,parents=True)
    temporary=path.with_suffix('.tmp'+str(os.getpid()))
    if isinstance(data,str):data=data.encode('utf-8')
    temporary.write_bytes(data)
    for n in range(10):
        try:temporary.replace(path);break
        except PermissionError:
            if n==9:raise
            import time
            time.sleep(.1)
def save(path,obj):commit(path,json.dumps(fmt(obj),ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def output(path,records,columns=None):
    records=list(records);s=io.StringIO()
    writer=csv.DictWriter(s,columns or list(dict.fromkeys(k for r in records for k in r)),lineterminator='\n')
    writer.writeheader()
    for r in records:writer.writerow({k:flat(v)for k,v in fmt(r).items()})
    commit(path,s.getvalue().encode('utf-8-sig'))
def db(v):return 10*math.log10(float(v)) if v is not None and v>0 else None
def loss(p,c):return -db(p/c) if p is not None and c is not None and min(p,c)>0 else None
def ratio(p,i):return float(p/i)if i>0 else None
def delta(x,y):return float(x-y)if x is not None and y is not None else None
def span(x):return float(max(x)-min(x)) if len(x)>=2 and None not in x else None
def fmt(v):
    if isinstance(v,np.generic):return v.item()
    if isinstance(v,dict):return {k:fmt(x)for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [fmt(x)for x in v]
    if isinstance(v,Path):return str(v)
    return v
def base(pair,version):
    return dict(version=version,family=pair['family'],case_id=pair['case_id'],angle_deg=float(pair['angle_deg']),grid_um=float(pair['grid_um']),
         scope=pair['scope'],engine=pair['engine'],control_id=pair['control'],pair_id=pair['pair'])
def attrs(text):return dict(re.findall(r'(?m)^[ \t]*([\w.]+)\s*=\s*([^\r\n]+)',text))
def monitor_names(raw):
    return [(int(i),attrs(t))for i,t in re.findall(r'(?m)^time_monitor[ \t]+(\d+)([\s\S]*?)end time_monitor',raw)]
def log_metadata(text):
    m=re.search(r'NX=\s*(\d+) NY=\s*(\d+) NZ=\s*(\d+), NT=\s*(\d+)',text)
    dt=re.search(r'Auto Time Step = ([0-9.eE+-]+)',text)
    l=re.search(r'Stability Limit = ([0-9.eE+-]+)',text)
    ex=re.search(r'Actual Computation Time = ([0-9.eE+-]+)\s+(\w+)',text)
    return dict(grid_count=list(map(int,m.groups())) if m else None,dt_auto=float(dt[1])if dt else None,
        stability_limit=float(l[1]) if l else None,actual_compute=ex[0] if ex else None,
        gpu_enabled='Using GPU Enabled Code' in text,device0='GPU Device=0' in text,
        warnings=[s.strip()[:240] for s in text.splitlines() if re.search(r'(?i)\b(warning|error|fatal|invalid)\b',s)][:12])
def trace(path,skip):
    with path.open(encoding='ascii')as f:
        headers=[f.readline().split(':',1)[1].split()for _ in range(skip)]
        arr=np.loadtxt(f,ndmin=2)
    assert len(arr)>1 and np.isfinite(arr).all() and np.all(np.diff(arr[:,0])>0),path
    return headers,arr
def eight(t,v,step):
    stop=float(t[-1])-step*8*1.31
    start=stop-8*1.31
    assert start>t[0] and stop<=t[-1]
    knots=np.r_[start,t[(t>start)&(t<stop)],stop]
    z=np.interp(knots,t,v)
    # Trapezoidal integration at the interpolated physical endpoints.
    return float(np.dot(np.diff(knots),z[1:]+z[:-1])*.5/(stop-start))
def read_role(folder,row,gpu_check=False):
    source=(folder/'design.ind').read_text(encoding='ascii')
    log=(folder/'log.txt').read_text(errors='replace')
    meta=log_metadata(log)
    fw=row['engine']=='fullwave'
    out=folder/('out.tmn'if fw else'out.mon')
    data=trace(out,3 if fw else 5)
    names,m=data
    t=m[:,0];meta.update(n_samples=len(m),end_coordinate=float(t[-1]),first_coordinate=float(t[0]),
           measured_monitor_interval=float(np.median(np.diff(t))),input_sha256=sha(folder/'design.ind'),
           output_sha256=sha(out),log_sha256=sha(folder/'log.txt'),header_sha256=uid(names),axis_sha256=sha(np.ascontiguousarray(t).tobytes()))
    if not fw:
        assert names[0]==list('1234567') and names[1]==['1','0','1','1','2','2','2'] and m.shape[1]==8
        assert names[2]==['FILE_POWER','TOTAL_POWER']+['FILE_POWER']*5 and t[0]==0 and min(m[0,[1,3,4]])>=0 and sum(m[0,[1,3,4]])>0
        files=re.findall(r'(?m)^\s*monitor_file\s*=\s*(basis\d.dat)\s*$',source)
        assert files==['basis0.dat','basis1.dat','basis2.dat']*2,files
        z=float(row['z_um']);dz=float(row['dz_um'])
        interval=float(row.get('monitor_step_size')or 4)
        meta.update(step_um=dz,expected_length_um=z,reached_terminal_window=t[-1]>=z-interval-dz,
               launch_fund=m[0,1],launch_oblique_relative=ratio(m[0,5],m[0,1]),max_window=m[:,2].max(),end_window=m[-1,2])
        return fmt(dict(meta=meta,monitor=m.tolist()))
    if gpu_check:assert meta['device0']and meta['gpu_enabled']and meta['actual_compute']
    ids,masks,cindex=[list(map(int,v))for v in names]
    configured=monitor_names(source);assert len(configured)==len(ids)==len(masks)==len(cindex)==int(row['monitor_count'])==m.shape[1]-1
    assert ids==list(range(1,len(ids)+1)) and len(t)>100
    assert masks==[int(u['monitoroutputmask'])for _,u in configured]
    stop=float(row['stop_ct_um'])
    assert abs(t[-1]-stop)<max(.7,meta['measured_monitor_interval']*2.1)
    dt=meta['dt_auto'];requested=float(row.get('dt_requested')or 0)
    if dt is None and requested and meta['grid_count'] and abs(meta['grid_count'][-1]*requested-stop)<requested*1.01:dt=requested
    meta.update(stop_ct=stop,observed_dt_ct_um=dt,requested_dt_ct_um=requested,n_monitors=len(ids),
            cindex_offset_set=sorted({j-i for j,(i,q)in zip(cindex,configured)}))
    assert meta['cindex_offset_set']==[0]
    powers={};locations={}
    for k,(u,mask)in enumerate(zip(configured,masks),1):
        assert mask in (128,1024)
        a=m[:,k];v=np.sign(a)*a*a if mask==128 else a*a
        if row['family']=='H':
            av=[eight(t,v,j)for j in [0,1]]
        else:
            av=[v[t>=.82*t[-1]].mean(),v[(t>=.65*t[-1])&(t<.82*t[-1])].mean()]
        powers[str(k)]=av
        cfg=u[1]
        locations[str(k)]=dict(position=[float(cfg.get('begin.x',0)),float(cfg['begin.z'])],angle=float(cfg.get('phi',0)),width=float(cfg['begin.width']),
           mask=mask,mode_file=cfg.get('monitor_file'),component=cindex[k-1])
    return fmt(dict(meta=meta,powers=powers,loc=locations))
def paired_valid(c,p,archived=False):
    for k in ('axis_sha256','n_samples','grid_count','measured_monitor_interval','observed_dt_ct_um'):
        if archived and k=='grid_count'and (c['meta'].get(k)is None or p['meta'].get(k)is None):continue
        assert c['meta'].get(k)==p['meta'].get(k),(k,c['meta'].get(k),p['meta'].get(k))
    if 'loc'in p:
        # CIndex counts the extra device segment. Validate each against its own input,
        # then compare physical monitor coordinates and definitions by ordinal.
        assert c['loc'].keys()==p['loc'].keys()
        for i,a in c['loc'].items():
            b=p['loc'][i]
            assert b['component']-a['component'] in (0,1)
            assert all(a[k]==b[k] for k in a if k!='component')
    else:assert c['meta']['header_sha256']==p['meta']['header_sha256']
def h_fwd(item,reference,p,c):
    cfg=jread(Path(reference['raw_dir'])/'case.json')
    mapping={q['component']:j for j,q in p['loc'].items()}
    assert set(mapping)==set(cfg['monitors'].values()),(mapping,cfg['monitors'])
    data=[]
    for kind in ('flux','fund_overlap','ey_file_overlap'):
        if kind+'_-9'not in cfg['monitors']:continue
        k=mapping[cfg['monitors'][kind+'_-9']]
        assert p['loc'][k]['mask']==(128 if kind=='flux'else 1024)
        for port in (9,11):
            j=mapping[cfg['monitors'][kind+'_'+str(port)]]
            assert p['loc'][j]['mask']==p['loc'][k]['mask']
            assert abs(p['loc'][j]['position'][1]-port)<1e-8
            ang=math.radians(item['angle_deg'])
            clear=min(abs(math.sin(ang)*p['loc'][idx]['position'][1])-3.5-.5*p['loc'][idx]['width']*abs(math.cos(ang))for idx in (k,j))
            for age in (0,1):
                pin,po,cin,co=[x['powers'][idx][age] for x,idx in ((p,k),(p,j),(c,k),(c,j))]
                il=loss(ratio(po,pin),ratio(co,cin));out_only=loss(po,co)
                stop=p['meta']['end_coordinate']-8*1.31*age
                accepted=min(pin,cin)>=.01 and il is not None
                data.append(dict(**item,port='P2',observable=kind,port_z_um=port,window_age=age,
                   window_begin_ct_um=stop-8*1.31,window_end_ct_um=stop,
                   cross_input_power=pin,cross_output_power=po,straight_input_power=cin,straight_output_power=co,
                   excess_il_db=il,output_only_excess_il_db=out_only,raw_in=pin,raw_out=po,other_core_clearance_um=clear,
                   incident_readout_gate='pass'if accepted else 'weak_below_0.01',stop_time_um=float(cfg['stop_time_um']),
                   pml_um=float(cfg['pml_um']),half=cfg['half'],dt_requested=cfg['dt_requested'],
                   actual_dt_ct_um=p['meta']['observed_dt_ct_um'],trace_interval_ct_um=p['meta']['measured_monitor_interval'],
                   status='PARTIALLY_VALIDATED'if accepted and clear>0 and cfg['dt_requested']else'UNRESOLVED',
                   absolute_power_calibrated=False,absolute_xt_db=None))
    return data
def p1_fwd(item,p,c):
    def power(data,idx):return np.sum([data['powers'][str(i)]for i in idx],axis=0)
    out=[]
    def emit(port,kind,nominal,keys,ref):
        i=keys[0];q=p['loc'][str(i)];r=math.hypot(*q['position'])
        assert abs(r-nominal)<1e-7
        ang=math.radians(item['angle_deg'])
        clearance=r*math.sin(ang)-.5*q['width']*abs(math.cos(ang))-3.5
        dp=power(p,ref);dc=power(c,ref)
        sp=power(p,keys);sc=power(c,keys)
        vals=[ratio(x,y)for x,y in zip(sp,dp)];blanks=[ratio(x,y)for x,y in zip(sc,dc)]
        low=float(min(*dp,*dc))
        state='UNRESOLVED';il=il1=threshold=margin=cond=threshold_db=drift=candidate=None
        legacy='invalid_incident'
        if all(x is not None for x in vals+blanks):
            if port=='P2':
                il,il1=[loss(*q)for q in zip(vals,blanks)]
                drift=abs(il-il1)if il is not None and il1 is not None else None
                if low>=.01 and il is not None:legacy='relative_candidate'
                if legacy=='relative_candidate'and clearance>0 and drift is not None:
                    state='PARTIALLY_VALIDATED' if drift<=.005 else 'UNCONVERGED'
            elif kind!='flux':
                threshold=max(blanks[0],abs(delta(*vals)),abs(delta(*blanks)))
                if low>=.01:
                    legacy='resolved_in_configuration' if threshold>0 and vals[0]>=10*threshold else 'below_resolution'
                    threshold_db=db(10*threshold)
                    if threshold>0 and vals[0]>0:margin=db(vals[0]/threshold)
                    if legacy=='resolved_in_configuration':
                        candidate=db(vals[0])
                        if clearance>0 and port in ('P3','P4'):
                            cond=candidate;state='PARTIALLY_VALIDATED'
            else:legacy='signed_flux_diagnostic'
        out.append(dict(**item,port=port,observable=kind,port_z_um=nominal,window_age=0,monitor_ids=keys,incident_ids=ref,
           x_um=q['position'][0],z_um=q['position'][1],angle_of_monitor_deg=q['angle'],other_core_clearance_um=clearance,
           incident_min=low,cross_input_power=dp[0],cross_output_power=sp[0],straight_input_power=dc[0],straight_output_power=sc[0],
           cross_ratio=vals[0],straight_ratio=blanks[0],prev_cross_ratio=vals[1],prev_straight_ratio=blanks[1],
           excess_il_db=il,previous_excess_il_db=il1,window_change_db=drift,raw_floor=threshold,
           detection_line_db=threshold_db,margin_db=margin,historical_aperture_candidate_db=candidate,
           screened_relative_xt_db=cond,status=state,legacy_gate=legacy,absolute_power_calibrated=False,absolute_xt_db=None))
    for j,d in enumerate((8,10,12)):
        for port,num in [('P2',1),('P3',3),('P4',5),('P1-',7)]:
            for offset,kind in enumerate(('fund','flux')):
                emit(port,kind,d,[10*j+num+offset],[10*j+9+offset])
    for port,num in [('P2',31),('P3',37),('P4',43),('P1-',55)]:
        emit(port,'guided_relative_only',10,list(range(num,num+6)),list(range(49,55)))
    return out
def bpm(item,row,p,c):
    p,c=[np.asarray(v['monitor'])for v in (p,c)]
    ang=math.radians(item['angle_deg']);length=52/math.tan(ang);dz=float(row['dz_um'])
    assert math.isclose(float(row['z_um']),length,rel_tol=1e-9)
    separation=p[:,0]*math.tan(ang)-26.
    near=np.flatnonzero(separation>=20.)[-4:]
    if item['family']=='H':assert len(near)and near[-1]==len(p)-1
    assert len(near)>0
    end=near[-1]
    incident_valid=(min(p[0,1],c[0,1])>=.99 and abs(p[0,1]-c[0,1])/c[0,1]<=1e-5 and
              abs(p[0,5])/p[0,1]<=1e-6 and p[end,0]>=length-float(row.get('monitor_step_size')or 4)-dz)
    out=[]
    for scope,n in (('fund',1),('guided_scalar_three',3)):
        def extract(m,cols):return m[np.ix_(near,cols[:n])].sum(axis=1)/m[0,1]
        pt,ct=extract(p,[1,3,4]),extract(c,[1,3,4]);px,cx=extract(p,[5,6,7]),extract(c,[5,6,7])
        il=[loss(*z)for z in zip(pt,ct)]
        drift=span(il);side_drift=span(list(px));blank_drift=span(list(cx))
        floor=max(cx[-1],side_drift) if side_drift is not None else None
        strict=max(max(cx),side_drift,blank_drift) if floor is not None else None
        visible=bool(floor is not None and floor>0 and px[-1]>=10*floor)
        legacy='candidate_above_background'if visible else'insufficient_tail'if floor is None else'conditional_floor'
        strict_margin=db(px[-1]/strict) if strict is not None and strict>0 else None
        readable=bool(incident_valid and strict_margin is not None and strict_margin>=10)
        ilstatus='UNRESOLVED'if not incident_valid or il[-1] is None or drift is None else 'UNCONVERGED'if drift>.005 else 'PARTIALLY_VALIDATED'
        through_count=p[np.ix_(near,[1,3,4])].sum(axis=1)
        side_count=p[np.ix_(near,[5,6,7])].sum(axis=1)
        # Tilted projection and total-window observables are not a unitary basis.
        params=dict(**item,observable=scope,port_z_um=p[end,0],window_age=0,
              step_um=dz,pad_um=float(row['y_um'])/2,pade_order=int(float(row['pade_order'])),
              separation_um=separation[end],tail_count=len(near),tail_z_um=p[near,0].tolist(),
              input_oblique_relative=p[0,5]/p[0,1],incident_guard=incident_valid,
              cross_input_power=p[0,1],straight_input_power=c[0,1],
              cross_window_total=p[end,2],straight_window_total=c[end,2],
              cross_projected_six_over_window=(through_count[-1]+side_count[-1])/p[end,2]if p[end,2]>0 else None,
              cross_p2_modes=(p[end,[1,3,4]]/p[0,1]).tolist(),cross_p3_modes=(p[end,[5,6,7]]/p[0,1]).tolist(),
              P4='unavailable_forward_BPM',P1_minus='unavailable_forward_BPM',absolute_power_calibrated=False,absolute_xt_db=None)
        out.append(dict(**params,port='P2',cross_output_power=pt[-1]*p[0,1],straight_output_power=ct[-1]*c[0,1],
              excess_il_db=il[-1],tail_span_db=drift,tail_il_db=il,status=ilstatus))
        out.append(dict(**params,port='P3',cross_output_power=px[-1]*p[0,1],straight_output_power=cx[-1]*c[0,1],
              cross_ratio=px[-1],straight_ratio=cx[-1],tail_power=px.tolist(),blank_power=cx.tolist(),tail_power_span=side_drift,
              raw_floor=floor,legacy_gate=legacy,strict_floor=strict,margin_db=strict_margin,
              raw_relative_db=db(px[-1]),detection_line_db=db(10*strict) if strict is not None else None,
              screened_relative_xt_db=db(px[-1])if readable else None,status='PARTIALLY_VALIDATED'if readable else'UNRESOLVED'))
    return out
def read_pair(pair,row,control,device,version='2026'):
    paired_valid(control,device,archived=version=='2020.03')
    item=base(pair,version)
    if pair['engine']=='beamprop':result=bpm(item,row,device,control)
    elif pair['family']=='H':result=h_fwd(item,row,device,control)
    else:result=p1_fwd(item,device,control)
    return fmt(result)
