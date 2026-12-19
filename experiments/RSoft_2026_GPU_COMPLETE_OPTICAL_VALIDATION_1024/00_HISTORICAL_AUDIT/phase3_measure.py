"""Read paused-Phase3 archive controls and corrected-source 2026 results.
Each case writes only its own pair receipts. No application is launched here.
"""
from audit_common import *
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
A=next(D.parent.glob('08_*'));OUT=D/'legacy_phase3';T=PHASES[3]
sys.path.insert(0,str(A))
from p1h_measure import read_role,paired_valid,trace,db,loss,ratio,fmt
def output(path,records):cwrite(path.relative_to(D).as_posix(),records)
def save(path,obj):jwrite(path.relative_to(D).as_posix(),fmt(obj))
def approval(r):
    p=D.parent/r['cwd'];receipt=jread(p/'task.json')
    assert receipt['id']==r['task']and receipt['state']=='COMPLETED' and receipt['rc']==0 and not receipt['missing']
    expected=receipt['inputs']
    assert sha(p/'design.ind')==expected['design.ind']==r['input_2026_sha']
    auxiliary={k:sha(p/k) for k in expected if re.fullmatch(r'mode_..\.m\d\d|basis\d.dat',k)}
    assert all(expected[k]==v for k,v in auxiliary.items()) and uid(auxiliary)==r['aux_sha']
    for name in receipt['expects']:assert sha(p/name)==receipt['outputs'][name]
    return dict(id=r['task'],elapsed=receipt['elapsed'],sha256=sha(p/'task.json'),source=r['cwd'],input_sha=r['input_2026_sha'],
       measured_sha={k:v for k,v in receipt['outputs'].items() if k in ('out.mon','out.fld','out.tmn','log.txt','out.txt')})
def fw(r,path,current):
    opt=json.loads(r['options'])
    meta=dict(engine='fullwave',family='Phase3',stop_ct_um=opt['stop'],dt_requested=opt['dt'],
              monitor_count=10*len(opt['ports'])+(30 if opt['ortho']else 18))
    resp=read_role(path,meta,gpu_check=current)
    if current:
        assert resp['meta']['gpu_enabled']and resp['meta']['device0']and resp['meta']['grid_count']
        text=(path/'design.ind').read_text(encoding='ascii')
        assert len(re.findall(r'(?m)^\s*launch_position_z\s*=',text))==2
    return resp
def fw_pair(label,ctrl,actual,c,p,version='2026'):
    paired_valid(c,p,archived=version!='2026')
    opts=json.loads(actual['options']);planes=opts['ports'];n=len(planes)
    m=len(p['loc']);angle=float(opts['angles'][0]);center=n//2
    assert m==10*n+(30 if opts['ortho']else 18)
    def ports(raw,keys):return [sum(raw['powers'][str(i)][j]for i in keys) for j in range(2)]
    report=[]
    def evaluate(port,d,keys,refs,kind):
        loc=p['loc'][str(keys[0])];x,z=loc['position']
        assert abs(math.hypot(x,z)-d)<1.e-6
        assert all(p['loc'][str(i)]['position']==loc['position']for i in keys)
        assert all(p['loc'][str(i)]['mask']==(128 if kind=='flux'else 1024)for i in keys+refs)
        incident=ports(p,refs);inc_blank=ports(c,refs);out=ports(p,keys);blank=ports(c,keys)
        qp=[ratio(a,b)for a,b in zip(out,incident)];qr=[ratio(a,b)for a,b in zip(blank,inc_blank)]
        authority='UNRESOLVED';threshold=margin=xt=il=delta=prev=None
        overlap=d*math.sin(math.radians(angle))-3.5-.5*loc['width']*abs(math.cos(math.radians(angle)))
        low=min(incident+inc_blank)
        if None not in qp+qr:
            if port=='P2':
                il=loss(qp[0],qr[0]);prev=loss(qp[1],qr[1])
                delta=abs(il-prev) if None not in (il,prev) else None
                if low>=.01 and overlap>0 and delta is not None:authority='PARTIALLY_VALIDATED'if delta<=.005 else'UNCONVERGED'
            elif kind!='flux':
                threshold=max(qr[0],qr[1],abs(qp[0]-qp[1]),abs(qr[0]-qr[1]))
                if threshold>0:
                    margin=db(qp[0]/threshold)
                    if margin is not None and margin>=10 and low>=.01 and overlap>0 and port in ('P3','P4'):
                        xt=db(qp[0]);authority='PARTIALLY_VALIDATED'
        report.append(dict(case_label=label,version=version,angle_deg=angle,grid_um=float(actual['grid_um']),stop_ct_um=opts['stop'],
          scope=kind,port=port,distance_um=d,x_um=x,z_um=z,phi_deg=loc['angle'],width_um=loc['width'],clearance_um=overlap,
          monitor_indices=keys,reference_indices=refs,incident_min=low,incident_power=incident[0],reference_incident=inc_blank[0],
          direct_raw_output=out[0],blank_raw_output=blank[0],normalized_direct=qp[0],normalized_blank=qr[0],
          previous_normalized_direct=qp[1],previous_normalized_blank=qr[1],through_il_db=il,previous_il_db=prev,
          temporal_change_db=delta,conservative_floor=threshold,margin_db=margin,
          conditional_scalar_ratio_db=xt,absolute_xt_db=None,absolute_vector_verified=False,source_scope='GL'if version=='2026'else'L',
          status=authority))
    for j,d in enumerate(planes):
        for name,num in [('P2',1),('P3',3),('P4',5),('P1-',7)]:
            for a,obs in enumerate(('fund','flux')):evaluate(name,d,[10*j+num+a],[10*j+9+a],obs)
    for i,name in enumerate(('P2','P3','P4')):
        keys=list(range(10*n+6*i+1,10*n+6*i+7))
        refs=[10*center+9];evaluate(name,planes[center],keys,refs,'six_relative_to_fund')
        if opts['ortho']:
            evaluate(name,planes[center],keys,list(range(10*n+19,10*n+25)),'six_relative_to_six')
    if opts['ortho']:evaluate('P1-',planes[center],list(range(10*n+25,10*n+31)),list(range(10*n+19,10*n+25)),'six_relative_to_six')
    row=next(t for t in report if t['port']=='P2'and t['scope']=='fund'and t['distance_um']==planes[center])
    valid=[t for t in report if t['port']=='P2'and t['scope']=='fund'and t['clearance_um']>0 and t['incident_min']>=.01 and t['through_il_db']is not None]
    span=float(np.ptp([t['through_il_db']for t in valid]))if len(valid)>1 else None
    verdict=row['status']
    if span is not None and span>.005:verdict='UNCONVERGED'
    meta=dict(verdict=verdict,central_IL_db=row['through_il_db'],central_plane_um=planes[center],central_port_status=row['status'],
       all_planes=len(planes),valid_planes=len(valid),valid_station_span_db=span,control_meta=c['meta'],device_meta=p['meta'],
       caveat='Relative scope. Signed flux is a diagnostic. Six overlap channels do not establish vector orthogonality or absolute power calibration.')
    return meta,report
def field(path):
    with open(path,'rt',encoding='ascii')as f:
        f.readline();f.readline();a=f.readline().split();b=f.readline().split()
        nx=int(a[0]);ny=int(b[0]);kind=a[4];z=float(a[3])
        x=np.linspace(float(a[1]),float(a[2]),nx);y=np.linspace(float(b[1]),float(b[2]),ny)
        raw=np.loadtxt(f).reshape(nx,ny,-1).transpose(1,0,2)
    if 'AMP_PHASE'in kind:v=raw[...,0]*np.exp(1j*np.deg2rad(raw[...,1]))
    elif 'REAL_IMAG'in kind:v=raw[...,0]+1j*raw[...,1]
    else:v=raw[...,0]
    assert np.isfinite(v).all()
    return x,y,v,z
def bpm(folder,h):
    from scipy.interpolate import RegularGridInterpolator
    header,m=trace(folder/'out.mon',5)
    assert header[0]==list('1234') and header[1]==['1','0','1','1']
    assert header[2]==['FILE_POWER','TOTAL_POWER','FILE_POWER','FILE_POWER']and m[0,0]==0
    x,y,w,z=field(folder/'out.fld')
    cell=(x[1]-x[0])*(y[1]-y[0]);window=float(np.vdot(w,w).real*cell)
    modes=[]
    for i in range(3):
        sx,sy,b,_=field(folder/f'basis{i}.dat')
        if i==0:
            ix=np.flatnonzero((x-h>=sx[0])&(x-h<=sx[-1]));iy=np.flatnonzero((y>=sy[0])&(y<=sy[-1]))
            xx,yy=np.meshgrid(x[ix]-h,y[iy]);part=w[np.ix_(iy,ix)].ravel()
        else:assert np.array_equal(x0,sx)and np.array_equal(y0,sy)
        modes.append(RegularGridInterpolator((sy,sx),b,bounds_error=False,fill_value=0)((yy,xx)).ravel())
        x0,y0=sx,sy
    E=np.asarray(modes);G=E.conj()@E.T*cell
    v,Q=np.linalg.eigh(G)
    assert min(v)>.9
    ortho=(Q/np.sqrt(v))@Q.conj().T@E
    a=abs(ortho.conj()@part*cell)**2
    assert sum(a)<=window+1.e-6
    raw=m[-1,[1,3,4]]
    return dict(entrance_target=m[0,1]/m[0,2],entrance_odd=(m[0,3]+m[0,4])/m[0,2],
        projection_gram_error=np.max(abs(G-np.eye(3))),window_field=window,field_z_um=z,monitor_z_um=m[-1,0],
        end_gap_um=z-m[-1,0],max_modal_over_window=(m[:,1]+m[:,3]+m[:,4]-m[:,2]).max(),
        fund_projection=a[0],guided_projection=a.sum(),fund=raw[0],guided=raw.sum(),
        monitor_window=m[-1,2],last_samples=m[-4:,:].tolist(),monitor_sha=sha(folder/'out.mon'),field_sha=sha(folder/'out.fld'))
def bpm_pair(label,ctrl,actual,c,p,version='2026'):
    rows0=[]
    for name in ('fund','guided'):
        il=loss(p[name],c[name]);direct=loss(p[name+'_projection'],c[name+'_projection']);delta=direct-il
        strict=min(p['entrance_target'],c['entrance_target'])>=.9995 and max(p['entrance_target'],c['entrance_target'])<=1.0005
        status='PARTIALLY_VALIDATED' if strict and abs(delta)<=.005 else 'UNCONVERGED'if strict else'UNRESOLVED'
        rows0.append(dict(case_label=label,version=version,scope=name,height_um=700,grid_um=float(actual['grid_um']),
           source_scope=actual.get('variant','L'),entrance_bend=p['entrance_target'],entrance_straight=c['entrance_target'],
           strict_source_verified=strict,monitor_L_db=il,field_L_db=direct,field_minus_monitor_db=delta,
           bend_terminal_gap_um=p['end_gap_um'],straight_terminal_gap_um=c['end_gap_um'],
           monitor_balance_error=max(p['max_modal_over_window'],c['max_modal_over_window']),
           max_modal_gram_error=max(p['projection_gram_error'],c['projection_gram_error']),
           terminal_unprojected_bend=p['window_field']-p['guided_projection'],terminal_unprojected_straight=c['window_field']-c['guided_projection'],
           status=status))
    verdict='UNRESOLVED'if not rows0[0]['strict_source_verified'] else 'UNCONVERGED'if any(x['status']=='UNCONVERGED'for x in rows0)else'PARTIALLY_VALIDATED'
    return dict(verdict=verdict,control_meta=c,device_meta=p,geometry='15 mm radius, 700 um S displacement, 100 um leads',
         caveat='Monitor tails and terminal fields can occupy different planes. Their signed difference includes any end-plane sensitivity.'),rows0
def case(label):
    rs={t['role']:t for t in rows(OUT/'role_map_2026.csv')if t['case_label']==label}
    assert len(rs)==2
    ledger=[approval(t)for t in rs.values()]
    if 'control'in rs:
        ctrl,actual=rs['control'],rs['pair']
        c,p=[fw(t,D.parent/t['cwd'],True)for t in (ctrl,actual)]
        meta,data=fw_pair(label,ctrl,actual,c,p)
    else:
        ctrl,actual=rs['straight'],rs['bend']
        c,p=[bpm(D.parent/t['cwd'],height)for t,height in [(ctrl,0),(actual,700)]]
        meta,data=bpm_pair(label,ctrl,actual,c,p)
    d=OUT/'results'/label;output(d/'metrics.csv',fmt(data));save(d/'pair.json',dict(**meta,case_label=label,receipts=ledger,rows=len(data),utc=utc()))
    print('checked',label,len(data),meta['verdict'])
def legacy():
    routes=defaultdict(dict)
    for r in rows(OUT/'unique_roles.csv'):
        if r['engine']!='fullwave' or r['exact_verified_receipts']=='[]':continue
        routes[r['case']][r['role']]=r
    known=cread(T/'02_fullwave_convergence/native_port_metrics.csv')
    measures=[];diff=[];oldbpm=[]
    for label,rs in routes.items():
        if set(rs)!={'control','pair'}:continue
        ctrl,actual=rs['control'],rs['pair']
        cp,pp=[(T/json.loads(x['exact_verified_receipts'])[0]).parent for x in (ctrl,actual)]
        meta,data=fw_pair(label,ctrl,actual,fw(ctrl,cp,False),fw(actual,pp,False),'2020.03')
        measures.extend(data)
        for m in data:
            if m['scope']!='fund'or m['port']!='P2':continue
            archive=next(t for t in known if t['pair']==pp.relative_to(T).as_posix()and t['port']=='through'and float(t['port_distance_um'])==m['distance_um'])
            old=float(archive['fund_excess_il_db']);new=m['through_il_db'];err=abs(new-old);assert err<1.e-9
            diff.append(dict(case_label=label,distance_um=m['distance_um'],older=old,recomputed=new,absolute_difference=err))
    for t in rows(T/'07_s_bend_final/all_cases.csv'):
        if t['height_um']!='700':continue
        c,p=[bpm(T/t['path_'+role],h)for role,h in [('straight',0),('bend',700)]]
        label='H700_'+('steps'if float(t['dz_um'])==.5 else 'window')
        meta,data=bpm_pair(label,{},dict(grid_um=t['dx_um']),c,p,'2020.03')
        for d in data:
            tag=d['scope'];d['monitor_error']=d['monitor_L_db']-float(t['l'+tag+'_db'])
            d['field_error']=d['field_L_db']-float(t['l'+tag+'_final_field_db'])
            assert max(abs(d['field_error']),abs(d['monitor_error']))<1e-8
        oldbpm.extend(data)
    output(OUT/'legacy_FullWAVE_metrics.csv',fmt(measures));output(OUT/'legacy_FullWAVE_check.csv',fmt(diff))
    output(OUT/'legacy_BPM_metrics.csv',fmt(oldbpm))
    print('Phase3 original FW checks',len(diff),max(t['absolute_difference']for t in diff),'BPM',len(oldbpm),max(abs(t['field_error'])for t in oldbpm))
if __name__=='__main__':
    if '--legacy'in sys.argv:legacy()
    if '--case'in sys.argv:case(sys.argv[sys.argv.index('--case')+1])
