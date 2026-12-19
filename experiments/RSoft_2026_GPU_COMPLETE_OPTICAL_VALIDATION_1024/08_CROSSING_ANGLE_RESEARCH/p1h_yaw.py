"""Historical P3 supplementary rotation, material and phasor contracts.
All optical jobs are declarative entries for the central dispatcher. Nothing is
launched here. The replacement staircase is an explicit CAD mask in x,z, never
represented as a switch for internal FullWAVE Yee subcells.
"""
from p1h_measure import *
from angle_revision import HEADER,full_body
from functools import lru_cache
import sys,math
Y=X/'p1h_yaw';B=ROOT/'03_DIRECTIONAL_CROSSTALK';BASE=Y/'basis'
MODES=X/'decks/fullwave'
COMP=('ex','ey','ez','hx','hy','hz')
ROLES=('control','pair')
PILOT=('a45_g0.18_baseline','a90_g0.24_baseline','a45_g0.18_yaw_22.5','a90_g0.24_yaw_45','a45_g0.18_mesh_off')
LATER='p1h_yaw_followup'
FLUX='fdtd_dft_cw_timewindow = 8*free_space_wavelength\n'
ARG=['fullwave.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
@lru_cache(maxsize=1)
def inputs():
    allroles={(r['case_id'],r['role']):r for r in rows(X/'P3_roles.csv')}
    cases=cread(X/'P3_cases.csv')
    rev={(r['case_id'],r['role']):r for r in rows(A/'launch_revision.csv')if r['source']=='P3'}
    return allroles,cases,rev
def once(p,b):
    if isinstance(b,str):b=b.encode('utf-8')
    if not p.is_file():commit(p,b)
    else:assert p.read_bytes()==b,p
def emit(name,specs):
    assert len({v['id']for v in specs})==len(specs)
    for v in specs:
        assert v['id'].startswith('p1h_') and (ROOT/v['cwd']).is_dir()
        assert v['threads']==1 and v.get('vram',0)<=7050 and v['ram']<=5550
    once(A/(name+'.queue.jsonl'),''.join(json.dumps(j,separators=(',',':'))+'\n'for j in specs))
def num(x):
    if abs(x)<1.e-11:x=0.
    return f'{x:.12f}'
def unit(phi):
    a=math.radians(phi)
    return (math.sin(a),math.cos(a))
def loc(distance,phi):
    s,c=unit(phi)
    return [distance*s,0.,distance*c]
def defline(k,x):
    return k+' = '+(str(x) if isinstance(x,str) else num(x))
def replace(src,field,value):
    a,n=re.subn(r'(?m)^([ \t]*'+re.escape(field)+r'\s*=\s*)[^\n]+$',lambda m:m.group(1)+num(value),src)
    assert n==1,(field,n)
    return a
def rotate_segment(m,yaw):
    s=m.group(0);q=attrs(s)
    phi=math.degrees(math.atan2(float(q['end.x']),float(q['end.z'])))+yaw
    # Each primitive extends 1 um beyond the 2 um PML on its major axis.
    v=unit(phi);half=21/max(map(abs,v))
    for tag,d in [('begin',-half),('end',half)]:
        for a,x in zip(['x','z'],v):s=replace(s,tag+'.'+a,d*x)
    return s
def rotate_monitor(m,yaw):
    b=m.group(0);q=attrs(b)
    x=float(q['begin.x']);z=float(q['begin.z']);p=float(q['phi'])
    s,c=unit(yaw)
    for k,v in [('begin.x',x*c+z*s),('begin.z',z*c-x*s),('phi',p+yaw)]:b=replace(b,k,v)
    return b
def block(i,xyz,phi,raw=False):
    params=['profile_type = PROF_INACTIVE','type = TIMEMON_EXTENDED','timeaverage = 2',defline('phi',phi),'theta = 0']
    if raw:params+=['monitoroutputmask = 128']
    else:params+=['monitoroutputmask = 0','complexmonitor = 1','fieldoutputmask = 126',
                  'fieldoutputformat = OUTPUT_AMP_PHASE','frequencyanalysis = TIMEMON_FA_DFT']
    params.extend([defline('begin.'+k,v) for k,v in zip('xyz',xyz)])
    params+=['begin.width = 16','begin.height = 16']
    return 'time_monitor '+str(i)+'\n\t'+'\n\t'.join(params)+'\nend time_monitor\n'
def raster(src,base,angle,h,role):
    # Quantize xz at the actual exported CAD centre coordinates. y is unchanged.
    file=A/'index_fields'/('idx7_'+base+'_'+role+'.npz')
    with np.load(file)as a:
        x=a['x'];z=a['z'];real=a['area_fraction']
    assert max(np.max(abs(np.diff(a)-h))for a in (x,z))<1e-8
    mask=np.broadcast_to(abs(x[:,None])<3.5,real.shape).copy()
    width=int(np.sum(abs(x)<3.5))*h
    main=re.search(r'(?ms)^segment 1\n.*?^end segment\n',src).group()
    main=main.replace('end segment\n',f'\tbegin.width = {num(width)}\n\tend.width = {num(width)}\nend segment\n')
    segments=[main]
    if role=='pair':
        st,ct=unit(angle)
        second=abs(ct*x[:,None]-st*z[None,:])<3.5
        mask|=second
        runs=[]
        for i in range(len(z)):
            col=np.flatnonzero(second[:,i])
            if not len(col):continue
            assert np.all(np.diff(col)==1)
            bounds=(int(col.min()),int(col.max()))
            if runs and runs[-1][:2]==bounds and i==runs[-1][3]+1:runs[-1]=(*bounds,runs[-1][2],i)
            else:runs.append((*bounds,i,i))
        for lo,hi,z0,z1 in runs:
            xc=float((x[lo]+x[hi])/2);w=(hi-lo+1)*h
            body=['segment '+str(len(segments)+1)]
            for item,zz in [('begin',z[z0]-h/2),('end',z[z1]+h/2)]:
                body.extend('\t'+defline(item+'.'+k,v)for k,v in [('x',xc),('y',0.),('z',zz),('width',w)])
            segments.append('\n'.join(body+['end segment\n']))
    active=src[:src.index('segment 1')]+'\n'.join(segments)+'\n'+src[src.index('pathway 1'):]
    start_id=len(segments)+1
    ids=iter(range(start_id,start_id+60))
    active,n=re.subn(r'(?m)^time_monitor \d+',lambda m:'time_monitor '+str(next(ids)),active)
    assert n==60
    info=dict(material_model='explicit_center_mask_xz_only_y_unchanged',requested_solver_mesh_switch=False,
          nominal_index_source=file.relative_to(ROOT).as_posix(),index_source_sha=sha(file),
          step_um=h,primary_width_um=width,segment_count=len(segments),mask_sha=sha(mask.astype(np.uint8).tobytes()),
          shape=list(mask.shape),center_mask_area_um2=float(mask.sum()*h*h),original_union_area_um2=float(real.sum()*h*h),
          center_area_change_um2=float((mask-real).sum()*h*h),overlap_error_um2=float(abs(mask-real).sum()*h*h))
    return active,info
def generate(base,role,kind,yaw=0.):
    spec,cases,rev=inputs()
    old=spec[base+'_baseline',role];q=rev[base+'_baseline',role]
    angle=float(old['angle_deg']);h=float(old['dx_um'])
    raw=(X/old['relative_ind']).read_bytes()
    assert sha(raw)==q['original_sha'] and sha(HEADER+full_body(raw))==q['gl_design_sha']
    body=raw.decode('ascii')
    original_n=1+int(role=='pair');extra={}
    if kind=='yaw':
        body=re.sub(r'(?ms)^segment \d+\n.*?^end segment\n',lambda m:rotate_segment(m,yaw),body)
        body=re.sub(r'(?ms)^time_monitor \d+\n.*?^end time_monitor\n',lambda m:rotate_monitor(m,yaw),body)
        pos=loc(-14.,yaw)
        launch=['launch_pathway = 1','launch_type = LAUNCH_WGMODE',defline('launch_position',pos[0]),
                'launch_position_y = 0',defline('launch_position_z',pos[2]),defline('launch_angle',yaw),'launch_theta = 0','launch_tilt = 1']
        body,n=re.subn(r'(?ms)^launch_field 1\n.*?^end launch_field\n','launch_field 1\n\t'+'\n\t'.join(launch)+'\nend launch_field\n',body)
        assert n==1
        body='fdtd_launch_direction = 3\n'+'\n'.join(launch)+'\n'+body
    else:
        body=full_body(raw).decode('ascii')
        if kind=='mesh':body,extra=raster(body,base,angle,h,role)
        else:assert kind=='zero'
    n=len(re.findall(r'(?m)^segment \d+',body))
    assert n==original_n or kind=='mesh'
    tmon={int(i):attrs(t)for i,t in re.findall(r'(?ms)^time_monitor (\d+)\n(.*?)^end time_monitor\n',body)}
    assert sorted(tmon)==list(range(n+1,n+61))
    phi={'P2':yaw,'P3':yaw+angle,'P4':yaw+angle+180.,'P1':yaw+180.}
    probes=[];t=n+61
    for j,distance in enumerate((8.,10.,12.)):
        for ix,(p,orient)in enumerate(phi.items()):
            xyz=loc(distance,orient);net=n+2+j*10+ix*2
            monitor=tmon[net]
            assert monitor['monitoroutputmask']=='128' and abs(float(monitor['phi'])-orient)<1.e-8
            assert max(abs(float(monitor['begin.'+k])-v) for k,v in zip('xyz',xyz))<1.e-8
            arm_gap=distance*math.sin(math.radians(angle))-8*abs(math.cos(math.radians(angle)))-3.5
            box_gap=18.-max(abs(xyz[0])+8*abs(unit(orient)[1]),abs(xyz[2])+8*abs(unit(orient)[0]))
            assert box_gap>0
            probes.append(dict(port=p,ordinal=j,distance_um=distance,phi=orient,xyz=xyz,net=net,field=t,clearance_um=arm_gap,box_gap_um=box_gap))
            body+='\n'+block(t,xyz,orient)
            t+=1
    # Monitor toward the source, distinguish exterior leakage from injected power.
    behind=loc(15.5,yaw+180)
    body+='\n'+block(t,behind,yaw+180,True)
    body=HEADER.decode()+FLUX+body
    family=base+('_yaw_'+f'{yaw:g}'if kind=='yaw' else '_mesh_off'if kind=='mesh'else'_baseline')
    meta=dict(registered_case=family,kind=kind,yaw_deg=yaw,role=role,base=base,active=role=='pair',angle=angle,h=h,
       pol=1,half=True,ct=150.,pml=2.,domain=[-18,-18],source_radius=14.,source_xyz=loc(-14.,yaw),rear_id=t,behind_xyz=behind,
       source='P1',precision=1,src='P1',thru='P2',aperture=8.,probes=probes,segment_count=n,source_scope='global_and_local',
       original_ind=old['relative_ind'],original_sha256=sha(raw),existing_GL_task=q['task'],existing_GL_sha256=q['gl_design_sha'],
       mode_files_sha256=old['auxiliary_set_sha256'],**{k:v for k,v in extra.items()if k!='segment_count'})
    assert len(re.findall(r'(?m)^time_monitor \d+',body))==73
    return body,meta
@lru_cache(maxsize=1)
def prepare_modes():
    files={p.name:sha(p)for p in MODES.glob('mode_*.m??')}
    assert len(files)==36
    for name,h in files.items():
        dest=BASE/name
        if not dest.exists():once(dest,(MODES/name).read_bytes())
        assert sha(dest)==h
    return files
def create(folder,body,meta):
    once(folder/'design.ind',body)
    once(folder/'meta.json',json.dumps(meta,sort_keys=True,indent=2,ensure_ascii=False)+'\n')
    aux=prepare_modes();assert uid(aux)==meta['mode_files_sha256']
    for name in aux:
        ref=BASE/name;dst=folder/name
        if not dst.exists():os.link(ref,dst)
        assert dst.samefile(ref) or sha(dst)==aux[name]
def code(meta):
    return f"y{int(meta['angle']):02d}{round(meta['h']*100):02d}"+('mesh'if meta['kind']=='mesh'else f"r{round(meta['yaw_deg']*10):03d}")
def create_gl(base,k,yaw,role,i):
    raw,m=generate(base,role,k,yaw)
    name=code(m)+('a'if role=='pair'else'c')
    pilot=m['registered_case']in PILOT
    job='p1h_'+name;d=Y/'runs'/name
    design_sha=sha(raw.encode())
    fields=[f"out_m{p['field']}_f1_{component}.dat"for p in m['probes'] for component in COMP]
    estimate=(math.ceil(40/m['h'])+1)**2*(math.ceil(12/m['h'])+1)
    ram=round(260+estimate*75/2**20);vram=round(380+estimate*95/2**20)
    physical_key=uid(dict(engine='FullWAVE2026',design=design_sha,aux=m['mode_files_sha256'],cmd=ARG))
    m.update(id=job,pilot=pilot,physical_key=physical_key,cost_cells=estimate,requested_precision='single',
             declared_ind_sha256=design_sha)
    create(d,raw,m)
    pr=(16.73+PILOT.index(m['registered_case'])*.002 if pilot else 43.35+i*.002)
    spec=dict(id=job,lane='gpu',cmd=ARG,cwd=d.relative_to(ROOT).as_posix(),expects=['out.tmn','out.txt','log.txt']+fields,
       priority=pr+int(m['active'])*.0002,ram=ram,vram=vram,threads=1,native_threads=1,profile='home',group='p1h_yaw_gpu',limit=3,
       physical_input_key=physical_key,precision_requested='single',launch_scope='global_and_local',timeout=24000,gpu_limit=3,deps=[])
    info={k:v for k,v in m.items()if k not in ('probes','domain','source_xyz','behind_xyz')}
    info.update(cwd=spec['cwd'],ram_mib=ram,vram_mib=vram,priority=spec['priority'])
    return spec,info
def plan():
    _,cases,_=inputs()
    ordered=[]
    for r in cases:
        if r['signal']=='yaw_deg':ordered.append((r['baseline'],'yaw',float(r['level'])))
        if r['signal']=='conformal_mesh'and r['level']=='disabled':ordered.append((r['baseline'],'mesh',0.))
    assert len(ordered)==40
    ordered=[(x,'zero',0.)for x in sorted({v[0]for v in ordered})]+ordered
    assert len(ordered)==48
    ledger=[];native=[];post=[]
    for i,(base,kind,angle)in enumerate(ordered):
        couple=[create_gl(base,kind,angle,role,i)for role in ROLES]
        native.extend(x[0]for x in couple);ledger.extend(x[1]for x in couple)
        c,q=[u[1]for u in couple]
        assert c['registered_case']==q['registered_case']
        tag=c['id'][4:-1];wd=Y/'read'/tag;wd.mkdir(exist_ok=True,parents=True)
        post.append(dict(id='p1h_yread_'+tag,lane='post',cmd=['python','-B','../../../../p1h_yaw_measure.py',tag],
            cwd=wd.relative_to(ROOT).as_posix(),expects=['analysis.json','port_values.csv','paired.csv','scalar.csv'],
            priority=16.62 if c['pilot']else 33.2,ram=570,threads=1,timeout=1800,group='p1h_yaw_read',limit=1,
            deps=[c['id'],q['id']]))
    assert len(set(r['physical_key']for r in ledger))==96
    pids={r['id']for r in ledger if r['pilot']}
    pilot=[q for q in native+post if q['id']in pids or pids.intersection(q['deps'])]
    regular=[q for q in native+post if q not in pilot]
    output(Y/'roles_96.csv',ledger)
    assert len(pilot)==15
    once(Y/'pilot_specs.jsonl',''.join(json.dumps(j,separators=(',',':'))+'\n' for j in pilot))
    once(Y/'followup_specs.jsonl',''.join(json.dumps(j,separators=(',',':'))+'\n' for j in regular))
    print('native',len(native),'post',len(post),'pilot',len(pilot),'peak',max(v['vram']for v in native))
    if '--register-pilot'in sys.argv:
        assert (A/'p1h_yaw_measure.py').exists()
        emit('p1h_yaw_pilot',pilot)
    if '--register-followup'in sys.argv:
        assert (A/'p1h_yaw_measure.py').exists()
        # Preserve the preflight estimates. Permit additional host memory for
        # the 2026 build after observing a 514 MiB pilot vs 504 MiB forecast.
        adjusted=[]
        for q in regular:
            if q['lane']!='gpu':continue
            requested=q['ram']
            q['ram']=max(requested,640 if requested>=450 else 475)
            adjusted.append(dict(id=q['id'],forecast_mib=requested,registered_mib=q['ram'],vram_mib=q['vram'],
                evidence='pilot y4518r000c, max_rss_mib 514.0'))
        output(Y/'followup_ram.csv',adjusted)
        emit(LATER,regular)
if __name__=='__main__':plan()
