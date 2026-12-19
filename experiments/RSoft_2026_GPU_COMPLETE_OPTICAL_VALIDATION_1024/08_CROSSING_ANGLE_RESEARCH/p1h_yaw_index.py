"""Material geometry audit. Read aligned P3 shifts, rotate full strips and inspect the
explicit staircase substitute against native XZ index slices. No Yee coefficient claim.
"""
from p1h_yaw import *
import sqlite3
OUT=Y/'material'
COMMAND=ARG+['index_profile=1','fdtd_index_profile=1','slice_display_mode=DISPLAY_CONTOURMAPXZ','slice_position_y=0']
def values(k):
    r=attrs(k)
    return {f:float(r[f])for f in ['grid_size','step_size','domain_min','domain_max','boundary_min','boundary_max',
       'boundary_min_y','boundary_max_y','fdtd_pml_width_x','fdtd_pml_width_y','fdtd_pml_width_z','width','height','background_index','delta']}
def shifts():
    spec,_,rev=inputs()
    out=[]
    neutral=lambda t:re.sub(rb'(?m)^(?:boundary|domain)_(?:min|max) = [^\n]+$',b'',t)
    for key,row in spec.items():
        if row['signal']!='lattice_phase_xz':continue
        cid,role=key;base=cid.split('_shift_')[0]
        z=rev[key]
        template=(X/row['relative_ind']).read_bytes()
        original=(X/spec[base+'_baseline',role]['relative_ind']).read_bytes()
        assert neutral(template)==neutral(original)
        assert sha(template)==z['original_sha']
        target=A/'declared'/z['task']/'design.ind'
        body=target.read_bytes()
        assert HEADER+full_body(template)==body and sha(body)==z['gl_design_sha']
        v=values(body.decode());u=values(original.decode());h=v['grid_size']
        x,zeta=map(float,row['level'].split(','))
        delta={k:(v[k]-u[k])/h for k in ('domain_min','domain_max','boundary_min','boundary_max')}
        assert max(abs(dx-(x if k.startswith('boundary')else zeta))for k,dx in delta.items())<1.e-10
        out.append(dict(registered_case=cid,role=role,base=base,angle=float(row['angle_deg']),h=h,kind='shift',yaw_deg=0.,physical_source=z['task'],
          schedule=z['legacy_action'],requested_x_fraction=x,requested_z_fraction=zeta,boundary_offsets_in_grid_units=delta,
          unchanged_except_box_phase=True,GL_sha=sha(body),old_sha=sha(template),GL_design=target.relative_to(ROOT).as_posix(),
          mode_files_sha256=row['auxiliary_set_sha256']))
    assert len(out)==252
    return out
def source_specs():
    allrows=[]
    for z in rows(Y/'roles_96.csv'):
        path=ROOT/z['cwd']/'design.ind'
        assert sha(path)==z['declared_ind_sha256']
        allrows.append(dict(registered_case=z['registered_case'],role=z['role'],base=z['base'],angle=float(z['angle']),h=float(z['h']),
                kind=z['kind'],yaw_deg=float(z['yaw_deg']),physical_source=z['id'],schedule='pilot'if asbool(z['pilot'])else 'followup',
                requested_x_fraction=0.,requested_z_fraction=0.,boundary_offsets_in_grid_units={},unchanged_except_box_phase=False,
                GL_sha=sha(path),old_sha=z['original_sha256'],GL_design=path.relative_to(ROOT).as_posix(),mode_files_sha256=z['mode_files_sha256']))
    return [*allrows,*shifts()]
def material_key(txt):
    # Ignore source and readout clauses only. Keep exact primitive text, box, mesh and physical constants.
    geo=re.search(r'(?ms)^segment 1\n.*?(?=^pathway 1\n)',txt).group()
    return uid(dict(primitives=geo,definitions=values(txt)))
def plan():
    verified=source_specs()
    existing={r['id']:r for r in rows(A/'index_actual.csv')}
    keymap={};jobs=[];out=[];commands={};buckets=defaultdict(list)
    for r in verified:
        data=(ROOT/r['GL_design']).read_bytes()
        assert data.startswith(HEADER)
        text=data.removeprefix(HEADER).decode()
        ident=material_key(text)
        if r['kind']=='zero':
            job='idx7_'+r['base']+'_'+r['role']
            assert job in existing
            dp=A/'roles'/job
            assert material_key((dp/'design.ind').read_text())==ident
            keymap.setdefault(ident,(job,dp))
        if ident not in keymap:
            job='p1h_yidx_'+ident[:14];dp=OUT/'runs'/job
            keymap[ident]=(job,dp)
            content='fdtd_gpu = 0\nfdtd_mpi_enable = 0\n'+text
            metadata=dict(**r,material_identity=ident,id=job,extraction_only=True,index_xz_y_um=0.,design_sha=sha(content.encode()))
            create(dp,content,metadata)
            p={'yaw':37.3,'mesh':36.7,'shift':44.2}[r['kind']]+len(jobs)*.0001
            if r['schedule']=='pilot':p=15.96+len(jobs)*.0001
            j=dict(id=job,lane='cpu',cmd=COMMAND,cwd=dp.relative_to(ROOT).as_posix(),expects=['out.ipf'],
                priority=p,threads=1,native_threads=1,profile='home',ram=300,timeout=840,deps=[],group='index_phase7',limit=1)
            jobs.append(j);buckets['pilot'if r['schedule']=='pilot'else r['kind']].append(job)
        job,dp=keymap[ident]
        out.append(dict(**r,material_identity=ident,index_task=job,index_dir=dp.relative_to(ROOT).as_posix(),index_sha=sha(dp/'design.ind'),
              state='same_material_previously_exported'if job.startswith('idx7_')else 'new_export_required'))
    index_by={r['index_task']:r for r in out}
    assert len(jobs)==len([r for r in index_by if r.startswith('p1h_')])
    output(Y/'material_references_348.csv',out)
    output(Y/'registered_grid_phase_252.csv',[r for r in out if r['kind']=='shift'])
    for family,group in buckets.items():
        for i in range(0,len(group),20):
            names=group[i:i+20];tag=family+f'{i//20:02d}'
            d=OUT/'read'/tag;d.mkdir(parents=True,exist_ok=True)
            once(d/'ids.json',json.dumps(names,indent=2)+'\n')
            jobs.append(dict(id='p1h_yidx_read_'+tag,lane='post',cmd=['python','-B','../../../../../p1h_yaw_index.py','--measure'],
               cwd=d.relative_to(ROOT).as_posix(),expects=['measurements.csv','validation.json'],priority=15.95 if family=='pilot'else 33.,
               ram=175,threads=1,timeout=900,deps=names,group='p1h_yidx_read',limit=1))
    output(Y/'material_groups.csv',[dict(id=j['id'],cwd=j['cwd'],size=len(j['deps']),category=j['id'].split('read_')[-1])for j in jobs if j['lane']=='post'])
    print('material roles',len(out),'physical',len(index_by),'new',Counter(j['lane']for j in jobs),{k:len(v)for k,v in buckets.items()})
    if '--register'in sys.argv:emit('p1h_yaw_index',jobs)
def half(poly,x,z,b):
    ret=[]
    for p,q in zip(poly,poly[1:]+poly[:1]):
        u=x*p[0]+z*p[1]-b;v=x*q[0]+z*q[1]-b
        if u<=0:ret.append(p)
        if (u<=0)!=(v<=0):
            a=u/(u-v);ret.append((p[0]+a*(q[0]-p[0]),p[1]+a*(q[1]-p[1])))
    return ret
def strip(poly,n):
    return half(half(poly,n[0],n[1],3.5),-n[0],-n[1],3.5)
def area(poly):
    return .5*abs(sum(p[0]*q[1]-q[0]*p[1]for p,q in zip(poly,poly[1:]+poly[:1])))
def union(x,z,dx,dz,normals):
    p=[(x-dx/2,z-dz/2),(x+dx/2,z-dz/2),(x+dx/2,z+dz/2),(x-dx/2,z+dz/2)]
    a=strip(p,normals[0]);v=area(a)
    if len(normals)>1:v+=area(strip(p,normals[1]))-area(strip(a,normals[1]))
    return v
def diagnose(y,source,expected=None):
    yaw=float(y['yaw_deg']);h=float(y['h']);a=float(y['angle']);shiftx=float(y['requested_x_fraction']);shiftz=float(y['requested_z_fraction'])
    with source.open(encoding='ascii')as stream:
        stream.readline();stream.readline()
        axes=[]
        for i in range(2):
            n,lo,hi,*_=stream.readline().split();axes.append(np.linspace(float(lo),float(hi),int(n)))
        n2=np.loadtxt(stream)
    x,z=axes;assert n2.shape==(len(x),len(z))and np.isfinite(n2).all()
    dx,dz=float(x[1]-x[0]),float(z[1]-z[0])
    assert max(abs(dx-h),abs(dz-h))<1.e-6
    angles=[yaw]+([yaw+a] if y['role']=='pair'else[])
    vec=[(math.cos(math.radians(t)),-math.sin(math.radians(t)))for t in angles]
    center=np.zeros_like(n2,dtype=bool);edges=center.copy()
    for nx,nz in vec:
        s=abs(x[:,None]*nx+z[None,:]*nz)
        center|=s<3.5
        edges|=abs(s-3.5)<(abs(nx)*dx+abs(nz)*dz)*.5+1.e-10
    frac=center.astype(float)
    for i,j in zip(*np.nonzero(edges)):
        frac[i,j]=union(x[i],z[j],dx,dz,vec)/(dx*dz)
    total=union((x[0]+x[-1])/2,(z[0]+z[-1])/2,dx*len(x),dz*len(z),vec)
    assert abs(dx*dz*np.sum(frac)-total)<1.e-6
    reference=center.astype(float) if y['kind']=='mesh' else frac
    contrast=1.5065**2-1.50**2
    raw=(n2-1.50**2)/contrast
    err=raw-reference
    tol=.5e-5/contrast+1.e-6
    inner=(abs(x[:,None]-shiftx*h)<=18.-h/2)&(abs(z[None,:]-shiftz*h)<=18.-h/2)
    if expected is not None:assert sha(source)==expected
    rx,rz=[abs((t/h-u)-round(t/h-u))for t,u in [(x[0],shiftx),(z[0],shiftz)]]
    # Grid origin can shift by integral samples when PML padding rounds differently.
    return dict(id=y['index_task'],material_identity=y['material_identity'],kind=y['kind'],representative=y['registered_case'],role=y['role'],
         h=h,yaw_deg=yaw,angle=a,shape=n2.shape,x0=x[0],z0=z[0],x1=x[-1],z1=z[-1],
         requested_x_fraction=shiftx,requested_z_fraction=shiftz,x_grid_phase_error=rx,z_grid_phase_error=rz,
         grid_phase_pass=max(rx,rz)<1e-4,continuous_area_um2=total,step_mask_area_um2=dx*dz*np.sum(center),
         mask_vs_continuous_error_um2=dx*dz*np.sum(abs(center-frac)),nominal_area_um2=dx*dz*np.sum(reference),
         export_area_um2=dx*dz*np.sum(raw),export_area_difference_um2=dx*dz*np.sum(err),
         max_fill_error=np.max(abs(err)),interior_peak_fill_error=np.max(abs(err[inner])),
         interior_discrepant_cells=int(np.sum(abs(err[inner])>tol)),full_discrepant_cells=int(np.sum(abs(err)>tol)),
         rounding_limit=tol,material_pass=bool(np.max(abs(err[inner]))<=tol),claim_internal_Yee=False,
         method='explicit_binary_center_mask_xz'if y['kind']=='mesh'else'analytic_rectangle_strip_union',
         ipf_sha=sha(source),source_ind_sha=y['index_sha'])
def measure():
    d=Path.cwd();assert d.is_relative_to(OUT/'read')
    lookup={r['index_task']:r for r in rows(Y/'material_references_348.csv')}
    ids=jread(d/'ids.json')
    result=[]
    for job in ids:
        row=lookup[job];folder=ROOT/row['index_dir'];t=jread(folder/'task.json')
        assert t['state']=='COMPLETED' and t['id']==job and t['inputs']['design.ind']==sha(folder/'design.ind')==row['index_sha']
        result.append(diagnose(row,folder/'out.ipf',t['outputs']['out.ipf']))
    output(d/'measurements.csv',result)
    info=dict(utc=utc(),verified=len(result),material_pass=sum(r['material_pass']for r in result),
         phase_pass=sum(bool(r['grid_phase_pass']) for r in result),implementation=sha(Path(__file__)),claim_Yee=False)
    save(d/'validation.json',info);print(info)
def check_legacy():
    q=cread(A/'index_actual.csv');out=[]
    for r in q:
        row=dict(index_task=r['id'],material_identity='legacy',kind='zero',registered_case=r['control'],role=r['role'],
               h=round(float(r['step']),3),yaw_deg=0.,angle=r['angle_deg'],requested_x_fraction=0.,requested_z_fraction=0.,index_sha=r['source_sha'])
        result=diagnose(row,A/'roles'/r['id']/'out.ipf',r['ipf_sha'])
        assert abs(float(r['exact_area_um2'])-result['continuous_area_um2'])<1.e-8
        assert abs(float(r['raw_integrated_area_um2'])-result['export_area_um2'])<1.e-8
        out.append(result)
    output(Y/'zero_index_replay.csv',out)
    print('baseline index replay',len(out),'matched, raw interior pass',sum(r['material_pass']for r in out))
if __name__=='__main__':
    if '--measure'in sys.argv:measure()
    elif '--check'in sys.argv:check_legacy()
    else:plan()
