"""Materialize calibrated shifted-width inputs. Invoked with --prepare to queue
FemSIM and conditional basis jobs, or --basis inside one postprocessing job.
Neither mode invokes the solver. Only linear field projections are performed here.
"""
from pathlib import Path
import sys, os, re, json, math, hashlib
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
sys.dont_write_bytecode=True
B=Path(__file__).resolve().parent; R=B.parent;P=R/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(P))
from bpm_plan import sha,V,queue,BASIS,BFILES,BH,cread,cwrite,jread,jwrite,frozen_text,np
from verify_migration import pb
from scipy.interpolate import RegularGridInterpolator
W=B/'width610'
NOM=R/'04_INTERLAYER_COUPLING/fem/ref_7m'
LEG=V.parent/'RSoft_OPTICAL_VALIDATION_PHASE3/00_baseline_audit/reference_fields'
SET={'nom':(7.,.25,0),'lo':(6.75,.25,23.201),'hi':(7.25,.25,23.202),
     'loR':(6.75,.125,39.521),'hiR':(7.25,.125,39.522)}
def dump(q):return (json.dumps(q,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf8')
def deck(source,w,dx):
    changed=source
    for k,old,new in [('width',7,w),('height',7,w),('grid_size',.25,dx),('grid_size_y',.25,dx),
                      ('fem_nev',6,8),('fem_nev_output',6,8)]:
        changed,n=re.subn(r'(?m)^'+k+' = '+re.escape(str(old))+'$',f'{k} = {new:g}',changed)
        assert n==1
    return changed
def prepare():
    W.mkdir(parents=True,exist_ok=True)
    base=jread(NOM/'task.json')
    assert base['id']=='fem_ref_7m' and base['inputs']['design.ind']==sha(NOM/'design.ind')
    assert base['state']=='COMPLETED' and base['rc']==0
    s=(NOM/'design.ind').read_text(encoding='ascii')
    specs=[]
    for tag,(w,dx,pri) in SET.items():
        d=W/('fem_'+tag) if tag!='nom' else NOM
        if tag!='nom':
            d.mkdir(exist_ok=True)
            frozen_text(d/'design.ind',deck(s,w,dx).encode('ascii'))
            task={k:base[k] for k in ('lane','cmd','profile','threads','timeout','group','limit','precision_requested','deps')}
            # The extra two eigenpairs test the cladding cutoff independently of the assumed three scalar families.
            expects=['out.nef']+[f'out_{key}.m{i:02d}' for key in ('ex','ey','hx','hy','sz') for i in range(8)]
            task.update(id='wfem_width_'+tag,cwd=d.relative_to(R).as_posix(),priority=pri,
                        expects=expects,ram=940 if dx==.25 else 3090)
            frozen_text(d/'meta.json',dump(dict(reference=base['id'],solver='FemSIM',width=w,height=w,mesh=dx,nev=8,
                reference_sha256=base['inputs']['design.ind'],design_sha256=sha(d/'design.ind'))))
            specs.append(task)
        else:task=base
        dest=W/('basis_'+tag)
        dest.mkdir(exist_ok=True)
        plan=dict(tag=tag,core_side_um=w,dx_um=dx,source=task['cwd'],fem_job=task['id'],
                  design_sha=sha(d/'design.ind'),nominal_reference_sha256=BH)
        frozen_text(dest/'input.json',dump(plan))
        specs.append(dict(id='bfit_modal_'+tag,lane='post',cmd=['python','-B','../../width_basis.py','--basis'],
                    cwd=dest.relative_to(R).as_posix(),priority=7.93,threads=1,ram=230,group='bfit',limit=1,timeout=900,
                    expects=[*BFILES,'basis_info.json','mode_projection.csv','spectrum.csv'],deps=[task['id']]))
    queue(B/'64_width_basis.queue.jsonl',specs)
    print('Added',len(specs),'FemSIM and basis postprocessing jobs')
def coeff(x,y,F,xref,yref,ref):
    xx,yy=np.meshgrid(xref,yref)
    r=RegularGridInterpolator((y,x),F)((yy,xx))
    signed=float(np.vdot(ref,r).real/np.sqrt(np.vdot(ref,ref).real*np.vdot(r,r).real))
    return signed
def fieldtext(x,y,F):
    return (f'/rn,a,b/nx0/ls1\n/r,qa,qb\n{len(x)} {x[0]} {x[-1]} 0 OUTPUT_REAL_3D Wavelength=1.31\n'
        f'{len(y)} {y[0]} {y[-1]}\n'+'\n'.join(' '.join(f'{z:.9e}' for z in r) for r in F.T)+'\n').encode('ascii')
def modes(folder,prefix,spectrum):
    cand=[];entries=[]
    for number,n,imag in spectrum:
        assert int(number)==number and abs(imag)<1e-9 and 1.49<n<1.5065
        x,y,ey,z=pb.read_field(folder/f'{prefix}_ey.m{int(number):02}')
        a,b,ex,z=pb.read_field(folder/f'{prefix}_ex.m{int(number):02}')
        assert np.array_equal(x,a) and np.array_equal(y,b) and np.max(abs(x+x[::-1]))<1e-11 and np.max(abs(y+y[::-1]))<1e-11
        assert np.isrealobj(ex) and np.isrealobj(ey) and np.isfinite(ex).all() and np.isfinite(ey).all()
        norm=float(np.linalg.norm(ey)**2+np.linalg.norm(ex)**2)
        r=dict(index=int(number),neff=float(n),neff_minus_clad=float(n-1.5),ey_fraction=float(np.vdot(ey,ey)/norm),above_cladding=bool(n>1.5))
        entries.append(r)
        if n>1.5:cand.append((r,ey))
    assert len(cand)==6,('Unexpected number of guided vector modes. Withhold scalar inference.',len(cand))
    fields=[];details=[]
    dA=float((x[1]-x[0])*(y[1]-y[0]))
    for i,(sx,sy) in enumerate([(1,1),(-1,1),(1,-1)]):
        trials=[]
        for record,f in cand[:2] if i==0 else cand[2:]:
            F=(f+sx*f[:,::-1]+sy*f[::-1,:]+sx*sy*f[::-1,::-1])/4
            p=float(np.linalg.norm(F))
            trials.append((p,record,F))
        p,r,F=max(trials,key=lambda q:q[0])
        F=F/math.sqrt(float(np.sum(abs(F)**2)*dA))
        assert np.max(abs(F-sx*F[:,::-1]))<1e-12 and np.max(abs(F-sy*F[::-1,:]))<1e-12
        name=BFILES[i]
        assert sha(BASIS/name)==BH[name]
        u,v,T,_=pb.read_field(BASIS/name)
        signed=coeff(x,y,F,u,v,T)
        assert abs(signed)>.9
        # Make the real-field phase gauge continuous across widths, while preserving raw signs separately.
        sign=1 if signed>=0 else -1
        fields.append(F*sign)
        details.append(dict(mode=['fund','oddX','oddY'][i],x_parity=sx,y_parity=sy,mode_number=r['index'],
                     neff_source=r['neff'],source_Ey_fraction=r['ey_fraction'],parity_norm=p,
                     to_nominal_signed_overlap=signed,to_nominal_power_overlap=signed**2,sign_to_nominal=sign,
                     same_bytes_before_sign=hashlib.sha256(fieldtext(x,y,F)).hexdigest()==BH[name]))
    q=np.asarray(fields).reshape(3,-1)
    err=float(np.max(abs((q@q.T)*dA-np.eye(3))))
    assert err<1e-12
    return x,y,fields,details,entries,err
def basis():
    d=Path.cwd()
    plan=jread(d/'input.json');tag=plan['tag']
    f=R/plan['source'];m=jread(f/'task.json')
    assert m['state']=='COMPLETED' and m['rc']==0 and m['id']==plan['fem_job']
    assert m['inputs']['design.ind']==plan['design_sha']==sha(f/'design.ind')
    assert m['cmd'][0].lower()=='femsim.exe' and m['precision_requested']=='double'
    for name,digest in m['outputs'].items():assert sha(f/name)==digest
    data=np.loadtxt(f/'out.nef',ndmin=2)
    assert len(data)==(6 if tag=='nom' else 8) and max(np.diff(data[:,1]))<1e-10
    x,y,fields,details,entries,err=modes(f,'out',data)
    assert abs((x[1]-x[0])-plan['dx_um'])<1e-11 and np.array_equal(x,y)
    legacy=None
    if tag=='nom':
        # Independent replay from the archived 2020.03 real E_x,E_y files.
        copy=data.copy()
        for i in range(len(data)):
            with (LEG/f'mode_ey.m{i:02}').open(encoding='ascii') as h:
                h.readline();h.readline();copy[i,1]=float(h.readline().split()[5])
        a,b,T,info,old,err2=modes(LEG,'mode',copy)
        legacy=dict(spectrum=old,projection=info,gram=err2,source=str(LEG))
        assert all(q['to_nominal_power_overlap']>.99999999 for q in info)
        assert all(q['to_nominal_power_overlap']>.999 for q in details)
    for file,F in zip(BFILES,fields):
        frozen_text(d/file,fieldtext(x,y,F))
    saved=np.array([pb.read_field(d/file)[2].ravel() for file in BFILES])
    err_file=float(np.max(abs(saved@saved.T*plan['dx_um']**2-np.eye(3))))
    assert err_file<1e-8
    cwrite(d/'mode_projection.csv',details);cwrite(d/'spectrum.csv',entries)
    result=dict(**plan,n_guided=6,check_below_cladding_pair=bool(len(data)>6 and max(data[6:,1])<1.5),
                gram=err,gram_saved=err_file,min_power_overlap=min(q['to_nominal_power_overlap'] for q in details),
                legacy=legacy,fem_meta_sha=sha(f/'task.json'),source_nef=sha(f/'out.nef'),
                inputs=sha(d/'input.json'),basis_sha256={file:sha(d/file) for file in BFILES})
    (d/'basis_info.json').write_bytes(dump(result))
    print('Verified',tag,result['min_power_overlap'],err_file)
if __name__=='__main__':
    if '--prepare' in sys.argv:prepare()
    elif '--basis' in sys.argv:basis()
    else:raise SystemExit('Choose --prepare or --basis')
