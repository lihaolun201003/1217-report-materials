"""Independent reduction of BeamPROP monitor, index and complex-field files.
Signed powers and all adverse checks are retained. No straight interpolation.
"""
from common import *
from scipy.interpolate import RegularGridInterpolator
from functools import lru_cache
from beam import BFILES
import argparse
NR=ROOT/'03_real_geometry_simulations'
CV=ROOT/'05_numerical_convergence'
ME=ROOT/'06_physical_mechanism'

def read_field(path):
    with Path(path).open() as f:
        f.readline();f.readline()
        nx,x0,x1,z,kind,*_=f.readline().split()
        ny,y0,y1,*_=f.readline().split()
        x=np.linspace(float(x0),float(x1),int(nx)); y=np.linspace(float(y0),float(y1),int(ny))
        raw=np.loadtxt(f).reshape(len(x),len(y),-1).transpose(1,0,2)
    v=raw[...,0]
    if 'AMP_PHASE' in kind:v=v*np.exp(1j*np.deg2rad(raw[...,1]))
    elif 'REAL_IMAG' in kind:v=v+1j*raw[...,1]
    elif 'IMAG_3D' in kind:v=1j*v
    elif 'REAL_3D' not in kind:raise ValueError(kind)
    return x,y,v,float(z)

@lru_cache(maxsize=12)
def ortho_projector(xkey,ykey):
    xx,yy=np.meshgrid(xkey,ykey)
    basis=[]
    for name in BFILES:
        u,v,b,_=read_field(BASIS/name)
        g=RegularGridInterpolator((v,u),b,bounds_error=False,fill_value=0)
        basis.append(g((yy,xx)).ravel())
    w=np.array(basis)
    area=(xkey[1]-xkey[0])*(ykey[1]-ykey[0])
    gram=w.conj()@w.T*area
    eig,u=np.linalg.eigh(gram)
    if min(eig)<.85: raise ValueError(eig)
    ortho=(u/np.sqrt(eig))@u.conj().T@w
    assert np.max(abs(ortho.conj()@ortho.T*area-np.eye(3)))<1e-9
    return ortho.conj()*area,area,float(np.max(abs(gram-np.eye(3))))

def project(path,xoffset=0,yoffset=0):
    x,y,field,z=read_field(path)
    project,area,dev=ortho_projector(tuple(x-xoffset),tuple(y-yoffset))
    p=abs(project@field.ravel())**2
    window=np.vdot(field,field).real*area
    assert p.sum()<=window+1.e-8
    return dict(gram_dev=dev,file_fund=p[0],file_guided=p.sum(),file_oddX=p[1],file_oddY=p[2],
                file_window=window,z_file_um=z)

def db(p,q): return -10*np.log10(np.asarray(p)/q)

def powers(mon):
    return np.column_stack((mon[:,1],mon[:,[1,3,4]].sum(1),mon[:,2]))

@lru_cache(maxsize=5)
def read_monitor(d):
    a=np.loadtxt(d/'out.mon',skiprows=5)
    assert len(a.shape)==2 and a.shape[1]==8 and np.isfinite(a).all() and np.min(a[:,1:5])>=0 and np.all(np.diff(a[:,0])>0)
    return a

def valid_success(entry,verify=True):
    info=jread(entry)
    d=entry.parent/info['attempt']
    a=jread(entry.parent/'input.json')
    r=jread(d/'execution.json')
    if info.get('requalified'):
        from native_queue import verified_vector
        a['expected']=jread(entry.parent/'requalification.json')['new_expected']
        assert verified_vector(d,a,r)
    assert r['rc']==0 and (r['success'] or info.get('requalified')) and not (d/'reject.json').exists()
    assert r['design_sha256']==sha(a['design'].encode()) and info['key'][:16]==entry.parent.name
    if verify:
        assert all(sha(d/x)==r['outputs'][x] for x in ['design.ind',*a['expected']])
        assert all(sha(BASIS/b)==r['basis_sha256'][b] for b in BFILES)
    return a,d,r

def field_name(d):
    for n in ('out.fld','out_ex.fld','out_ey.fld'):
        if (d/n).exists():return n
    raise FileNotFoundError(d)
def compare(d,dref,lead,nominal,dz):
    f=read_monitor(d); ref=read_monitor(dref)
    idx=np.searchsorted(ref[:,0],f[:,0])
    # z values in native text are printed with 7 significant digits.
    assert max(idx)<len(ref) and np.array_equal(ref[idx,0],f[:,0]),(d,dref,f[-1,0],ref[-1,0])
    assert np.max(abs(f[0,1:5]-ref[0,1:5]))<1.e-6 and f[0,0]==0.
    p=powers(f); q=powers(ref[idx]); loss=db(p,q)
    r=project(d/field_name(d))
    assert abs(r['z_file_um']-f[-1,0])<.12
    ratio=[r['file_'+k] for k in ('fund','guided','window')]
    diff=db(ratio,p[-1])
    # Reprojection of normalized shape fractions removes arbitrary file scaling.
    shape_error=diff[:2]-diff[-1]
    mid=np.flatnonzero(f[:,0]>=nominal-lead-1.e-5)
    span=np.ptp(loss[mid],axis=0)
    m=f[:,3]+f[:,4]; peak=np.argmax(m)
    return dict(rows=len(f),z_end_um=f[-1,0],z_error_um=f[-1,0]-nominal,ref_row=int(idx[-1]),
          input_fund=p[0,0],ref_fund=q[-1,0],ref_guided=q[-1,1],ref_window=q[-1,2],
          end_fund=p[-1,0],end_guided=p[-1,1],end_oddX=f[-1,3],end_oddY=f[-1,4],end_window=p[-1,2],
          fund_db=loss[-1,0],guided_db=loss[-1,1],window_db=loss[-1,2],
          conversion_db=loss[-1,0]-loss[-1,1],end_nonbasis=p[-1,2]-p[-1,1],peak_odd=m[peak],peak_s_um=f[peak,0]-lead,
          peak_window=max(p[:,2]),max_power_excess=max(p[:,1]-p[:,2]),
          monitor_shift_fund_db=span[0],monitor_shift_guided_db=span[1],
          field_monitor_fund_db=diff[0],field_monitor_guided_db=diff[1],field_monitor_window_db=diff[2],
          normalized_shape_fund_db=shape_error[0],normalized_shape_guided_db=shape_error[1],
          **r)

def known():
    return {x['id']:x for x in cread(ROOT/'01_geometry_extraction'/'structures.csv')}

def portable(d,dref,a,id_,tier,rows=1800):
    # Preserve native planes; no interpolation or complex-field reconstruction.
    f=read_monitor(d);ref=read_monitor(dref)
    idx=np.searchsorted(ref[:,0],f[:,0])
    edge=a['settings'].get('lead',100)+np.cumsum([0]+[r[0] for r in a['sequence']])
    ix=np.unique(np.r_[np.arange(0,len(f),max(1,len(f)//rows)),len(f)-1,np.searchsorted(f[:,0],edge)])
    if tier=='direct22':ix=np.arange(len(f))
    x,y,w,z=read_field(d/'out.fld')
    dest=ME/'beam'/tier; dest.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(dest/(id_+'.npz'),x_um=x,y_um=y,edge_um=edge,final=w.astype('complex64'),
         stride_indices=ix,monitor=f[ix],ref_monitor=ref[idx[ix]],sequence=np.array(a['sequence']))
    inp=ROOT/'02_native_rsoft_models'/tier;inp.mkdir(exist_ok=True,parents=True)
    (inp/(id_+'.ind')).write_bytes((d/'design.ind').read_bytes())
    if not (inp/'A.ind').exists():(inp/'A.ind').write_bytes((dref/'design.ind').read_bytes())

def reduce(verify=True,save=True,tiers=None,export=False,legacy=False):
    by={}; rows=[]; references=[]; files=[]
    for x in sorted((S/('beam' if legacy else 'beam_mode')).glob('*/*/*/success.json')):
        if tiers and x.parents[1].name not in tiers: continue
        a,d,r=valid_success(x,verify)
        info=(a,d,r)
        if a['kind']=='slice':continue
        if a['ref']:
            by.setdefault(a['tier'],[]).append(info)
            p=read_monitor(d); v=powers(p)
            pf=project(d/field_name(d))
            diff=db([pf['file_'+k] for k in ('fund','guided','window')],v[-1])
            references.append(dict(tier=a['tier'],path=d.relative_to(S).as_posix(),rows=len(p),
                end_z_um=p[-1,0],min_fund=min(v[:,0]),max_fund=max(v[:,0]),min_window=min(v[:,2]),
                max_window=max(v[:,2]),raw_fund_diff_db=diff[0],raw_guided_diff_db=diff[1],
                norm_diff_db=diff[1]-diff[2],**pf))
        else:files.append(info)
    order=cread(ROOT/'01_geometry_extraction'/'occurrences.csv')
    keep={r['id'] for r in order if r['board']=='Z1778'}|{r[k] for r in cread(ROOT/'01_geometry_extraction'/'matched_endpoints.csv') for k in ['new_id','control_id']}
    for a,d,r in files:
        t=a['tier']; name=a['name']; cfg=a['settings']; L=cfg['length_um']
        possible=[(b,p) for b,p,_ in by.get(t,[]) if b['settings']['length_um']+1.e-6>=L and
                  {k:v for k,v in b['settings'].items() if k!='length_um'}=={k:v for k,v in cfg.items() if k!='length_um'}]
        if not possible:continue
        b,dref=min(possible,key=lambda e:e[0]['settings']['length_um'])
        lead=cfg.get('lead',100)
        data=compare(d,dref,lead,L,cfg['dz'])
        if export and not legacy and (name in keep and t=='F' or name in keep and t=='direct22'):
            portable(d,dref,a,name,t)
        rows.append(dict(id=name,tier=t,kind=a['kind'],length_um=L-2*lead,propagation_db=(L-2*lead)*.000005,
                    dx_um=cfg['dx'],dz_um=cfg['dz'],lead_um=lead,pad_um=cfg['pad'],
                    bc=cfg.get('bc','BC_STBC'),shift_um=cfg.get('shift',0),**data,elapsed_s=r['elapsed_s'],
                    path=d.relative_to(S).as_posix(),ref_path=dref.relative_to(S).as_posix(),
                    monitor_sha256=r['outputs']['out.mon'],field_sha256=r['outputs'][field_name(d)]))
    assert len(set((r['id'],r['tier']) for r in rows))==len(rows)
    if save and rows:
        cwrite(NR/('legacy_launch_pairs.csv' if legacy else 'beam_pairs.csv'),rows)
        cwrite(CV/('legacy_straight_reference.csv' if legacy else 'straight_reference.csv'),references)
    return rows,references
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fast',action='store_true')
    p.add_argument('--tiers',nargs='+')
    p.add_argument('--export',action='store_true')
    p.add_argument('--legacy',action='store_true')
    args=p.parse_args()
    r,q=reduce(not args.fast,True,args.tiers,args.export,args.legacy)
    print(len(r),'devices',len(q),'straight samples')
    for key in ['fund_db','guided_db','window_db','normalized_shape_fund_db','field_monitor_fund_db','monitor_shift_fund_db','max_power_excess','z_error_um']:
        if not r:break
        sel=[a[key] for a in r]
        print(key,np.round([min(sel),np.median(sel),max(sel)],8))

