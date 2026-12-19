"""Matched launches with and without the component outside the three extended isolated modes."""
from board_base import *
from mixed530 import verify,write_once,read_monitor
from paired_basis import aligned_indices
from postbeam import read_field,ortho_projector,BASIS,BFILES
from scipy.interpolate import RegularGridInterpolator
import numpy as np
from numpy.linalg import norm,eigh
ROLES=('live','blank')
CONTRAST=('guided','flip','fund','residual','X')
def ident(src,tier):return f'ctrl{src}_{tier}'
def mainpath(src,tier,case):return JOB/f'mix{src}_{tier}_{case}'
def paths(src,tier):return {(c,r):JOB/(ident(src,tier)+'_'+c+'_'+r)for c in CONTRAST for r in ROLES}
def serialize(path,x,y,w):
    x=len(x),x[0],x[-1];y=len(y),y[0],y[-1]
    tmp=path.with_suffix('.part')
    with tmp.open('w',encoding='ascii',newline='\n')as f:
        f.write('/rn,a,b/nx0/ls1\n/r,qa,qb\n')
        f.write(f'{x[0]} {x[1]:.11g} {x[2]:.11g} 0 OUTPUT_AMP_PHASE_3D Wavelength=1.31\n')
        f.write(f'{y[0]} {y[1]:.11g} {y[2]:.11g}\n')
        data=np.stack([abs(w.T),np.mod(np.angle(w.T,deg=True),360.)],axis=-1).reshape(x[0],2*y[0])
        np.savetxt(f,data,fmt='%.13E')
    replace_ready(tmp,path)
    _,_,F,z=read_field(path)
    assert z==0. and norm(F-w)/norm(w)<1.e-11
def surface(x,y):
    X,Y=np.meshgrid(x,y);w=[]
    for f in BFILES:
        u,v,a,_=read_field(BASIS/f)
        Q=RegularGridInterpolator((v,u),a,bounds_error=False,fill_value=0.)
        w.append(Q((Y,X)))
    return np.stack(w)
def decompose(src,tier):
    origin=mainpath(src,tier,'src');verify(origin,['out.fld','out.mon'])
    d=JOB/f'basis{src}_{tier}'
    assert jread(d/'task.json')['state']=='COMPLETED'
    meta=jread(origin/'meta.json')
    paths0=[Path(__file__),HERE/'board_base.py',HERE/'mixed530.py',HERE/'paired_basis.py',origin/'out.fld',
            origin/'out.mon',origin/'design.ind',origin/'task.json',origin/'meta.json',d/'extended_basis.npz',
            d/'checks.json',d/'task.json',*(BASIS/f for f in BFILES)]
    x,y,w,z=read_field(origin/'out.fld')
    h=meta['x_um'];area=h*h
    assert abs(z-meta['prefix_length_um'])<.001 and max(abs(x[1]-x[0]-h),abs(y[1]-y[0]-h))<1.e-7
    source=read_monitor(origin/'out.mon',8)
    raw=surface(x,y)
    Q0=norm(raw[0])**2*area
    Q=norm(w)**2*area;replay=Q/Q0
    # An independent check of RSoft's launch normalization, including interpolation at off-grid C.
    bright=source[-1,2];rel0=db(replay/bright)
    assert abs(rel0)<.01,(replay,bright,rel0,Q,Q0)
    with np.load(d/'extended_basis.npz')as D:
        ax=D['axis_um'];E=D['modes'][:,aligned_indices(y,ax),:][:,:,aligned_indices(x,ax)]
    S=E.reshape(3,-1);G=(S@S.T)*area
    val,U=eigh(G);assert max(abs(val-1.))<.01
    T=(U*val**-.5)@U.T@S;gram=(T@T.T)*area
    # Tie signs to the native monitor files on the same grid, not the FD solver's sign.
    overlap=T@raw.reshape(3,-1).T*area
    T*=np.sign(np.diag(overlap))[:,None]
    assert np.max(abs(gram-np.eye(3)))<1.e-10 and np.min(abs(np.diag(overlap)))>.99
    amps=(T@w.ravel())*area
    fields=(T*amps[:,None]).reshape((3,)+w.shape)
    guided=fields.sum(axis=0);fund,X,Y=fields
    residual=w-guided
    e=norm(T@residual.ravel())*area
    assert e<1.e-9
    vals={'raw':w,'guided':guided,'flip':fund-X-Y,'fund':fund,'residual':residual,'X':X,'Y':Y}
    nrm={k:norm(v)**2*area for k,v in vals.items()}
    assert max(abs(nrm['raw']-nrm['guided']-nrm['residual']),abs(nrm['guided']-nrm['flip']))<1.e-9
    P,cell,dev=ortho_projector(tuple(x),tuple(y))
    entries=[];target=paths(src,tier);arrays={'x_um':x,'y_um':y,'basis':T.reshape((3,)+w.shape),'amps':amps,'native_overlap':overlap}
    for role in ROLES:
        site=mainpath(src,tier,role)
        paths0.extend([site/'meta.json',site/'design.ind'])
        assert sha(site/'design.ind')==meta[role+'_design_sha']
    for key,v in vals.items():
        power=nrm[key];a=P@v.ravel()
        assert power>0
        record=dict(board=meta['board'],src=src,dst=meta['receiver'],tier=tier,component=key,power=power,
                    window_fraction=power/Q,prefix_equivalent=power/Q*bright,readout_fund_power=abs(a[0])**2,
                    readout_X_power=abs(a[1])**2,readout_Y_power=abs(a[2])**2,
                    readout_phase0_deg=np.angle(a[0],deg=True),readout_phaseX_deg=np.angle(a[1],deg=True),readout_phaseY_deg=np.angle(a[2],deg=True))
        arrays[key]=v;arrays[key+'_readout']=a
        if key in CONTRAST:
            launch=Path('launch_'+key+'.fld')
            serialize(launch,x,y,v)
            record.update(incident_sha=sha(launch))
            for role in ROLES:
                branch=target[key,role]
                parent=mainpath(src,tier,role)
                for f in ['design.ind',*BFILES]:write_once(branch/f,(parent/f).read_bytes())
                write_once(branch/'incident.fld',launch.read_bytes())
                jwrite(branch/'control.json',dict(**record,role=role,design_sha=sha(parent/'design.ind'),
                      original_sha=sha(origin/'out.fld'),generated_variant=True,reference='same primary entrance and window, projected controls only'))
        entries.append(record)
    cwrite('launches.csv',entries)
    np.savez_compressed('components.npz',**arrays)
    cwrite('sources.csv',manifest(paths0))
    x0=db(nrm['residual']/Q)
    jwrite('checks.json',dict(source=src,tier=tier,window_power=Q,basis_on_mesh_power=Q0,normalized_readback=replay,
        monitor_window=bright,reconstructed_minus_monitor_db=rel0,monitor_amplitude_scale=np.sqrt(bright/Q),
        gram_defect_pre=np.max(abs(val-1.)),gram_defect_post=np.max(abs(gram-np.eye(3))),residual_overlap_norm=e,
        clipping_residual_db=x0,fd_odd_fraction=(nrm['X']+nrm['Y'])/nrm['guided'],
        fd_X_fraction=nrm['X']/nrm['guided'],fd_Y_fraction=nrm['Y']/nrm['guided'],nominal_endpoint=False,
        note='residual includes radiation, evanescent components, field precision and basis mismatch. No interpretation as radiation alone.'))
def prepare(src,tier,priority):
    batch=ident(src,tier);d=paths(src,tier)
    source=mainpath(src,tier,'src');meta=jread(source/'meta.json');dz=meta['local_dz_um']
    assert meta['src_window']==meta['local_window'] and meta['source']==src and meta['tier']==tier
    items=[(batch+'_setup','paired_control.py',['build',str(src),tier],['checks.json','components.npz','launches.csv',*['launch_'+k+'.fld'for k in CONTRAST]],
            dict(priority=9.34,lane='post',ram=575,deps=[f'board_basis{src}_{tier}',f'board_mix{src}_{tier}_join']))]
    for i,((key,side),dst)in enumerate(d.items()):
        items.append((dst.name,'',[],['out.fld','out.mon'],dict(lane='cpu',ram=196,timeout=14400,priority=priority+i/1000,
              cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1',f'monitor_step_size={dz}'],
              deps=['board_'+batch+'_setup',f'board_mix{src}_{tier}_idx_{side}'],group='native_mixed530',limit=2)))
    print(feed(batch+'_launch',items))
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare(int(sys.argv[2]),sys.argv[3],float(sys.argv[4]))
    if sys.argv[1]=='build':decompose(int(sys.argv[2]),sys.argv[3])
