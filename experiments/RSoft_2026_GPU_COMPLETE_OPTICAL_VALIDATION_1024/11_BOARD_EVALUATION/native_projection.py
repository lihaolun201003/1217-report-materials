"""Reconstruct sampled launch power and check receive monitor projections against the complex .fld files."""
from board_base import *
from paired_control import mainpath,verify,read_field,BASIS,BFILES,read_monitor,surface
from scipy.interpolate import RegularGridInterpolator
import numpy as np
from numpy.linalg import norm,eigh
def qpow(x):return float(np.vdot(x,x).real)
def basis_files():
    out=[]
    for f in BFILES:
        x,y,w,_=read_field(BASIS/f)
        out.append(RegularGridInterpolator((y,x),w,bounds_error=False,fill_value=0.))
    return out
def sample(g,X,Y):
    return np.stack([f((Y,X)).ravel()for f in g])
def readset(U,h):
    # U stores one mode per row. Whiten left-acting rows with U U^H.
    G=U@U.conj().T*h*h
    a,V=eigh(G);assert a.min()>.8 and a.max()<1.2
    Z=((V*a**-.5)@V.conj().T)@U
    assert np.max(abs(Z.conj()@Z.T*h*h-np.eye(len(U))))<1.e-8
    return Z,float(np.max(abs(G-np.eye(len(U)))))
def extended_basis(src,tier,files):
    if tier=='U':return None
    level='C' if tier=='C' else 'M'
    d=JOB/f'basis{src}_{level}'
    assert jread(d/'task.json')['state']=='COMPLETED'
    files.extend([d/'task.json',d/'extended_basis.npz',d/'checks.json'])
    with np.load(d/'extended_basis.npz') as z:
        modes=z['modes'];axis=z['axis_um']
        return [RegularGridInterpolator((axis,axis),w,bounds_error=False,fill_value=0.)for w in modes]
def measures(X,Y,H,meta,pos,h,short,wide):
    x,y=pos[:2];ps=np.array(meta['real_geometry']['points'])
    R=(ps[1,:2]-ps[0,:2])/ps[1,2]
    dx,dy=X-x,Y-y
    slope=norm(R);co=1./np.sqrt(1+slope**2)
    tilt=(dx*R[0]+dy*R[1])*co
    gx,gy=dx.copy(),dy.copy()
    if slope>1e-10:
        gx+=tilt*(co-1.)*R[0]/(co*slope**2)
        gy+=tilt*(co-1.)*R[1]/(co*slope**2)
    P=sample(short,dx,dy);U,g=readset(P,h)
    normP=P/norm(P,axis=1)[:,None]/h
    out=[]
    for ref,q in [('n15',1.5),('n15035',1.5035),('untilted',0.),('opposite',-1.5)]:
        phase=np.exp(1j*2.*np.pi/1.31*q*tilt.ravel())
        out.append((ref+'_monitor_shape',normP*phase,g))
        if ref=='n15':
            out.append((ref+'_orthogonal',U*phase,g))
            A=sample(short,gx,gy)
            S,t=readset(A,h)
            out.append((ref+'_rotated',S*phase,t))
            if wide is not None:
                V=sample(wide,gx,gy)*phase
                W,u=readset(V,h)
                out.append(('extended_only',W,u))
                S0,_=readset(sample(wide,X,Y),h)
                Z=V-(V@S0.conj().T*h*h)@S0
                WW,w=readset(Z,h)
                out.append(('extended_remove_source',WW,w))
    return out
def project(src,tier):
    origin=mainpath(src,tier,'src')
    paths=[Path(__file__),HERE/'board_base.py',HERE/'paired_control.py',SCRIPTS/'postbeam.py',
           origin/'design.ind',origin/'out.mon',origin/'out.fld',origin/'task.json',origin/'meta.json',*(BASIS/f for f in BFILES)]
    verify(origin,['out.mon','out.fld'])
    meta=jread(origin/'meta.json');h=meta['x_um'];q0=read_monitor(origin/'out.mon',8)
    x,y,w,z=read_field(origin/'out.fld');start=surface(x,y)
    input_power=qpow(start[0])*h*h;prefix_power=qpow(w)*h*h
    replay=prefix_power/input_power
    err=db(replay/q0[-1,2]);assert abs(err)<.01
    sx=meta['real_geometry']['points']
    header=dict(source=src,receiver=meta['receiver'],tier=tier,x_um=h,dz_um=meta['local_dz_um'],pad_um=meta['nominal_pad_um'])
    rows=[];powers=[];short=basis_files();wide=extended_basis(src,tier,paths)
    for role in ('live','blank'):
        d=mainpath(src,tier,role);verify(d,['out.fld','out.mon'])
        assert sha(d/'incident.fld')==sha(origin/'out.fld')
        paths.extend([d/name for name in ('out.fld','out.mon','task.json','design.ind','incident.fld')])
        x1,y1,w1,z1=read_field(d/'out.fld');a=read_monitor(d/'out.mon',14)
        assert abs(z1-sx[-1][2])<.05
        X,Y=np.meshgrid(x1,y1)
        if x1.shape==x.shape and y1.shape==y.shape and np.allclose(x1,x)and np.allclose(y1,y):w0=w.copy()
        else:
            assert tier=='Mcompact'
            I=RegularGridInterpolator((y,x),w,bounds_error=False,fill_value=0.)
            w0=I((Y,X))
        init=qpow(w0)*h*h;last=qpow(w1)*h*h
        q=last/init
        powers.append(dict(**header,side=role,source_sampled_power=input_power,raw_prefix_window=prefix_power,
            prefix_monitor_window=q0[-1,2],prefix_raw_minus_monitor_db=db(prefix_power/q0[-1,2]),
            prefix_norm_restored=replay,prefix_restored_minus_monitor_db=err,branch_sampled_power=init,
            branch_sampled_vs_prefix_db=db(init/prefix_power),branch_raw_end_power=last,branch_monitor_end=a[-1,2],
            branch_final_norm_restored=q,branch_restored_minus_monitor_db=db(q/a[-1,2]),
            input_to_output_ratio=last/input_power,full_monitor_ratio=q0[-1,2]*a[-1,2],
            end_to_end_window_error_db=db(last/input_power/(q0[-1,2]*a[-1,2])),
            full_route_completed=False,absolute_valid=False))
        for station,H,m,p in [('in',w0,a[0],sx[0]),('out',w1,a[-1],sx[-1])]:
            ref=np.sqrt(m[8:11])*np.exp(1j*np.deg2rad(m[11:14]))
            denom=qpow(ref)
            for label,W,dev in measures(X,Y,H,meta,p,h,short,wide):
                c=(W.conj()@H.ravel())*(h*h/np.sqrt(init));v=qpow(c)
                mismatch=norm(ref-c)/max(norm(ref),1.e-20)
                rows.append(dict(**header,side=role,section_plane=station,projector=label,station_um=p[2],gram_defect=dev,
                    monitor_power=denom,independent_power=v,monitor_db=db(denom),independent_db=db(v),
                    difference_db=db(v/denom) if denom else None,absolute_power_difference=v-denom,complex_relative_error=mismatch,
                    relative_conjugated_error=norm(ref.conj()-c)/max(norm(ref),1.e-20),
                    normalized_to_launch=True,phase_zero='native reference, no global phase fit',fundamental=qpow(c[:1]),
                    odd_X=qpow(c[1:2]),odd_Y=qpow(c[2:]),physical_valid=False))
    cwrite('powers.csv',powers);cwrite('projections.csv',rows);cwrite('sources.csv',manifest(paths))
    nom=[x for x in rows if x['projector']=='n15_monitor_shape']
    jwrite('checks.json',dict(**header,physical_status='UNRESOLVED',native_end=False,
         largest_end_to_end_window_error_db=max(abs(r['end_to_end_window_error_db'])for r in powers),
         largest_readout_delta_db=max(abs(r['difference_db'])for r in nom if r['difference_db']is not None),
         largest_readout_complex_relative_error=max(r['complex_relative_error']for r in nom),
         comparison='project each monitor basis on the sampled field. Normalize the raw file by power on the actual launch grid',
         alternatives='tilt sign and index, tilted coordinate projection and separately orthogonalized extended receive basis',
         caution='independent receiver basis choices test sensitivity only. No subtraction of blank or nearby source in primary data.'))
if __name__=='__main__':project(int(sys.argv[1]),sys.argv[2])
