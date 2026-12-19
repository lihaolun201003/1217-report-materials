"""Short-arc transport and signed odd-subspace response at nearest 3D contact stations."""
from board_base import *
from signed_basis import Lookup,as_mat,DB0,REF,RAD
from witness_joint import casepath
from spatial import derive
from collections import defaultdict
import numpy as np
from numpy.linalg import norm
def T(a):return a.swapaxes(-1,-2)
def dot(x,y):return np.sum(x*y,axis=-1)
def sel(tag,lvl=28):return casepath(tag,lvl)/'complex_states.npz'
def job(tag):
    return ('orient_'+tag,'signed_frame.py',[tag],
       ['samples.npz','anchors.csv','checks.json','sources.csv'],
       dict(lane='num',group='board_frame',limit=1,priority=18.91,ram=920,
            deps=['board_near_all_complete','board_signed_basis','board_structure_v1']))
def basis(near,tag):
    ids=near['source']-1;n=len(ids);q=near['station_um']*.001
    p=[];e=np.full(n,-1,dtype=int)
    order=np.argsort(ids,kind='stable');loc=np.r_[0,np.cumsum(np.bincount(ids,minlength=1024))]
    for i,r in enumerate(load(tag)):
        assert archive_id(tag,r)==near['route_signatures'][i]
        data=derive(r['parts'])['analytic']
        qa=order[loc[i]:loc[i+1]]
        e[qa]=np.searchsorted(np.array([t['s1_mm']for t in data[:-1]]),q[qa])+len(p)
        p.extend(data)
    assert np.all(e>=0)
    col=lambda key:np.array([t[key]for t in p])[e]
    h=q-col('s0_mm');assert h.min()>-1e-6 and np.max(q-col('s1_mm'))<1.e-6
    P=col('p');t=col('t')
    x=col('frame_x');y=col('frame_y');kx=col('kx_mm_inv');ky=col('ky_mm_inv')
    k=np.hypot(kx,ky);kn=np.maximum(k,1.e-14);angle=h*k;u=np.sin(angle);w=2.*np.sin(.5*angle)**2
    a=kx/kn;b=ky/kn
    v=a[:,None]*x+b[:,None]*y
    pts=P+(np.sinc(angle/np.pi)*h)[:,None]*t+(w/kn)[:,None]*v
    trp=-u[:,None]*t-w[:,None]*v
    x=x+a[:,None]*trp;y=y+b[:,None]*trp;t=t*(1.-w)[:,None]+v*u[:,None]
    defect=norm(np.cross(x,y)-t,axis=-1)
    err=norm(pts-near['xyz_mm'],axis=-1)*1.e3
    assert max(err)<5.e-4 and max(defect)<1.e-7,(max(err),max(defect))
    return np.stack((x,y,t),axis=-1),k,err,defect
def frame(tag,near):
    E,curvature,pose,defect=basis(near,tag);rev=near['reverse_index0']
    D=(near['xyz_mm'][rev]-near['xyz_mm'])*1.e3
    d=near['gap_um'];assert max(abs(norm(D,axis=1)-d))<.0001
    A=E[:,:,:2];t=E[:,:,2];b=t[rev]
    ct=dot(t,b);ang=np.rad2deg(np.arccos(np.clip(ct,-1.,1.)))
    deviation=abs(ct-np.cos(np.deg2rad(near['angle_deg'])))
    # Save both angles independently. The local tangent is used in the gate.
    axial=dot(t,D);axial_max=np.maximum(abs(axial),abs(axial[rev]))
    valid=near['stress_mask']&(d>=49.95)&(d<=100.0001)
    active=valid&(ang<=5.+1.e-7)&(axial_max<.05*d)
    assert np.array_equal(active,active[rev]) and active.sum()>0
    keep=np.flatnonzero(active);index=np.full(len(rev),-1,dtype=int);index[keep]=np.arange(len(keep));P=index[rev[keep]]
    assert np.array_equal(P[P],np.arange(len(P)))
    # Transport source X,Y along the shortest arc on the tangent sphere and change to the receiver's frame.
    # Transported x' = x - (x dot t')/(1 + t dot t') * (t + t'). Same for y.
    U=A[keep];V=A[rev[keep]];v=t[keep];w=b[keep]
    shift=(np.einsum('nia,ni->na',U,w)/(1.+ct[keep,None]))[:,None,:]
    Q=T(V)@(U-(v+w)[:,:,None]*shift)
    orth=norm(T(Q)@Q-np.eye(2),axis=(1,2));dual=norm(Q[P]-T(Q),axis=(1,2))
    assert max(orth)<1.e-7 and max(dual)<1.e-7 and np.linalg.det(Q).min()>.999999
    # Direction of the nearest displacement seen in each local normal plane.
    xy=np.einsum('nia,ni->na',U,D[keep]);z=d[keep];x,y=xy.T
    assert min(norm(xy,axis=1)/z)>.998
    kernel=Lookup()
    K=kernel(z,x,y);C=as_mat(K)
    # Average the two local views symmetrically. No actual angular or phase-mismatch correction.
    left=Q@C;right=C[P]@Q;H=.5*(left+right)
    coeff=.5*(K[:,0]+K[P,0]);err0=norm(H[P]-T(H),axis=(1,2))
    assert max(err0)<1.e-7 and max(norm(H,2,axis=(1,2)))<1.0001
    azimuth=np.rad2deg(np.arctan2(y,x))
    full=active.copy();full[keep]=axial_max[keep]<=1.e-3
    section=full&(near['sense']==1)&(near['flat_overlap_um']>1.e-7)
    raw=dict(station_row0=keep,reverse_row0=P,source=near['source'][keep],receiver=near['receiver'][keep],
             anchor_index0=near['anchor_index0'][keep],gap_um=z,source_frame=E[keep],station_um=near['station_um'][keep],
             local_dxy_um=xy,source_axial_um=axial[keep],max_axial_um=axial_max[keep],source_curvature_mm_inv=curvature[keep],
             angle_deg=ang[keep],azimuth_deg=azimuth,area_class_index0=near['contact_class'][keep],
             class_names=near['class_names'],flat_overlap_um=near['flat_overlap_um'][keep],
             strict=full[keep],exact_co=section[keep],normal_transport=Q,k0_ratio=coeff,
             odd_ratio=H,odd_left=left,odd_right=right,angular_locality_defect=norm(left-right,2,axis=(1,2)))
    stats=dict(board=tag,directed_near=len(rev),noncrossing=int(valid.sum()),max_pose_error_um=max(pose),
       max_frame_defect=max(defect),max_tangent_cosine_record_difference=max(deviation),eligible_with_axial_slack=len(keep),
       strict_common_normal=int(full.sum()),nearest_exact_co=int(section.sum()),orthogonality_defect=max(orth),
       transport_duality=max(dual),symmetrized_operator_duality=max(err0),peak_operator_singular=max(norm(H,2,axis=(1,2))),
       max_local_view_difference=max(raw['angular_locality_defect']),applicable='nearest noncrossing, d<=100 um, angle <=5 degrees',
       primary_gate='nearest pair, maximum longitudinal residual 0.001 um. Secondary gate relaxes to 5% of separation.',
       exclusions='opposed tangents, larger angles, distant contacts, additional same-pair regions, radiation, phase mismatch, cross-family terms',
       tier='signed_nearest_orientation_diagnostic',absolute_valid=False)
    return raw,stats
def known(tag,raw):
    data=cread(REF);master=cread(JOB/'sections/events.csv')
    source={};refs={};rows=[]
    for r,k in zip(master,data):
        if r['board']!=tag:continue
        assert k['board']==tag and k['event']==r['event']
        key=int(r['source']),int(r['receiver'])
        source.setdefault(key,[]).append((r,k))
    T0=raw['station_um'];ref=Lookup();env=ref.env
    for i in np.flatnonzero(raw['exact_co']):
        j=int(raw['reverse_row0'][i]);a=int(raw['source'][i]);b=int(raw['receiver'][i]);p=[]
        for r,k in source.get((a,b),[]):
            L=float(r['length_um'])
            ds=T0[i]-(float(r['source_entry_mm'])*1.e3+.5*L)
            dr=T0[j]-(float(r['receiver_entry_mm'])*1.e3+.5*L)
            if max(abs(ds),abs(dr),abs(L-raw['flat_overlap_um'][i]))<.001:p.append((r,k))
        assert len(p)<=1
        if not p:continue
        r,k=p[0];e=env(float(k['gap_um']))if 'gap_um'in k else env(float(r['gap_um']))
        b0=float(k['k0_um_inv']);b1=np.array([float(k[t+'_um_inv'])for t in ['kxx','kxy','kxy','kyy']]).reshape(2,2)
        err=abs(raw['k0_ratio'][i]*e[0]/b0-1.)
        err1=norm(raw['odd_ratio'][i]*e[1]-b1,2)/norm(b1,2)
        assert err<1.e-5 and err1<1.e-5,(err,err1,r)
        rows.append(dict(board=tag,source=a,receiver=b,event=r['event'],row0=i,
                 section_um=raw['flat_overlap_um'][i],gap_um=raw['gap_um'][i],dx_um=raw['local_dxy_um'][i,0],
                 dy_um=raw['local_dxy_um'][i,1],relative_0=err,relative_odd=err1))
    assert len(rows)>0
    return rows
def run(tag):
    files=[Path(__file__),HERE/'board_base.py',HERE/'signed_basis.py',HERE/'witness_joint.py',HERE/'witness_states.py',
      SCRIPTS/'spatial.py',BOARDS[tag],sel(tag),DB0/'checks.json',DB0/'kernel.npz',REF,RAD,JOB/'sections/events.csv']
    with np.load(sel(tag),allow_pickle=False)as f:
        keep=['source','receiver','reverse_index0','station_um','xyz_mm','route_signatures','gap_um','angle_deg',
              'stress_mask','contact_class','class_names','anchor_index0','sense','flat_overlap_um']
        near={k:f[k]for k in keep}
    data,stats=frame(tag,near)
    refs=known(tag,data);stats.update(same_midpoint_co_controls=len(refs),
        same_midpoint_max_0=max(v['relative_0']for v in refs),same_midpoint_max_odd=max(v['relative_odd']for v in refs))
    np.savez_compressed('samples.npz',**data)
    cwrite('anchors.csv',refs);cwrite('sources.csv',manifest(files));jwrite('checks.json',stats)
if __name__=='__main__':run(sys.argv[1])
