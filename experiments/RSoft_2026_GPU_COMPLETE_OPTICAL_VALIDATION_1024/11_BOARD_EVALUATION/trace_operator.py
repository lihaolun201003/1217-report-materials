"""Signed, equal-mode-family directional overlap along each local centerline, with explicit beat phases."""
from board_base import *
from trace_geometry import Chart,dot,T
from signed_far import OUT,Tail
from signed_basis import as_mat
import numpy as np
from numpy.linalg import norm
from numpy.polynomial.legendre import leggauss
import time
CONFIG={'C':(6,185.,1.5),'M':(10,122.,1.15),'F':(14,75.,.95),'U':(18,48.,.9)}
WINDOW=(140.,180.,220.)
def job(tag,k):
    return ('trace_'+tag+'_'+k,'trace_operator.py',[tag,k],
       ['checks.json','operators.npz','channels.csv','starts.csv','sources.csv','example_profiles.npz'],
       dict(lane='num',group='board_tube_op',limit=1,priority=19.34+.014*list(CONFIG).index(k),ram=514,
         deps=['board_signed_far','board_traj_geom_'+tag]))
def get(tag):
    d=JOB/f'traj_geom_{tag}'
    with np.load(d/'curve.npz',allow_pickle=False)as f:data={k:f[k]for k in f.files}
    return data,Chart(data['packed'])
def mapping(C,q,key,s,frame=False):
    i=q['source'][key];j=q['receiver'][key]
    s0=q['station_um'][key];t0=q['station_um'][q['reverse_row0'][key]]
    t,d,out,err,A,B=C.project(i,j,s,t0+s-s0,frame)
    assert max(abs(err))<.001 and min(d)>49.9 and max(d)<225., (min(d),max(d),max(abs(err)))
    c=dot(A[1],B[1]);dep=1.-dot(A[0]-B[0],B[2])
    assert min(c)>.75 and min(dep)>.95
    return t,d,c,c/dep,A,B
def subdivide(ij,lo,hi,n,special):
    idx=np.repeat(np.arange(len(ij)),n)
    level=np.arange(len(idx))-np.r_[0,np.cumsum(n)][idx]
    w=(hi-lo)[idx]/n[idx]
    a=lo[idx]+level*w
    return ij[idx],a,a+w,special[idx]
def panels(q,C,k,selected=None,keep_straight=True):
    n,h,g=CONFIG[k]
    elem=q['knots'];a=elem[:,0].astype(int);co=elem[:,3].astype(bool)
    keep=np.ones(len(a),bool)if selected is None else selected[a]
    a,lo,hi,co=a[keep],elem[keep,1],elem[keep,2],co[keep]
    if not keep_straight:co[:]=False
    num=np.maximum(1,np.ceil((hi-lo)/h).astype(int));num[co]=1
    a,lo,hi,co=subdivide(a,lo,hi,num,co)
    rate=np.zeros_like(lo)
    for s in (lo,.5*(lo+hi),hi):
        for m in range(0,len(a),18000):
            sl=slice(m,m+18000);t,d,c,u,*_=mapping(C,q,a[sl],s[sl])
            rate[sl]=np.maximum(rate[sl],np.abs(1.-u))
    # The support includes tilted flanks. Increase the quadrature density where axial phases are fastest.
    variation=(hi-lo)*(7.213*rate+.017)
    number=np.maximum(1,np.ceil(variation/(g*n)).astype(int))
    number[co]=1
    a,lo,hi,co=subdivide(a,lo,hi,number,co)
    return a,lo,hi,co
def nodes(idx,lo,hi,co,n):
    a,b=leggauss(n);ordinary=~co;idx0=idx[ordinary]
    l=lo[ordinary];r=hi[ordinary];scale=.5*(r-l)
    u=(.5*(r+l)[:,None]+scale[:,None]*a).ravel()
    w=(scale[:,None]*b).ravel()
    ids=np.r_[np.repeat(idx0,n),idx[co]]
    pos=np.r_[u,.5*(lo[co]+hi[co])];weights=np.r_[w,hi[co]-lo[co]]
    typ=np.r_[np.zeros(len(u),bool),np.ones(co.sum(),bool)]
    order=np.lexsort((pos,ids))
    return ids[order],pos[order],weights[order],typ[order]
def gate(d,a):return .5-.5*np.cos(np.pi*np.clip((a-d)/20.,0.,1.))
def reduce(idx,k,dst):
    first=np.r_[0,np.flatnonzero(np.diff(idx))+1]
    dst[idx[first]]+=np.add.reduceat(k,first,axis=0)
def evaluate(C,q,model,key,s,w,co):
    t,d,ct,rate,A,B=mapping(C,q,key,s,True)
    s0=q['station_um'][key];t0=q['station_um'][q['reverse_row0'][key]]
    c0=(s-s0)-(t-t0)
    if co.any():
        assert max(abs(c0[co]))<.001 and min(ct[co])>1.-1.e-7
        c0[co]=0.
    a=A[1];b=B[1];U=A[3];V=B[3]
    Q=T(V)@(U-(a+b)[:,:,None]*(np.einsum('nia,ni->na',U,b)/(1.+ct[:,None]))[:,None,:])
    orth=norm(T(Q)@Q-np.eye(2),axis=(1,2));assert max(orth)<1.e-7
    xy=np.einsum('nia,ni->na',U,B[0]-A[0])
    K=model(np.clip(d,49.9,222.),*xy.T)
    H=Q@as_mat(K)
    raw=np.zeros((len(s),3,3));raw[:,0,0]=K[:,0];raw[:,1:,1:]=H
    y=raw*np.exp(1j*model.b[None,None,:]*c0[:,None,None])
    unclamped=np.column_stack([K[:,0],norm(H,2,axis=(1,2))])
    return t,d,ct,rate,c0,raw,y,unclamped,xy
def controls(tag):
    # Fixed chart profiles for the leading geometry candidates and user-designated pairs.
    return set(PRIORITY.get(tag,[]))|set([(742,738),(221,162),(578,602),(650,678),(329,185),(406,201),(476,455),(205,226)])
def run(tag,k):
    tick=time.perf_counter()
    p=JOB/('traj_geom_'+tag);e=JOB/('sresp_'+tag)
    files=[Path(__file__),HERE/'board_base.py',HERE/'trace_geometry.py',HERE/'signed_basis.py',HERE/'signed_far.py',
      p/'curve.npz',p/'intervals.csv',p/'task.json',OUT/'kernel.npz',OUT/'checks.json',OUT/'task.json',
      e/'powers.npz',e/'samples.csv',e/'task.json']
    q,C=get(tag);N=len(q['source']);rev=q['reverse_row0']
    model=Tail()
    idx,lo,hi,co=panels(q,C,k)
    count=np.bincount(idx,minlength=N)
    key,s,w,straight=nodes(idx,lo,hi,co,CONFIG[k][0])
    assert (count>0).all() and max(abs(np.bincount(key,weights=w,minlength=N)-(q['bounds'][:,1,0]-q['bounds'][:,0,0])))<1.e-6
    raw=np.zeros((N,3,3));abs_integral=np.zeros((N,2))
    phase={a:np.zeros((N,3,3),complex)for a in WINDOW}
    primary=np.zeros((N,3,3),complex)
    ref=np.zeros((N,3,3),complex)
    files0=controls(tag);watch=np.array([(i,j)in files0 or(j,i)in files0 for i,j in zip(q['source'],q['receiver'])])
    saved=[];probes=[]
    minimum=np.full(N,1.e7);maximum=np.zeros(N);error=np.zeros(N);wobble=np.zeros(N)
    print('rows',N,'panels',len(idx),'nodes',len(key),'wall',round(time.perf_counter()-tick,2),flush=True)
    for m in range(0,len(key),18000):
        sl=slice(m,m+18000);row=key[sl];u=s[sl];wt=w[sl]
        t,d,a,r,dt,U,H,V,xy=evaluate(C,q,model,row,u,wt,straight[sl])
        width=wt*gate(d,180.)
        np.minimum.at(minimum,row,d);np.maximum.at(maximum,row,np.rad2deg(np.arccos(np.clip(a,-1.,1.))))
        np.maximum.at(error,row,abs(dt));np.maximum.at(wobble,row,abs(r-1.))
        reduce(row,width[:,None,None]*U,raw)
        reduce(row,width[:,None]*V,abs_integral)
        for bound in WINDOW:
            reduce(row,H*(wt*gate(d,bound))[:,None,None],phase[bound])
        reduce(row,H*(width*straight[sl])[:,None,None],primary)
        reduce(row,U*(width*np.exp(1j*7.194486992953725*dt))[:,None,None],ref)
        take=watch[row]
        if np.any(take):
            saved.append(np.column_stack([row,u,t,wt,d,a,r,dt,xy[:,0],xy[:,1],straight[sl]])[take])
            probes.append(H[take])
    assert np.max(abs(minimum-q['gap_um']))<.015,(tag,np.max(abs(minimum-q['gap_um'])))
    arrays={f'signed_{int(a)}':1j*b for a,b in phase.items()};arrays.update(no_longitudinal=1j*raw,carrier_only=1j*ref,straight_only=1j*primary)
    start=[];rows=[]
    with np.load(e/'powers.npz',allow_pickle=False)as sresp:
        ik=q['broad_row0'];f=sresp['h28w_incident'][ik];R=sresp['h28w_receiver_suffix'][ik]
        assert np.array_equal(q['source'],sresp['source'][ik])
    dist=(q['station_um']+C.L[q['receiver']]-q['station_um'][rev])*.001
    att=10**(-.005*dist/20.)
    for which,M in [('source',arrays['signed_180']),('receiver',-T(arrays['signed_180'][rev]).conj())]:
        w0=-T(arrays['no_longitudinal'][rev]).conj()if which=='receiver'else arrays['no_longitudinal']
        z=np.einsum('nij,nj->ni',M,f);y=np.einsum('nij,nj->ni',R,z)
        z0=np.einsum('nij,nj->ni',w0,f);y0=np.einsum('nij,nj->ni',R,z0)
        for i in range(N):
            rows.append(dict(board=tag,source=q['source'][i],receiver=q['receiver'][i],trace_row0=i,tier=k,
             chart=which,nearest_exact_co=q['exact_co'][i],path_mm=dist[i],
             projected_local_db=db(norm(z[i])**2),port_pre_alpha_db=db(norm(y[i])**2),
             port_db=db(norm(y[i])**2*att[i]**2),port0_db=db(abs(y[i,0]*att[i])**2),
             unphased_port_db=db(norm(y0[i])**2*att[i]**2),phase_change_db=db(norm(y[i])**2/norm(y0[i])**2),
             absolute_valid=False))
    for i in range(N):
        start.append(dict(board=tag,source=q['source'][i],receiver=q['receiver'][i],trace_row0=i,level=k,panels=count[i],
           geometry_um=q['gap_um'][i],nearby_um=minimum[i],widest_yaw_deg=maximum[i],peak_relative_axial_speed=wobble[i],
           peak_path_difference_um=error[i],absolute_fund_amplitude=abs_integral[i,0],absolute_odd_amplitude=abs_integral[i,1],
           launched_odd_fraction=norm(f[i,1:])**2/norm(f[i])**2,absolute_valid=False))
    for col in ('source','receiver','reverse_row0','broad_row0','station_um','gap_um','exact_co','angle_deg'):arrays[col]=q[col]
    arrays.update(abs_integral=abs_integral,path_mm=dist,beta=model.b)
    np.savez_compressed('operators.npz',**arrays)
    names=['trace_row0','s_um','t_um','weight_um','d_um','cos_angle','dt_ds','relative_path_um','source_x_um','source_y_um','co_middle']
    np.savez_compressed('example_profiles.npz',columns=np.array(names),samples=np.vstack(saved)if saved else np.empty((0,len(names))),
       raw_signed_per_um=np.concatenate(probes)if probes else np.empty((0,3,3)))
    cwrite('channels.csv',rows);cwrite('starts.csv',start);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,tier=k,directed=N,panels=len(idx),quadrature_stations=len(key),maximum_yaw_deg=max(maximum),
       peak_absolute_odd_amplitude=max(abs_integral[:,1]),largest_gap_sampling_um=max(abs(minimum-q['gap_um'])),seconds=time.perf_counter()-tick,
       normalization='first-order local matrix, equal-family transfer with axial phase and transported odd basis. Incoming and suffix fields at nearest station.',
       phase='exp(+i beta (source relative station - receiver relative station)), receiver view is negative conjugate transpose of reverse source view',
       radial='20 um raised cosine taper ending at 140, 180 or 220 um. No far clamp. Charts stop at first resolved outer crossing.',
       no_claim='no cross-family or tilt within core, no radiation, no station-dependent modal evolution, no endpoint reflection, no unobserved neighbors',
       absolute_valid=False))
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
