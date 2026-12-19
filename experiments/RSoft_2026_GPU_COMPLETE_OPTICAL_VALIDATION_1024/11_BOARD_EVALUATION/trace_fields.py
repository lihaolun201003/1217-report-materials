"""Full 3 by 3 local scalar overlap using both curved core volumes, signed forward source and receiver frames."""
from board_base import *
from trace_operator import get,panels,nodes,gate,mapping,CONFIG,WINDOW,reduce,T,dot
from angular_basis import MODE,mesh,tail
from history_xt import table
import numpy as np
from numpy.linalg import norm
import time
CHOICES={
 'O2':[(742,738),(221,162),(578,602),(650,678),(329,185),(406,201),(178,391),(323,197)],
 'Z1778':[(476,455),(500,494),(312,324)],
 'Z2177':[(205,226),(408,165),(367,196)],
 'O6':[(650,678),(130,122)],
}
MESH={'C':(11,10),'M':(16,14),'F':(22,16),'U':(28,18)}
def job(tag,k):
    return ('curve_'+tag+'_'+k,'trace_fields.py',[tag,k],
       ['checks.json','selected.csv','channels.csv','observables.npz','increments.npz','sources.csv'],
       dict(lane='num',group='board_explicit_core',limit=1,priority=19.265+.07*list(CONFIG).index(k),ram=507,
         deps=['board_signed_gauge','board_traj_geom_'+tag,'board_angular_basis'],timeout=28800))
def project(C,q,key,s,t,A,B,uu,vv):
    # Coordinates of each emitting-core quadrature point in the receiving frame at its actual normal projection.
    u,v=uu[None,:],vv[None,:]
    p,ta,ka,X,aidx=A;x,tb,kb,Y,bidx=B
    D=p-x;U=X[:,:,0];V=X[:,:,1]
    def line(e):
        return dot(D,e)[:,None]+u*dot(U,e)[:,None]+v*dot(V,e)[:,None]
    a=line(tb);b=line(kb);k=norm(kb,axis=1)[:,None]
    # Projection on a circle of curvature k. arcs have radius at least 15 mm.
    den=1.-b;assert np.min(den)>.95
    h=np.arctan2(a*k,den)/np.maximum(k,1.e-22);h=np.where(k==0.,a,h)
    r=-a*a/(np.hypot(den,k*a)+den)
    dx=line(Y[:,:,0])+dot(kb,Y[:,:,0])[:,None]*r
    dy=line(Y[:,:,1])+dot(kb,Y[:,:,1])[:,None]*r
    # Account for crossings of receiver primitive joints in the interior of the source aperture.
    clip=(t[:,None]+h<C.pack[bidx,2,None])|(t[:,None]+h>C.pack[bidx,3,None])
    a1,a2=np.nonzero(clip)
    # Also recompute a fixed distributed sample with an independent numerical projection.
    more=np.arange(0,clip.size,641);b1,b2=np.unravel_index(more,clip.shape)
    m=np.r_[a1,b1];n=np.r_[a2,b2];dest=q['receiver'][key[m]]
    pts=p[m]+U[m]*uu[n,None]+V[m]*vv[n,None]
    base=t[m]
    trial=base.copy()
    for _ in range(6):
        p0,t0,k0=C.state(dest,trial);off=pts-p0
        disp=dot(t0,off)/(1.-dot(off,k0))
        trial=np.clip(trial+disp,0.,C.L[dest])
        if max(abs(disp))<2.e-8:break
    p0,t0,k0,E,_=C.state(dest,trial,True);off=pts-p0
    qu=dot(off,E[:,:,0]);qv=dot(off,E[:,:,1])
    assert max(abs(dot(off,t0)))<1.e-6
    a0=len(a1)
    for direct,out in ((qu,dx),(qv,dy),(trial-base,h)):
        out[a1,a2]=direct[:a0]
    err=max(max(abs(direct[a0:]-out[b1,b2]))for direct,out in ((qu,dx),(qv,dy),(trial-base,h)))
    assert err<1.e-5,err
    jac=1.-dot(ka,U)[:,None]*u-dot(ka,V)[:,None]*v
    assert np.min(jac)>.999 and np.max(jac)<1.001
    return dx,dy,h,jac,err,len(b1),len(a1)
def single(C,q,D,core,key,s,w,straight,order):
    uu,vv,phi=core
    t,d,ct,r,A,B=mapping(C,q,key,s,True)
    s0=q['station_um'][key];t0=q['station_um'][q['reverse_row0'][key]]
    dx,dy,h,jac,err,checks,across=project(C,q,key,s,t,A,B,uu,vv)
    G=tail(dx.ravel(),dy.ravel(),D,order).reshape(3,len(s),-1)
    b=D['beta'];beta=b[None,:,None]
    # Spatial overlap after removing the relative axial phase. Rows receive, columns launch.
    core_phase=(G*jac[None,...])*np.exp(-1j*b[:,None,None]*h[None,...])
    W=(core_phase@phi.T).transpose(1,0,2)*float(D['nu'])/(2.*np.sqrt(np.outer(b,b)))
    phase=(s-s0)[:,None,None]*b[None,None,:]-(t-t0)[:,None,None]*beta
    # A constant coextensive straight is integrated analytically at its midpoint including unequal-mode beat.
    if np.any(straight):
        L=w[straight,None,None]
        W[straight]*=np.sinc(.5/np.pi*L*(b[None,None,:]-beta))
    V=1j*W*np.exp(1j*phase)
    return t,d,ct,r,W,V,err,checks,across
def run(tag,k):
    tick=time.perf_counter()
    P=JOB/f'traj_geom_{tag}';B=JOB/f'sresp_{tag}'
    files=[Path(__file__),HERE/'board_base.py',HERE/'trace_geometry.py',HERE/'trace_operator.py',HERE/'angular_basis.py',
        MODE,P/'curve.npz',P/'intervals.csv',P/'task.json',B/'powers.npz',B/'samples.csv',B/'task.json',
        JOB/'signed_gauge/overlap.csv',JOB/'signed_gauge/checks.json']
    q,C=get(tag);N=len(q['source']);rev=q['reverse_row0']
    D=table(MODE);g,order=MESH[k];core=mesh(D,g)
    active=set(CHOICES[tag]);active=active|{(b,a)for a,b in active}
    include=np.array([(s,t)in active for s,t in zip(q['source'],q['receiver'])]);assert include.sum()==len(active),(tag,active)
    take=np.flatnonzero(include);local=np.full(N,-1,dtype=int);local[take]=np.arange(len(take));reverse=local[rev[take]]
    assert np.array_equal(reverse[reverse],np.arange(len(take)))
    cuts=panels(q,C,k,include)
    key,s,w,straight=nodes(*cuts,CONFIG[k][0])
    selected=[];arrays={};profile=np.empty((len(s),10))
    W=np.empty((len(s),3,3),complex);U=W.copy()
    maximum=0.;controls=0;mapped=0
    print('rows',len(take),'panels',len(cuts[0]),'stations',len(s),'core nodes',g*g,'projections',g*g*len(s),flush=True)
    batch=max(1,24000//(g*g))
    for j in range(0,len(key),batch):
        sl=slice(j,j+batch);r=key[sl];u=s[sl]
        t,d,c,der,A,M,err,checks,across=single(C,q,D,core,r,u,w[sl],straight[sl],order)
        maximum=max(maximum,err);controls+=checks;mapped+=across
        W[sl]=A;U[sl]=M
        profile[sl]=np.column_stack((local[r],r,u,t,w[sl],d,c,der,straight[sl],np.maximum(0.,gate(d,180.))))
        if not j%(batch*200):print('processed',j,'of',len(key),'elapsed',round(time.perf_counter()-tick,3),flush=True)
    ix=local[key];taper=profile[:,5]
    for end in WINDOW:
        m=np.zeros((len(take),3,3),complex)
        reduce(ix,U*(w*gate(taper,end))[:,None,None],m)
        arrays[f'operator_{int(end)}']=m
    for z,name in ((straight,'flat'),(np.ones(len(s),bool),'all')):
        m=np.zeros((len(take),3,3),complex)
        reduce(ix,U*(w*gate(taper,180.)*z)[:,None,None],m)
        arrays['operator_'+name]=m
    pressure=np.zeros((len(take),3,3))
    reduce(ix,abs(U)*(w*gate(taper,180.))[:,None,None],pressure)
    arrays['total_variation']=pressure
    with np.load(B/'powers.npz',allow_pickle=False)as flow:
        base=q['broad_row0'][take]
        f=flow['h28w_incident'][base];R=flow['h28w_receiver_suffix'][base]
    S=q['source'][take];T0=q['receiver'][take]
    path=(q['station_um'][take]+C.L[T0]-q['station_um'][rev[take]])*.001
    att=10**(-.005*path/20.)
    rows=[]
    for label,M in [('source',arrays['operator_180']),('receiver',-T(arrays['operator_180'][reverse]).conj())]:
        for j,l in enumerate(take):
            u=M[j]@f[j];v=R[j]@u
            a=R[j]@(M[j,:,0]*f[j,0]);b=R[j]@(M[j,:,1:]@f[j,1:])
            direct=M[j]*np.array([[1.,0.,0.],[0.,1.,1.],[0.,1.,1.]])
            diag=R[j]@(direct@f[j])
            rows.append(dict(board=tag,source=S[j],receiver=T0[j],level=k,core=label,trace_row0=l,sample_row0=j,
                 absolute_valid=False,path_mm=path[j],local_db=db(norm(u)**2),port_pre_alpha_db=db(norm(v)**2),
                 port_db=db(norm(v)**2*att[j]**2),port0_db=db(abs(v[0]*att[j])**2),operator_db=db(norm(M[j],2)**2),
                 family_complete_shift_db=db(norm(v)**2/norm(diag)**2),port_0_input_db=db(norm(a)**2*att[j]**2),
                 port_odd_input_db=db(norm(b)**2*att[j]**2),launch_interference_db=db(norm(v)**2/(norm(a)**2+norm(b)**2))))
    for j,l in enumerate(take):
        selected.append(dict(board=tag,source=S[j],receiver=T0[j],level=k,trace_row0=l,sample_row0=j,
          reverse_row0=reverse[j],broad_row0=q['broad_row0'][l],stations=int(np.sum(ix==j)),
          peak_yaw_deg=np.rad2deg(np.arccos(np.clip(min(profile[ix==j,6]),-1.,1.))),
          nearest_gap_um=q['gap_um'][l],nearest_yaw_deg=q['angle_deg'][l],source_um=q['station_um'][l],
          receiver_um=q['station_um'][rev[l]],source_start_um=q['bounds'][l,0,0],source_end_um=q['bounds'][l,1,0]))
    arrays.update(source=S,receiver=T0,trace_row0=take,broad_row0=base,reverse_row0=reverse,path_mm=path,incident_h28w=f,
        suffix_h28w=R,beta=D['beta'])
    cols=['sample_row0','trace_row0','source_um','receiver_um','weight_um','gap_um','cos_tangent','dt_ds','flat_span','taper_180']
    np.savez_compressed('increments.npz',columns=np.array(cols),profile=profile,
          raw_without_i=W,phase_weighted_per_um=U)
    np.savez_compressed('observables.npz',**arrays)
    cwrite('selected.csv',selected);cwrite('channels.csv',rows);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,tier=k,directed=len(take),panels=len(cuts[0]),stations=len(key),core_nodes=g*g,
       radial_order=order,maximum_coordinate_error_um=maximum,independent_points=controls,joint_crossing_points=mapped,
       coefficients='first-order scalar transfer of all nine source and receiver mode combinations with exact curved-point projection, moving frames and local volume Jacobian',
       exposure='source and receiver charts each extend around one nearest station until a 220 um separation or true endpoint',
       station_weights='raw_without_i includes analytic sinc on a common straight, before axial phase and quadrature',
       excluded='field variation with curvature within the exposure, radiation and scattering beyond first order, polarization, other sites and mode mismatch',
       timing_sec=time.perf_counter()-tick,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
