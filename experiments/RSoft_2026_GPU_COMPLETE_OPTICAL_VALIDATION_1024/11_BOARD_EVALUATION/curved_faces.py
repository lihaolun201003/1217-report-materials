"""Check isolated-mode nonorthogonality on a true piecewise-curved finite slab with a straight partner."""
from board_base import *
from trace_operator import get
from flux_fields import Full,MODE,SEM,table,norm,leggauss
import time
import numpy as np
CASES={
 (162,221):[100.,700.],
 (329,185):[-740.,-325.,0.,200.],
 (221,162):[-700.,-100.],
}
CONFIG={'C':(5,7,78.,12),'M':(8,11,101.,16),'F':(11,16,124.,18),'U':(14,21,147.,18)}
def job(k):
    return ('curved_faces_'+k,'curved_faces.py',[k],
     ['checks.json','balance.csv','surfaces.csv','modes.csv','stations.csv','operators.npz','sources.csv'],
     dict(group='board_curved_faces',lane='num',priority=15.11+.018*list(CONFIG).index(k),limit=1,ram=520,
      deps=['board_flux_field_probe','board_signed_gauge','board_traj_geom_O2','board_sresp_O2']+([]if k=='C' else['board_curved_faces_C']),
      timeout=28800))
def basis(C,idx,s):
    # Explicit one-sided source primitive at a station, including at a C1 join.
    v=C.pack[idx];X=v[10:13];Y=v[13:16];T=v[7:10];K=v[16:];g=norm(K);l=s-v[2]
    assert l>=-1.e-7 and s<=v[3]+1.e-7
    a=K/max(g,1.e-20);N=a[0]*X+a[1]*Y
    q=g*l;u=np.sin(q);w=2.*np.sin(.5*q)**2
    p=v[4:7]+l*np.sinc(q/np.pi)*T+w/max(g,1.e-20)*N
    z=-u*T-w*N
    return p,np.column_stack((X+z*a[0],Y+z*a[1],T*(1.-w)+N*u)),K
def axes(shift,scale,pad,rule):
    # Exact local interfaces at +/-3.5 um, both source and receiving core.
    z,w=rule
    r=np.array([3.5,6.5,12.,19.,28.,40.,56.,74.,94.,116.,142.,170.,205.])
    r=np.r_[-r[::-1],0.,r];d=np.array(shift).reshape(-1,1)
    src=np.broadcast_to(r,(len(d),len(r)))
    edges=np.sort(np.column_stack((src,(r-d)/scale,np.broadcast_to([-pad,pad],(len(d),2)))),axis=1)
    edges=np.clip(edges,-pad,pad)
    a=edges[:,:-1];b=edges[:,1:];half=.5*(b-a)
    rows,cols=np.nonzero(half>1.e-10);h=half[rows,cols][:,None];u=(a[rows,cols][:,None]+h+h*z).ravel()
    return u,(h*w).ravel(),np.repeat(rows,len(z))
def plane(D,A,pad,rule):
    assert abs(A[1,0])<1.e-10 and min(A.diagonal())>.98
    y,v,_=axes(D[1],A[1,1],pad,rule)
    x,u,i=axes(D[0]+A[0,1]*y,A[0,0],pad,rule)
    return x,y[i],u*v[i]
def side_points(D,A,pad,rule,axis,sign):
    value=sign*pad
    if axis==0:
        y,v,_=axes(D[1],A[1,1],pad,rule);x=np.full(len(y),value)
    else:
        x,v,_=axes(D[0]+A[0,1]*value,A[0,0],pad,rule);y=np.full(len(x),value)
    return x,y,v
def project(D,A,X,Y):
    return (D[0]+A[0,0]*X+A[0,1]*Y,D[1]+A[1,0]*X+A[1,1]*Y,D[2]+A[2,0]*X+A[2,1]*Y)
def sample(F,C,idx,s,s0,rx,level,isface=False,prev=None):
    q,n,pad,order=CONFIG[level];rule=leggauss(q)
    P,B,K=basis(C,idx,s);p,H,tmin,tmax=rx
    A=H.T@B;D=H.T@(P-p)
    assert norm(A.T@A-np.eye(3))<1.e-9
    X,Y,W=plane(D,A,pad,rule)
    zrad=pad*(abs(A[2,0])+abs(A[2,1]))
    margin=min(D[2]-zrad-tmin,tmax-D[2]-zrad)
    assert margin>0.,margin
    hmin=1.-pad*sum(abs(K));assert hmin>.95
    b=F.d['beta'];den=2.*np.sqrt(np.outer(b,b));nu=float(F.d['nu'])
    # h=1-kx*x-ky*y is the normal-coordinate Jacobian.
    # The source field has a nonzero Helmholtz residual in curved coordinates.
    a=np.exp(1j*b[:,None]*(s-s0));total=0
    keys=('normal','jump')if isface else('bulk_source','bulk_receiver','curvature','lateral')
    ans={key:np.zeros((3,3),complex)for key in keys}
    for j in range(0,len(X),35000):
        sl=slice(j,j+35000);x,y,w=X[sl],Y[sl],W[sl]
        u,v,t=project(D,A,x,y);h=1.-K[0]*x-K[1]*y
        src,gs=F(x,y,b=(0.,0.)if isface else tuple(K),order=order)
        rec,gr=F(u,v,b=tuple(A[:2,2])if isface else(0.,0.),order=order)
        phase=np.exp(-1j*b[:,None]*t)*w
        S=src*a;R=rec*phase
        if isface:
            ans['normal']+=((R@(S*b[:,None]/h).T)+((A[2,2]*b[:,None]*R+1j*gr*phase)@S.T))/den
            if prev is not None:
                inv=1./h-1./(1.-prev[0]*x-prev[1]*y)
                ans['jump']+=(R@(S*b[:,None]*inv).T)/den
        else:
            one=(abs(x)<=3.5)&(abs(y)<=3.5);two=(abs(u)<=3.5)&(abs(v)<=3.5)
            for name,mask in (('bulk_source',one),('bulk_receiver',two)):
                if not mask.any():continue
                ans[name]+=1j*nu*(R[:,mask]@(S[:,mask]*h[mask]).T)/den
            rho=gs*a+b[:,None]**2*S*(1./h-h)
            ans['curvature']+=1j*(R@rho.T)/den
        total+=len(w)
    if not isface:
        # Evaluate all four side normals. These terms vanish only on an infinite domain.
        for axis in (0,1):
            for sign in (-1.,1.):
                x,y,w=side_points(D,A,pad,rule,axis,sign)
                u,v,t=project(D,A,x,y);h=1.-K[0]*x-K[1]*y
                src,gs=F(x,y,b=(float(axis==0),float(axis==1)),order=order)
                rec,gr=F(u,v,b=tuple(A[:2,axis]),order=order)
                phase=np.exp(-1j*b[:,None]*t)*w*h*sign
                ans['lateral']+=(((A[2,axis]*b[:,None]*rec+1j*gr)*phase)@(src*a).T-1j*(rec*phase)@(gs*a).T)/den
                total+=len(w)
    record=dict(station_um=s,offset_um=s-s0,segment=int(C.pack[idx,1]),kx_per_mm=K[0]*1.e3,ky_per_mm=K[1]*1.e3,
      relative_x_um=D[0],relative_y_um=D[1],t_minus_t0_um=D[2],point_count=total,min_jacobian=hmin,
      min_receiver_straight_margin_um=margin,cos_angle=A[2,2],max_cross_axis_shear=abs(A[0,1]),pad_um=pad,
      face=bool(isface))
    return ans,record
def power(v):return float(norm(v)**2)
def run(k):
    start=time.perf_counter();q,C=get('O2');F=Full(table(MODE))
    arrays={};rows=[];elements=[];stations=[];surfaces=[]
    r=JOB/'sresp_O2';b=JOB/'traj_geom_O2';props=table(r/'powers.npz')
    def assess(key,params,mat,f,R):
        M=dict(mat)
        M['bulk_difference']=M['bulk_source']-M['bulk_receiver']
        M['normal_difference']=M['end']-M['begin']
        M['without_curvature']=M['normal_difference']+M['lateral']-M['bulk_difference']-M['jump']
        M['residual']=M['without_curvature']-M['curvature']
        M['balanced_source']=M['bulk_source']+M['begin']+M['curvature']+M['jump']
        M['balanced_receiver']=M['bulk_receiver']+M['end']+M['lateral']
        base=('bulk_source','bulk_receiver','begin','end','curvature','jump','lateral')
        scale=max(norm(M[j],2)for j in base);scalef=max(norm(R@M[j]@f)for j in base)
        E=M['residual'];row=dict(**params,operator_error=norm(E,2),relative_error=norm(E,2)/scale,
           relative_readout_error=norm(R@E@f)/scalef,relative_without_curvature=norm(M['without_curvature'],2)/scale,
           relative_bulk_difference=norm(M['bulk_difference'],2)/scale,
           relative_jump=norm(M['jump'],2)/scale,relative_lateral=norm(M['lateral'],2)/scale,absolute_valid=False)
        for h,v in M.items():
            arrays[key+'_'+h]=v;row[h+'_pre_alpha_db']=db(power(R@v@f));row[h+'_operator_norm']=norm(v,2)
        for j in range(3):
            for i in range(3):
                den=max(abs(M[h][j,i])for h in base)
                v=dict(**params,in_mode='FXY'[i],out_mode='FXY'[j],error_amplitude=abs(E[j,i]),
                    relative_error=abs(E[j,i])/den if den else None,absolute_valid=False)
                for h,u in M.items():v[h+'_power_db']=db(abs(u[j,i])**2)
                elements.append(v)
        rows.append(row)
        print(key,'time',round(time.perf_counter()-start,2),'residual',row['relative_error'],'no k',row['relative_without_curvature'],
           'jump',row['relative_jump'],'lateral',row['relative_lateral'],flush=True)
    for (src,dst),cuts in CASES.items():
        ii=np.flatnonzero((q['source']==src)&(q['receiver']==dst));assert len(ii)==1
        i=ii[0];s0=q['station_um'][i];t0=q['station_um'][q['reverse_row0'][i]]
        sec=q['broad_row0'][i];f=props['h28w_incident'][sec];R=props['h28w_receiver_suffix'][sec]
        assert props['source'][sec]==src
        idx=C.state(np.array([dst]),np.array([t0]),True)[-1][0];p,H,K=basis(C,idx,t0)
        assert norm(K)<1.e-12;rx=p,H,C.pack[idx,2]-t0,C.pack[idx,3]-t0
        join=C.joins[src]-s0;join=join[(join>min(cuts))&(join<max(cuts))]
        assert len(join)==1
        z=np.sort(np.r_[cuts,join])+s0
        common=dict(level=k,board='O2',source=src,receiver=dst,source_anchor_um=s0,receiver_anchor_um=t0)
        key=f'o{src}_{dst}';prev=None
        both={h:np.zeros((3,3),complex)for h in ('bulk_source','bulk_receiver','curvature','lateral','jump')}
        for m,(lo,hi) in enumerate(zip(z,z[1:])):
            idx=C.state(np.array([src]),np.array([.5*(lo+hi)]),True)[-1][0]
            left,info=sample(F,C,idx,lo,s0,rx,k,True,prev)
            if m:
                jump_error=norm(left['normal']-right['normal']-left['jump'],2)
                scale=max(norm(left['normal'],2),norm(right['normal'],2))
            else:
                both['begin']=left['normal'];jump_error=0.;scale=norm(left['normal'],2)
            prev=C.pack[idx,16:18]
            right,last=sample(F,C,idx,hi,s0,rx,k,True)
            for label,state,pos in (('begin',left,info),('end',right,last)):
                surfaces.append(dict(**common,piece=m,side=label,**pos,normal_norm=norm(state['normal'],2),
                  jump_norm=norm(state['jump'],2),jump_audit_relative=jump_error/scale if label=='begin' else 0.,
                  normal_pre_alpha_db=db(power(R@state['normal']@f)),absolute_valid=False))
            both['end']=right['normal'];both['jump']+=left['jump']
            arrays[f'{key}_p{m}_jump_prior']=left['jump']
            M=dict(begin=left['normal'],end=right['normal'],jump=np.zeros((3,3),complex))
            a,w=leggauss(CONFIG[k][1]);s=.5*((hi-lo)*a+lo+hi);w=.5*(hi-lo)*w
            for z0,weight in zip(s,w):
                ds,record=sample(F,C,idx,z0,s0,rx,k)
                stations.append(dict(**common,piece=m,**record,weight_um=weight,
                   source_norm=norm(ds['bulk_source'],2),receiver_norm=norm(ds['bulk_receiver'],2),curvature_norm=norm(ds['curvature'],2),
                   side_norm=norm(ds['lateral'],2),absolute_valid=False))
                for name,u in ds.items():
                    M[name]=M.get(name,0.)+u*weight;both[name]+=u*weight
            assess(f'{key}_p{m}',dict(**common,piece=str(m),begin_offset_um=lo-s0,end_offset_um=hi-s0),M,f,R)
        assess(key,dict(**common,piece='all',begin_offset_um=z[0]-s0,end_offset_um=z[-1]-s0),both,f,R)
    cwrite('balance.csv',rows);cwrite('surfaces.csv',surfaces);cwrite('modes.csv',elements);cwrite('stations.csv',stations)
    np.savez_compressed('operators.npz',**arrays)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',HERE/'trace_geometry.py',HERE/'trace_operator.py',
        HERE/'flux_fields.py',HERE/'angular_basis.py',MODE,SEM/'spectral.py',b/'curve.npz',b/'task.json',r/'powers.npz',
        r/'task.json',JOB/'signed_gauge/overlap.csv']))
    jwrite('checks.json',dict(level=k,config=CONFIG[k],cases=len(CASES),segments=len(rows)-len(CASES),nodes=len(stations),
       sample_count=sum(r['point_count']for r in stations+surfaces),
       max_jump_audit_relative=max(r['jump_audit_relative']for r in surfaces),
       max_balance_error=max(r['relative_error']for r in rows),max_readout_error=max(r['relative_readout_error']for r in rows),
       min_receiver_margin_um=min(r['min_receiver_straight_margin_um']for r in stations+surfaces),
       identity='S(end) - S(begin) + outward lateral = K_source - K_receiver + distributed curvature + one-sided join jump',
       reference='Isolated unbent mode transported in the true source frame. Straight receiver over the entire tested domain. Nonorthogonal end contributions are retained.',
       caution='Mathematical closure checks a prescribed template. Curvature residual and endpoint terms are not extra guided crosstalk.',
       elapsed_seconds=time.perf_counter()-start,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1])
