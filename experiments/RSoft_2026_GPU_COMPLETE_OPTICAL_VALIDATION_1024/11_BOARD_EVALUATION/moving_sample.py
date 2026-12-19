"""Co-evaluate normal flux, bulk and lateral density at the same Gaussian nodes."""
from curved_faces import basis,plane,side_points,project,CONFIG,leggauss,np,norm
def simultaneous(F,C,idx,s,s0,rx,level):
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
    keys=('normal','bulk_source','bulk_receiver','curvature','lateral')
    ans={key:np.zeros((3,3),complex)for key in keys}
    for j in range(0,len(X),35000):
        sl=slice(j,j+35000);x,y,w=X[sl],Y[sl],W[sl]
        u,v,t=project(D,A,x,y);h=1.-K[0]*x-K[1]*y
        src,gs=F(x,y,b=tuple(K),order=order)
        rec,gr=F(u,v,b=tuple(A[:2,2]),order=order)
        phase=np.exp(-1j*b[:,None]*t)*w
        S=src*a;R=rec*phase
        ans['normal']+=((R@(S*b[:,None]/h).T)+((A[2,2]*b[:,None]*R+1j*gr*phase)@S.T))/den
        one=(abs(x)<=3.5)&(abs(y)<=3.5);two=(abs(u)<=3.5)&(abs(v)<=3.5)
        for name,mask in (('bulk_source',one),('bulk_receiver',two)):
            if not mask.any():continue
            ans[name]+=1j*nu*(R[:,mask]@(S[:,mask]*h[mask]).T)/den
        rho=gs*a+b[:,None]**2*S*(1./h-h)
        ans['curvature']+=1j*(R@rho.T)/den
        total+=len(w)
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
      face=True)
    return ans,record
