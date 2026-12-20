"""RSoft native complex-field replay. The finite-window flux fit is independently
checked by a positive-norm QR, spatial cropping, modal transport and matched blanks.
No prior release flags enter the calculation. All powers are linear until reporting."""
from paths_xt import *
import functools,math,time,argparse
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq
from scipy.linalg import lstsq
from numpy.linalg import norm
COMP=('ex','ey','ez','hx','hy','hz')
LAMBDA=1.31
BOOK={}
CODEHASH=sha(Path(__file__).read_bytes()+(CODE/'paths_xt.py').read_bytes())
def wave(data):
    a,b,c,d,vals=data.split(b'\n',4)
    n,l,r,_,kind,*_=c.split();m,u,v,*_=d.split()
    x=np.linspace(float(l),float(r),int(n));y=np.linspace(float(u),float(v),int(m))
    f=np.fromstring(vals,sep=' ',dtype=float).reshape(len(x),len(y),-1).transpose(1,0,2)
    if b'AMP_PHASE' in kind: z=f[:,:,0]*np.exp(1j*np.deg2rad(f[:,:,1]))
    elif b'REAL_IMAG' in kind: z=f[:,:,0]+1j*f[:,:,1]
    elif b'IMAG' in kind: z=1j*f[:,:,0]
    elif b'REAL' in kind: z=f[:,:,0].astype(complex)
    else: raise ValueError(kind)
    require(np.isfinite(z).all(),'field data')
    return x,y,z
def grid6(get):
    fs=[wave(get(c)) for c in COMP];x,y=fs[0][:2]
    require(all(np.array_equal(u,x)and np.array_equal(v,y)for u,v,z in fs),'component coordinates')
    return x,y,np.stack([f[-1] for f in fs])
def mirror(x,F,axis,par):
    m=x>1e-7;n=x< -1e-7
    v=np.moveaxis(F,axis,1)
    parity=np.array(par)[:,None,None]
    if not n.any():
        xx=np.r_[-x[m][::-1],x]
        vv=np.concatenate([parity*v[:,m][:,::-1],v],axis=1)
    elif not m.any():
        xx=np.r_[x,-x[n][::-1]]
        vv=np.concatenate([v,parity*v[:,n][:,::-1]],axis=1)
    else:
        require(np.allclose(x,-x[::-1],atol=2e-6),'asymmetric grid')
        xx=x;vv=v.copy()
        if norm(v[:,n])<1e-8*norm(v[:,m]):vv[:,n]=parity*v[:,::-1][:,n]
        if norm(v[:,m])<1e-8*norm(v[:,n]):vv[:,m]=parity*v[:,::-1][:,m]
    return xx,np.moveaxis(vv,1,axis)
def local(get,p,m):
    x,y,f=grid6(lambda c:get(f"out_m{p['field']}_f1_{c}.dat"))
    if m['half']:y,f=mirror(y,f,1,np.array([-1,1,-1,1,-1,1])*(1 if m['pol'] else -1))
    a=math.radians(p['phi']);c,s=math.cos(a),math.sin(a)
    v=np.array([c*f[0]-s*f[2],f[1],c*f[3]-s*f[5],f[4]])
    if m.get('quadrant') and p['port'] in ('P1','P2'):
        x,v=mirror(x,v,2,[-1,1,1,-1])
    return x,y,v
def weights(x,y):
    def w(t):return np.diff(np.r_[t[0],(t[:-1]+t[1:])/2,t[-1]])
    return np.outer(w(y),w(x)).ravel()
def apply_flux(B,w):
    # J is the Hermitian, signed bilinear power metric.
    return (B[:,[3,2,1,0],:].conj()*np.array([1,-1,-1,1])[None,:,None]*(w/4)).reshape(len(B),-1)
def flux(B,w):return apply_flux(B,w)@B.reshape(len(B),-1).T
@functools.lru_cache(None)
def references():
    n=np.loadtxt(io.BytesIO(tracked(COUPLE/'fem/ref_7m/out.nef',BOOK)))[:,1]
    n=n[n>1.5];require(len(n)==6,'bound modes')
    modes=[]
    for i in range(6):
        x,y,f=grid6(lambda c:tracked(MODES/f'out_{c}.m{i:02d}',BOOK))
        tang=f[[0,1,3,4]].reshape(1,4,-1);q=flux(tang,weights(x,y))[0,0].real
        require(q>0,'modal normalization')
        modes.append(RegularGridInterpolator((y,x),f.transpose(1,2,0)/np.sqrt(q)))
    return n,modes
def propagation(n,h,dt,phi):
    angle=np.deg2rad(phi);s,c=np.sin(angle),np.cos(angle)
    z=n*h/dt*np.sin(np.pi*dt/LAMBDA)
    if abs(s*c)<1e-10:return 2*np.arcsin(z)
    return np.array([brentq(lambda t:np.sin(t*s/2)**2+np.sin(t*c/2)**2-v**2,0,np.pi/max(abs(s),abs(c))) for v in z])
def interp(u,t):
    e=np.mod(u,1.)
    return (1-e)*np.exp(-1j*e*t)+e*np.exp(1j*(1-e)*t)
@functools.lru_cache(maxsize=2)
def basis(tx,ty):
    x,y=np.asarray(tx),np.asarray(ty)
    n,modes=references();w=weights(x,y)
    X,Y=np.meshgrid(x,y);pts=np.c_[Y.ravel(),X.ravel()]
    h=np.stack([mode(pts).T for mode in modes])
    return h,w,X.ravel()
def sample(x,y,p,m,dt):
    b,w,u=basis(tuple(x),tuple(y))
    h=m['h'];phi=p['phi'];a=np.deg2rad(phi);c,s=np.cos(a),np.sin(a)
    t=propagation(references()[0],h,dt,phi)
    x0,z0=m['domain'];xx,_,zz=p['xyz'];tau=np.cos(np.pi*dt/LAMBDA)
    B=b[:,[0,1,3,4]]
    B=np.concatenate((B,B.conj()*np.array([1,1,-1,-1])[None,:,None]))
    if abs(s*c)<1e-10:
        pt,si=((zz-z0)/h,c) if abs(c)>.8 else ((xx-x0)/h,s)
        phase=np.r_[t,-t]*si;we=interp(pt,phase);wh=tau*interp(pt-.5,phase)
        sampled=B*np.column_stack([we,we,wh,wh])[:,:,None]
    else:
        X=(xx+c*u-x0)/h;Z=(zz-s*u-z0)/h
        H=np.concatenate((b,b.conj()*np.array([1,1,1,-1,-1,-1])[None,:,None]))
        ex,ey,ez,hx,hy,hz=H.transpose(1,0,2)
        T=np.r_[t,-t][:,None]
        x0,x1=interp(X,T*s),interp(X-.5,T*s)
        z0,z1=interp(Z,T*c),interp(Z-.5,T*c)
        sampled=np.stack([c*(c*ex+s*ez)*x1*z0-s*(-s*ex+c*ez)*x0*z1,ey*x0*z0,
             tau*(c*(c*hx+s*hz)*x0*z1-s*(-s*hx+c*hz)*x1*z0),tau*hy*x1*z1],axis=1)
    return B,sampled,w,t/h
def fit(x,y,v,p,m,dt):
    B,S,w,k=sample(x,y,p,m,dt);V=v.ravel()
    G=flux(B,w)
    L=apply_flux(S,w)
    A=L@S.reshape(12,-1).T
    q=np.linalg.solve(A,L@V)
    # Weighted QR uses no signed flux in its objective. Recompute wave power using G.
    wt=(np.sqrt(w)*np.array([1,1,1/1.5,1/1.5])[:,None]).ravel()
    M=S.reshape(12,-1).T*wt[:,None]; Y=wt*V
    ls,_,rank,_=lstsq(M,Y,lapack_driver='gelsy',check_finite=False)
    require(rank==12 and np.linalg.cond(A)<1e4,'basis rank')
    res=norm(Y-M@ls)/max(norm(Y),1e-30);del M
    out=dict(residual=res,cond=np.linalg.cond(A),net_dft=float((apply_flux(v.reshape(1,4,-1),w)@V)[0].real),beta=k.tolist())
    for name,sl,sign in [('out',slice(6),1),('in',slice(6,12),-1)]:
        F=sign*G[sl,sl];tf=np.linalg.cholesky(F).conj().T
        fund=np.linalg.cholesky(F[:2,:2]).conj().T@np.linalg.solve(F[:2,:2],F[:2])
        for suffix,z in [('',q[sl]),('_qr',ls[sl])]:
            out[name+suffix]=norm(tf@z)**2
            out[name+'_fund'+suffix]=norm(fund@z)**2
        out[name+'_coeff']=complex2(q[sl])
        out[name+'_amp']=complex2(tf@q[sl])
        out[name+'_full_basis']=norm(q[sl])**2
    return out
def trim(x,y,v,a):
    # Centered crops retain the native samples. Use realized boundaries in diagnostics.
    mx=np.abs(x)<=a+1e-7;my=np.abs(y)<=a+1e-7
    return x[mx],y[my],v[:,my][:,:,mx]
def netwindows(data,stop):
    hd,b,c,vals=data.split(b'\n',3)
    mask=[int(v) for v in b.split(b':')[1].split()]
    ids=[int(v) for v in c.split(b':')[1].split()]
    A=np.fromstring(vals,sep=' ').reshape(-1,len(ids)+1)
    t=A[:,0];require(abs(t[-1]-stop)<.51 and np.all(np.diff(t)>0) and np.isfinite(A).all(),'invalid or short trace')
    D={}
    for i,kind,u in zip(ids,mask,A[:,1:].T):
        if kind!=128:continue
        P=u*abs(u);windows=[]
        for j in range(3):
            hi=t[-1]-j*8*LAMBDA;lo=hi-8*LAMBDA
            z=np.r_[lo,t[(t>lo)&(t<hi)],hi]
            windows.append(float(np.trapezoid(np.interp(z,t,P),z)/(hi-lo)))
        D[i]=windows
    return D
def replay(d,crops=(6.,7.,8.)):
    outfile=CACHE/(d.name+'.fields.json')
    if outfile.exists():
        cached=obj(outfile)
        if cached['code']==CODEHASH and cached['crops']==list(crops) and quick_check(cached['files']):return cached
    files={}
    task=json.loads(tracked(d/'task.json',files))
    require(task['rc']==0 and task['state']=='COMPLETED','missing solver receipt')
    def get(name):
        h=task['inputs'].get(name) or task['outputs'].get(name)
        require(h,'untracked source '+name)
        return tracked(d/name,files,h)
    m=json.loads(get('meta.json'));log=get('log.txt').decode('ascii','replace')
    design=get('design.ind').decode('ascii','replace')
    require('Using GPU Enabled Code' in log and 'GPU Device=0' in log and '2026 Build' in log,'GPU or version')
    require('launch_file = lin_ey.m01' in design and m['pol']==1 and m['src']=='P1','source convention')
    prefix=[sha(get(f'lin_{c}.m01')) for c in COMP]
    m['launch_sha']=sha(''.join(prefix).encode())
    dt=float(re.search(r'Auto Time Step = ([\d.eE+\-]+)',log)[1])
    nets=netwindows(get('out.tmn'),m['ct']);out=[]
    for p in m['probes']:
        x,y,v=local(get,p,m)
        for a in crops:
            # Crop both reference and test apertures identically. P2 is always checked.
            if a>min(x[-1],y[-1])+1e-5:continue
            X,Y,V=trim(x,y,v,a)
            r=fit(X,Y,V,p,m,dt)
            out.append(dict(case=d.name,key=m['key'],series=m['series'],angle=m['angle'],grid=m['h'],
                            dt=dt,active=m['active'],port=p['port'],ordinal=p['ordinal'],distance=p['distance_um'],
                            aperture=a,xmax=X[-1],ymax=Y[-1],clearance=p['clearance_um'],flux=nets[p['net']][0],
                            flux_span=np.ptp(nets[p['net']]),rear=nets[m['rear_id']][0],**r))
    result=dict(code=CODEHASH,files={**files,**BOOK},meta=m,rows=out,crops=list(crops))
    save(outfile,result)
    return result
def compare(x,y):
    m=x['meta'];b=y['meta']
    for key in ['key','h','angle','launch_sha','pol','ct','pml','half','domain','aperture','plane_radius','source_radius','precision','src','ports']:
        require(m[key]==b[key],key)
    require(m['active'] and not b['active'],'active vs blank')
    def index(z):return {(r['aperture'],r['ordinal'],r['port']):r for r in z['rows']}
    a,c=index(x),index(y);require(set(a)==set(c),'same aperture')
    rows=[]
    for (ap,i,port),r in a.items():
        if port not in ('P3','P4'):continue
        blank=c[ap,i,port];pin=a[ap,i,'P1'];ref=c[ap,i,'P1'];thru=c[ap,i,'P2']
        for tag,kind in [('', 'all'),('_fund','fund')]:
            def power(row,inc,suffix=''):return row['out'+tag+suffix]/inc['in'+suffix]
            P=power(r,pin);Q=power(r,pin,'_qr');B=power(blank,ref)
            floor=max(B,(np.sqrt(P)-np.sqrt(Q))**2,1e-30)
            src_fields=(pin,ref)
            launch=all(s['in']>1e-12 and s['flux']<0 and s['in_fund']/s['in']>.98 and abs(s['rear']/s['flux'])<.1 for s in src_fields)
            delivery=max(abs(db(thru[k]/ref['in'])) for k in ('out','out_fund'))
            v=un(r['out_coeff'])*np.exp(-1j*(r['distance']-m['plane_radius'][1])*np.array(r['beta']))
            vw=un(a[ap,1,port]['out_coeff'])
            if tag:v,vw=v[:2],vw[:2]
            rows.append(dict(key=m['key'],series=m['series'],angle=m['angle'],h=m['h'],src=m['src'],port=port,mode=kind,
                ordinal=i,radius=r['distance'],aperture=ap,xmax=r['xmax'],ymax=r['ymax'],clearance=r['clearance'],
                launch=launch,delivery_error_db=delivery,incident=pin['in'],incident_qr=pin['in_qr'],incident_blank=ref['in'],
                incident_fund_fraction=pin['in_fund']/pin['in'],nominal_error_db=db(pin['in']),input_net=-pin['flux'],
                in_residual=pin['residual'],out_residual=r['residual'],output=r['out'+tag],power=P,xt_db=db(P),blank_db=db(B),
                qr_db=db(Q),fit_diff_db=abs(db(P/Q)),floor_db=db(floor),margin_db=db(P/floor),net_flux=r['flux'],
                flux_span=r['flux_span'],net_dft=r['net_dft'],phase_defect=norm(v-vw)/norm(vw),quadrant=bool(m.get('quadrant')),
                overall_basis_db=db(r['out_full_basis']/pin['in_full_basis']) if not tag else None,
                inward_db=db(r['in']/pin['in']),ct=m['ct'],pml=m['pml'],dt=r['dt'],shift=m['shift'],input_sha=m['launch_sha']))
    return rows
def pair(name,folder=None,crops=(6.,7.,8.)):
    folder=folder or CROSS/'jobs'
    t0=time.perf_counter()
    x,y=[replay(folder/(name+'_'+s),crops) for s in ('on','off')]
    rows=compare(x,y)
    save(CACHE/(name+'.pair.json'),dict(rows=rows,code=CODEHASH,active=x['meta'],blank=y['meta']))
    print(name,round(time.perf_counter()-t0,2),[(r['port'],r['aperture'],round(r['xt_db'],3)) for r in rows if r['ordinal']==1 and r['mode']=='all'],flush=True)
    return rows
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('names',nargs='*')
    parser.add_argument('--native',action='store_true')
    parser.add_argument('--crops',type=float,nargs='+',default=[6.,7.,8.])
    opt=parser.parse_args()
    cases=opt.names or ['far_75_100_P1','far_75_120_P1','far_90_100_P1','far_90_120_P1','outer_45_180_P1']
    for case in cases:pair(case,NATIVE if opt.native else None,tuple(opt.crops))

