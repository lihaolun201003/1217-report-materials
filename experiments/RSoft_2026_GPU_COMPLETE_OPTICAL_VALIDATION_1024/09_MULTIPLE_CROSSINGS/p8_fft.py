"""Independent weak-guidance FFT experiment. Retain the open-region field at internal cuts.
The two-even-mode and one-odd-mode blocks cover all three bound launch modes.
Backward-in-order transposes here are algebraic contractions, not physical reflections.
"""
from p8_geometry import *
from p8_measure import db
import numpy as np
import scipy
from scipy import fft
import time
METHOD='Frenet forward scalar split-step / mid-cell area / 2 parity sectors / full-field transpose'
GRIDS={'M':(.35,.5,28.,9.),'F':(.25,.25,28.,9.),'U':(.175,.175,28.,9.),'W':(.35,.5,35.,11.),
       'FW':(.25,.25,35.,11.),'UW':(.175,.175,35.,11.),'T':(.25,.125,28.,9.),'L':(.25,.25,42.,12.),
       'X':(.125,.125,28.,9.)}
def kick(s,x,k,q,t,h,dx):
    # Signed distance to an actual line or arc at the primary-frame point.
    a=k*s;u=s*np.sinc(a/np.pi)-x*np.sin(a)
    v=.5*k*s*s*np.sinc(.5*a/np.pi)**2+x*np.cos(a)
    b=2*(-sin(t)*u+cos(t)*v)-q*(u*u+v*v)
    D=np.sqrt(1-q*b)
    rho=b/(1+D)
    gx=(-sin(t)-q*u)/D;gy=(cos(t)-q*v)/D
    longitudinal=(gx*np.cos(a)+gy*np.sin(a))*(1-k*x)
    transverse=-gx*np.sin(a)+gy*np.cos(a)
    ca=abs(longitudinal)*h*.5;cb=abs(transverse)*dx*.5
    aa=np.maximum(ca,cb);bb=np.minimum(ca,cb)
    def cdf(val):
        z=abs(val)
        tail=np.where(z<=aa-bb,.5-z/(2*aa),np.maximum(aa+bb-z,0.)**2/(8*aa*np.maximum(bb,1e-18)))
        return np.where(val<0,tail,1.-tail)
    f=cdf(3.5-rho)-cdf(-3.5-rho)
    assert float(np.min(f))>-1e-11 and float(np.max(f))<1+1e-11
    f[:,abs(x.ravel())<3.5]=0.
    return np.clip(f,0.,1.)
def section(s,x,k,r,h,dx):
    assert r['k2_before']==r['k2_after']
    t=radians(float(r['folded_deg']));q=.001*float(r['k2_before'])
    pieces=[kick(a,x,k,q,t,h,dx) for a in np.array_split(s,max(1,len(s)//96)) if len(a)]
    return np.concatenate(pieces)
def legacy(board,tier,extra):
    path=PC/'actual_positions/clusters'
    vals=[r for name in ('tail_controls','additional_controls') for r in rows(path/(name+'.csv'))
          if r['board']==board and r['source']=='699' and r['tier']==tier and float(r['extra_um'])==extra]
    assert len(vals)<=1
    return vals[0] if vals else None
def load_base(inp):
    sys.path.insert(0,str(ROOT/'scalar_lib'))
    os.environ['SP3D']=str(Path.cwd())
    import field
    for name,digest in inp['sources'].items():assert sha(ROOT/'scalar_lib'/name)==digest
    assert all(os.environ[k]=='1' for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'))
    return field
def parity_checks(kinetic,phase,fields,odd,extra):
    # Algebraically independent 2-D Fourier check on a short complete-domain step.
    sign=-1 if odd else 1
    full=lambda x:np.concatenate((sign*x[...,::-1,:],x),axis=-2)/math.sqrt(2.)
    full_mult=lambda x:np.concatenate((x[...,::-1,:],x),axis=-2)
    y=fields.copy()
    y[:,0]+=1j*fields[:,0]*.1
    ref=full(y)
    width=kinetic.shape[0]//2
    spec=kinetic[1:width+1] if odd else kinetic[:width]
    tx,inv=(fft.dst,fft.idst) if odd else (fft.dct,fft.idct)
    for i in range(6):
        m=phase.copy()
        m[:len(extra)]*=extra[:,None]
        t=tx(m*y,type=2,axis=-2,norm='ortho')
        y=m*inv(fft.ifft(fft.fft(t,axis=-1)*spec,axis=-1),type=2,axis=-2,norm='ortho')
        ref=full_mult(m)*fft.ifft2(kinetic*fft.fft2(full_mult(m)*ref))
    err=float(np.max(abs(ref-full(y))))
    assert err<2e-12
    return err
def power_table(C,p):
    # C columns and rows are in order blank,A,B,AB and [out,in].
    z=C@p
    vals=abs(z)**2
    x=vals[:,0];g=vals.sum(axis=-1)
    r={}
    for scope,u in (('fund',x),('guided',g)):
        for k,j in enumerate(('blank','a','b','joint')):r[scope+'_'+j+'_power']=float(u[k])
        for k,j in enumerate(('a','b','joint'),1):r[scope+'_'+j+'_db']=-db(float(u[k]),float(u[0])) if min(u[k],u[0])>1e-12 else None
        if min(u)>1e-12:r[scope+'_interaction_db']=-db(float(u[3]*u[0]),float(u[1]*u[2]))
        else:r[scope+'_interaction_db']=None
    return r
def solve(inp):
    start=time.perf_counter()
    field=load_base(inp)
    tier=inp['tier'];board=inp['board'];extra=inp['extra_um'];a,b,d=inp['a'],inp['b'],inp['d']
    parity=inp['parity'];odd=parity=='odd'
    assert parity in ('even','odd')
    left=float(a['half_um'])+extra;right=float(b['half_um'])+extra
    length=left+d+right
    dx,ds,box,cap=GRIDS[tier]
    n=round(length/ds);h=length/n;k=.001*float(a['k1_before'])
    config=field.Config(dx=dx,ds=ds,half=box,cap=cap,lead=0.)
    x,n2,modes,kin,loss,info=field.basis(config)
    ny=len(x)//2
    X=x[None,:]
    s=(h*(np.arange(n)+.5)-left)[:,None]
    A=section(s,X,k,a,h,dx);B=section(s-d,X,k,b,h,dx)
    ia=int(np.flatnonzero(A.max(axis=1)>1e-14)[-1]+1)
    ib=int(np.flatnonzero(B.max(axis=1)>1e-14)[0])
    assert ib-ia>8 and max(np.max(A[ia:]),np.max(B[:ib]))<1e-14
    wf=2*np.pi/config.wave;beta=wf*config.no
    inc=1j*wf*wf*(config.ni**2-config.no**2)*(1-k*x)**2*h/(4*beta)
    tkin=np.exp(1j*kin*h)
    free=tkin[1:ny+1] if odd else tkin[:ny]
    H=(1j*(wf*wf*(n2[ny:]*(1-k*X)**2-config.no**2)+k*k/4)/(2*beta)-loss[ny:])
    half=np.exp(H*(.5*h));l=round(3.5/dx)
    mode=np.ascontiguousarray((modes[2:] if odd else modes[:2])[:,ny:])*math.sqrt(2.)
    m=len(mode);E=mode.reshape(m,-1)
    assert np.max(abs(E@E.T-np.eye(m)))<1e-10
    test=parity_checks(tkin,half,mode.astype(complex),odd,np.exp(1j*np.linspace(.01,.1,l)))
    tx,itx=(fft.dst,fft.idst) if odd else (fft.dct,fft.idct)
    def advance(vec,G=None):
        vec*=half
        if G is not None:
            part=np.exp(inc*G)
            vec[m:,:l]*=part
        vec=tx(vec,type=2,axis=-2,norm='ortho',overwrite_x=True,workers=1)
        vec=fft.fft(vec,axis=-1,overwrite_x=True,workers=1)
        vec*=free
        vec=fft.ifft(vec,axis=-1,overwrite_x=True,workers=1)
        vec=itx(vec,type=2,axis=-2,norm='ortho',overwrite_x=True,workers=1)
        vec*=half
        if G is not None:vec[m:,:l]*=part
        return vec
    def launch():return np.concatenate([mode,mode]).astype(np.complex128)
    # half-step masks are complex symmetric. The transpose reverses the order without conjugation.
    F=launch();R=launch()
    for i in range(ia):F=advance(F,A[i])
    for i in range(n-1,ib-1,-1):R=advance(R,B[i])
    gap=ib-ia
    print('boundary-support',board,tier,parity,ia,ib,gap,n,'time',time.perf_counter()-start,flush=True)
    lo=min(int(inp['shorten_um']/h),max(gap-2,0))
    hi=int(inp['extend_um']/h)
    stride=max(1,round(inp['sample_um']/h))
    targets=set(range(gap,gap+hi+1,stride))|set(range(gap,-1,-stride))
    targets={v for v in targets if v>=gap-lo}
    targets.add(gap)
    R0=R.reshape(2*m,-1)
    def contract(L,R):return (R.reshape(2*m,-1)@L.reshape(2*m,-1).T).reshape(2,m,2,m).transpose(0,2,1,3).reshape(4,m,m)
    def loss_check(v):return float(np.max(np.sum(abs(v)**2,axis=(-2,-1))))
    def power(C):return power_table(C,np.eye(m)[0])
    report=[];out=[];delays=[];center=None
    for j in range(max(targets)+1):
        if j: F=advance(F)
        if j==gap//2:center=F.copy()
        if j not in targets:continue
        C=contract(F,R0)
        assert max(np.linalg.svd(C,compute_uv=False).ravel())<1+1e-8
        rec=dict(shift_um=(j-gap)*h,separation_um=d+(j-gap)*h,**power(C))
        if odd:
            for col in list(rec):
                if col.startswith('fund_'):del rec[col]
        report.append(rec);out.append(C);delays.append((j-gap)*h)
        if j==gap:
            full=C.copy();nominal=rec
    assert loss_check(F)<1.+1e-8 and loss_check(R)<1.+1e-8
    if not inp['extend_um'] and not inp['shorten_um']:
        free_count=0
    for j in range(gap-gap//2):
        R=advance(R)
    consistency=float(np.max(abs(contract(center,R)-full)))
    assert consistency<2e-10
    f=center.reshape(2*m,-1)@E.T;r=R.reshape(2*m,-1)@E.T
    restricted=contract(f,r)
    projected=power(restricted)
    archive=legacy(board,tier,extra)
    legacy_deltas={}
    if archive and not odd:
        for scope in ('fund','guided'):
            for k,w in [('joint_db','joint_db'),('interaction_db','nonadditive_db')]:
                key=scope+'_'+k;legacy_deltas[key]=nominal[key]-float(archive[scope+'_'+w])
        assert max(abs(v) for v in legacy_deltas.values())<1.e-8,legacy_deltas
    mixed=[]
    if not odd:
        for fraction in (0.,.01,.05,.10,.25,.50,1.):
            for theta in ([0.] if fraction in (0.,1.) else range(0,360,5)):
                p=np.asarray([math.sqrt(1.-fraction),math.sqrt(fraction)*np.exp(1j*radians(theta))])
                assert abs(np.vdot(p,p)-1)<1e-12
                mixed.append(dict(odd_power=fraction,phase_deg=theta,**power_table(full,p)))
    else:
        for p in (nominal,projected):
            for key in list(p):
                if key.startswith('fund_'):del p[key]
    np.savez_compressed('transfer.npz',maps=np.stack(out),delay_um=delays,midpoint_forward=f,midpoint_transpose=r,
         restricted=restricted,full=full,mode_names=['odd_y'] if odd else ['fundamental','odd_x'],arm_names=['blank','A','B','AB'])
    if inp['save_states']:
        np.savez_compressed('midpoint_fields.npz',forward=center,transpose=R,x_um=x,y_um=x[ny:],weighted_basis=mode)
    if mixed:table(Path.cwd()/'mixture.csv.gz',mixed)
    table(Path.cwd()/'delay.csv.gz',report)
    summary=dict(tier=tier,method=METHOD,board=board,parity=parity,identity=uid(inp),source_sha256=sha(__file__),dx=dx,ds=h,box=box,cap=cap,
          n=n,ia=ia,ib=ib,beam_length=length,entrance=left,exit=right,gap_um=gap*h,mode_info=info,nominal=nominal,
          projected_at_midpoint=projected,physical_separation_um=d,scalar_parity_test=test,internal_cut_max_error=consistency,
          legacy_errors_db=legacy_deltas,sampled_shifts=len(report),elapsed_seconds=time.perf_counter()-start,
          numpy=np.__version__,scipy=scipy.__version__,utc=utc())
    save(Path.cwd()/'analysis.json',summary)
    print('done',board,tier,parity,nominal,legacy_deltas,flush=True)
if __name__=='__main__':
    solve(jread(Path.cwd()/'input.json'))

