"""Independent finite-difference odd-Y source on the native index plane.
Test whether clipping the archived odd field at +/-24 um changes the blank.
Only the launch file changes. Projection uses the same historical three modes.
"""
from xt_history import *
from scipy import sparse
from scipy.sparse.linalg import eigsh
from functools import lru_cache

@lru_cache(maxsize=4)
def source(tier):
    # Exact native cladding/core map of the blank. The evanescent tail is
    # solved on a wider domain and mirrored using parity, with no field paste.
    folder=S/'xt_history'/f'check_178_oddY_{tier}'
    dirs=[p.parent for p in folder.glob('*/attempt-*/execution.json') if not jread(p)['data']['active'] and jread(p)['success']]
    assert dirs
    path=dirs[0]/'out.ipf'
    x,y,n,_=read_field(path); h=OPTIONS[tier][0]
    assert abs(x[1]-x[0]-h)<1.e-9 and abs(y[1]-y[0]-h)<1.e-9
    nx=round(35/h)+1;ny=round(84/h)
    u=np.arange(nx)*h;v=(np.arange(ny)+1)*h
    index=np.full((ny,nx),1.5)
    rows=np.where((y>1.e-8)&(y<5))[0];cols=np.where((x>=-1.e-8)&(x<5))[0]
    assert len(rows)==len(cols)-1
    index[:len(rows),:len(cols)]=n[np.ix_(rows,cols)]
    assert np.allclose(index[min(ny-1,round(6/h)):,:],1.5)
    # At x=0 the sqrt(2) symmetrizer retains the usual Euclidean inner product.
    D=sparse.diags([1.,-2.,1.],[-1,0,1],shape=(nx,nx),format='lil')
    D[0,1]=D[1,0]=math.sqrt(2)
    E=sparse.diags([1.,-2.,1.],[-1,0,1],shape=(ny,ny),format='csr')
    k=2*math.pi/1.31
    V=k*k*(index**2-1.50**2)
    H=sparse.kronsum(D.tocsr(),E,format='csr')/h**2+sparse.diags(V.ravel(),format='csr')
    z,W=eigsh(H,2,sigma=k**2*(1.5065**2-1.5**2)*1.02,which='LM',tol=1e-11,
             v0=np.random.default_rng(726).standard_normal(nx*ny))
    assert z[-1]>0 and z[0]<0
    residual=np.linalg.norm(H@W[:,-1]-z[-1]*W[:,-1])
    assert residual<1e-8
    f=W[:,-1].reshape(ny,nx)
    f=f*np.sign(f.sum());f[:,1:]/=np.sqrt(2)
    f=np.hstack([f[:,1:][:,::-1],f]);f=np.vstack([-f[::-1,:],np.zeros((1,f.shape[1])),f])
    f/=np.linalg.norm(f)*h
    s=S/'extended_modes'/tier;s.mkdir(exist_ok=True,parents=True)
    p=s/'incident.dat'
    if p.exists():
        old=read_field(p)[2]
        assert max(abs(old-f).ravel())<1e-10
    else:
        with p.open('w',encoding='ascii',newline='\n') as fp:
            fp.write('/rn,a,b/nx0/ls1\n/r,qa,qb\n')
            fp.write(f'{f.shape[1]} {-u[-1]:.9g} {u[-1]:.9g} 0 OUTPUT_REAL_3D Wavelength=1.31\n')
            fp.write(f'{f.shape[0]} {-v[-1]:.9g} {v[-1]:.9g}\n')
            np.savetxt(fp,f.T,fmt='%.12e')
    ax,ay,w,_=read_field(p)
    assert np.max(abs(w-f))<1.e-10
    lost=float((abs(f)**2*((abs(ax[None,:])>24.)|(abs(ay[:,None])>24.))).sum()*h*h)
    return p,dict(neff=math.sqrt(z[-1]/k**2+1.5**2),residual=residual,tail_norm_outside_24=lost,index_sha=sha(path),mode_sha=sha(p))
def probe(tier):
    p,info=source(tier);f=[];ids=[]
    h,dz,pad=OPTIONS[tier]
    for active in [True,False]:
        raw,geo=build(178,tier,'oddY',active)
        deck=raw.replace(b'launch_file = basis2.dat',b'launch_file = incident.dat')
        assert raw!=deck
        record=dict(**geo,tier=tier,case='oddY_extended',active=active,h=h,dz=dz,pad=pad,mode_sha=sha(p))
        d,r=execute_aux('extended_'+tier,deck,record,args=[f'monitor_step_size={dz}'],label='xt_history',auxiliary={'incident.dat':p})
        assert r['success'] and sha(d/'incident.dat')==sha(p)
        a=np.loadtxt(d/'out.mon',skiprows=5)
        assert a[0,4]>.99 and a.shape[1]==11 and abs(a[-1,0]-6750.)<dz+.01 and np.isfinite(a).all()
        f.append(a);ids.append(d)
    a,b=f
    assert np.array_equal(a[:,0],b[:,0])
    y=a[:,8:11].sum(1)/a[0,4];ctrl=b[:,8:11].sum(1)/b[0,4]
    last=a[:,0]>=a[-1,0]-25.
    floor=max(np.ptp(y[last]),np.max(ctrl[last]))
    # Match the coupled-mode trend as well as the endpoint.
    row=next(v for v in cread(DEST/'Z1778_sections.csv') if (v['i'],v['j'])==('178','391'))
    K=np.array([[float(row['kxx_um_inv']),float(row['kxy_um_inv'])],[float(row['kxy_um_inv']),float(row['kyy_um_inv'])]])
    vals,V=np.linalg.eigh(K)
    theory=np.sum((np.sin(a[:,0,None]*vals[None,:])*V[1,None,:])**2,axis=1)
    m=a[:,0]>1500
    t=a[m,0]/6750.;fit=np.polyfit(np.log(t),np.log(y[m]),1)
    sl=np.unique(np.r_[np.arange(0,len(a),max(1,round(10/dz))),len(a)-1])
    cwrite(DEST/f'odd_extended_{tier}.csv',[dict(s_um=a[i,0],native=y[i],blank=ctrl[i],green=theory[i],
            oddY=a[i,10]/a[0,4],oddX=a[i,9]/a[0,4],p0=a[i,8]/a[0,4]) for i in sl])
    return dict(tier=tier,h=h,dz=dz,pad=pad,**info,input_odd=a[0,4],active_db=dB(y[-1]),blank_db=dB(ctrl[-1]),
        input_projection_at_neighbour_db=dB(y[0]),floor_db=dB(floor),margin_db=dB(y[-1]/floor),
        theory_db=dB(theory[-1]),slope_1p5_to_6p75=fit[0],model_end_difference_db=dB(y[-1]/theory[-1]),
        active=ids[0].relative_to(S).as_posix(),blank=ids[1].relative_to(S).as_posix(),
        active_sha=sha(ids[0]/'out.mon'),blank_sha=sha(ids[1]/'out.mon'))
if __name__=='__main__':
    rows=[]
    for t in sys.argv[1:] or ('C','M','F','pad'):
        v=probe(t);rows.append(v)
        cwrite(DEST/'odd_extended.csv',rows)
        print(t,v['active_db'],v['blank_db'],v['margin_db'],v['slope_1p5_to_6p75'],flush=True)

