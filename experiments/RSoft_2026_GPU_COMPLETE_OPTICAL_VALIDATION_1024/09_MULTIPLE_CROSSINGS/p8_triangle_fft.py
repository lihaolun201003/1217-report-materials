"""Independent forward scalar check for the variable-radius spatial triple.
The actual three circular strips intersect inside the rectangular window.
No side-arm output or reflection inferred from this forward solver.
"""
from p8_fft import *
from p8_triangle_native import describe,TRI
# dx, ds, x half window, y half window, cap x, cap y
GRIDS_T={'M':(.35,.35,91.,21.,12.,7.),'F':(.25,.25,91.,21.,12.,7.),
         'U':(.175,.175,91.,21.,12.,7.),'T':(.35,.175,91.,21.,12.,7.),
         'W':(.35,.35,105.,24.5,14.,8.)}
def frame(s,x,R):
    a=s/R
    z=(R-x)*np.sin(a)
    X=R*2*np.sin(.5*a)**2+x*np.cos(a)
    return X,z
def distance(s,x,R,center):
    X,z=frame(s,x,R);dx,dz=X-center[0],z-center[1]
    D=np.hypot(dx,dz);a=s/R
    ds=(dx*np.sin(a)+dz*np.cos(a))*(1.-x/R)/D
    xx=(dx*np.cos(a)-dz*np.sin(a))/D
    return D-R,ds,xx
def clip(poly,nx,ny,b):
    out=[]
    for a,e in zip(poly,poly[1:]+poly[:1]):
        u=a[0]*nx+a[1]*ny-b;v=e[0]*nx+e[1]*ny-b
        if u<=0:out.append(a)
        if (u<=0)!=(v<=0):
            p=u/(u-v)
            out.append((a[0]+p*(e[0]-a[0]),a[1]+p*(e[1]-a[1])))
    return out
def intersection(m,s,x,h,dx):
    r=[(-h/2,-dx/2),(h/2,-dx/2),(h/2,dx/2),(-h/2,dx/2)]
    for n in m['neighbors']:
        u,a,b=distance(s,x,15000.,m['frame']['arc_centers_xz_um'][str(n)])
        r=clip(clip(r,a,b,3.5-u),-a,-b,3.5+u)
    return abs(sum(a[0]*b[1]-a[1]*b[0]for a,b in zip(r,r[1:]+r[:1])))/(2*h*dx)
def extent(m,tier):
    dx,ds,X,Y,capx,capy=GRIDS_T[tier]
    assert all(abs(k/dx-round(k/dx))<1.e-8 for k in (X,Y,3.5))
    x=(np.arange(2*round(X/dx))-round(X/dx)+.5)*dx
    y=(np.arange(round(Y/dx))+.5)*dx
    lead=m['lead_um'];L=m['z_length_um'];R=15000.
    lo=R*math.asin(-lead/R);hi=R*math.asin((L-lead)/R)
    n=round((hi-lo)/ds);h=(hi-lo)/n
    grid=np.linspace(lo,hi,n+1)
    return grid,h,x,y
def material(inp,grid,h,x):
    m=inp['m'];dx=x[1]-x[0]
    s=.5*(grid[1:]+grid[:-1]);x0=x[None,:];s0=s[:,None]
    a=section(s0,x0,1/15000.,inp['a'],h,dx)
    b=section(s0-m['separation_um'],x0,1/15000.,inp['b'],h,dx)
    assert np.max(a[:,abs(x)<3.5])==0 and np.max(b[:,abs(x)<3.5])==0
    joint=np.maximum(a,b)
    idx=np.argwhere((a>1.e-10)&(a<1-1.e-10)&(b>1.e-10)&(b<1-1.e-10))
    maxdelta=0.
    for i,j in idx:
        q=intersection(m,s[i],x[j],h,dx);f=a[i,j]+b[i,j]-q
        maxdelta=max(maxdelta,float(abs(f-joint[i,j])))
        assert max(a[i,j],b[i,j])-1.e-7<=f<=1+1.e-7,(i,j,q,a[i,j],b[i,j],f)
        joint[i,j]=np.clip(f,0.,1.)
    # Independent centerline validation against the circles from the original CAD.
    bad=0;edge_count=0;boundary_offset=0.
    for i in range(0,len(s),64):
        first=s0[i:i+64];dmin=np.full((len(first),len(x)),np.inf)
        for rid in m['neighbors']:
            d,n,z=distance(first,x0,15000.,m['frame']['arc_centers_xz_um'][str(rid)])
            dmin=np.minimum(dmin,abs(d))
        valid=abs(x0)>3.5
        true=(dmin<3.5)&valid
        mis=(joint[i:i+64]>.5)!=true
        near=abs(dmin-3.5)
        if np.any(mis):boundary_offset=max(boundary_offset,float(np.max(near[mis])))
        bad+=int(np.sum(mis&(near>1.e-6)))
        edge_count+=int(np.count_nonzero((joint[i:i+64]>0)&(joint[i:i+64]<1)))
    assert boundary_offset<max(dx,h)*.5
    checks=dict(ambiguous_cells=len(idx),max_overlap_correction=maxdelta,edge_count=edge_count,
           center_vs_area_cells=bad,largest_center_vs_area_distance_um=boundary_offset,minimum_fill=float(joint.min()),maximum_fill=float(joint.max()),
           first_arm_area=float(np.sum(a)*h*dx),second_arm_area=float(np.sum(b)*h*dx),both_arms_area=float(np.sum(joint)*h*dx),
           intersection_area=float((a+b-joint).sum()*h*dx),width_um=7.,dx=dx,h=h)
    return np.stack([a,b,joint]),checks
def run(inp):
    start=time.monotonic()
    assert Path.cwd().is_relative_to(JOBS)
    f=load_base(inp);m=inp['m'];tier=inp['tier']
    assert sha(ROOT/'triangle_690_geometry.json')==m['source_geometry_sha']
    assert all(sha(ROOT/name)==digest for name,digest in inp['kernel'].items())
    dx,ds,X,Y,capx,capy=GRIDS_T[tier]
    grid,h,x,y=extent(m,tier)
    n=len(grid)-1;ny=len(y);nx=len(x);K=1/15000.
    a,check=material(inp,grid,h,x)
    # A common straight-guide eigensolve at half-width 28 um is cropped only in y
    # then zero-padded in x. Re-orthonormalize to the sampled half grid.
    config=f.Config(dx=dx,ds=ds,half=28.,cap=9.,lead=0.)
    base,n2,ref,_,_,info=f.basis(config)
    j0=(len(x)-len(base))//2;ny0=len(base)//2
    assert np.max(abs(base-x[j0:j0+len(base)]))<1.e-9
    assert np.max(abs(base[ny0:ny0+ny]-y))<1.e-9
    cropped=math.sqrt(2)*ref[:2,ny0:ny0+ny]
    rawmode=np.zeros((2,ny,nx))
    rawmode[:,:,j0:j0+len(base)]=cropped
    modes=rawmode.reshape(2,-1)
    mode_gram=modes@modes.T
    assert np.max(abs(mode_gram-np.eye(2)))<1.e-4
    q,r=np.linalg.qr(modes.T,mode='reduced')
    modes=np.ascontiguousarray((q*np.sign(np.diag(r))).T)
    assert np.max(abs(modes@modes.T-np.eye(2)))<1.e-10
    yy=np.r_[-y[::-1],y]
    wn=2*math.pi/config.wave;beta=wn*config.no
    contrast=config.ni**2-config.no**2
    nsq=config.no**2+contrast*np.outer(y<3.5,abs(x)<3.5)
    metric=(1-K*x[None,:])**2
    v=(wn**2*(nsq*metric-config.no**2)+K*K/4)/(2*beta)
    damp=config.damp*(np.maximum(0.,(abs(x)-X+capx)/capx)**4)[None,:]+config.damp*(np.maximum(0.,(y-Y+capy)/capy)**4)[:,None]
    mask=np.exp((1j*v-damp)*(.5*h))
    nu=lambda n:-4*np.sin(np.pi*fft.fftfreq(n))**2/dx**2
    free=np.exp(1j*h*(nu(2*ny)[:,None]+nu(nx)[None,:])/(2*beta))
    inv=1j*wn**2*contrast*metric*h/(4*beta)
    half=round(3.5/dx)
    parity=parity_checks(free,mask,modes.reshape(2,ny,nx).astype(complex),False,np.exp(1j*np.linspace(0,.1,half)))
    free=free[:ny]
    field0=np.repeat(modes[:1].reshape(1,ny,nx),4,axis=0).astype(complex)
    z=15000.*np.sin(grid/15000.)+m['lead_um']
    cuts=np.array([0.,m['separation_um']*.5,m['separation_um'],grid[-1]])
    cut_indices=[int(np.argmin(abs(grid-c)))for c in cuts];states=[];observed=[]
    prev=np.ones(4);max_gain=0.;max_defect=0.
    def measure(i,field0):
        nonlocal prev,max_gain,max_defect
        arr=field0.reshape(4,-1);c=arr@modes.T
        p=abs(c)**2;window=np.sum(abs(arr)**2,axis=1)
        max_gain=max(max_gain,float(np.max(window-prev)));prev=window
        max_defect=max(max_defect,float(np.max(p.sum(axis=1)-window)))
        assert max_gain<1.e-9 and max_defect<1.e-8
        t=dict(step=i,arc_from_first_um=grid[i],z_um=z[i])
        for j,k in enumerate(('blank','A','B','AB')):
            t.update({k+'_fund':p[j,0],k+'_odd_x':p[j,1],k+'_guided':p[j,:].sum(),k+'_window':window[j],
                      k+'_fund_re':c[j,0].real,k+'_fund_im':c[j,0].imag,k+'_odd_re':c[j,1].real,k+'_odd_im':c[j,1].imag})
        for sc,values in [('fund',p[:,0]),('guided',p.sum(axis=1)),('window',window)]:
            assert min(values)>1.e-8
            il=-10*np.log10(values/values[0])
            t.update({f'{k}_{sc}_db':il[j]for j,k in enumerate(('blank','A','B','AB'))})
            t[sc+'_interaction_db']=il[3]-il[1]-il[2]
        observed.append(t)
        if i in cut_indices:states.append(field0.copy())
    measure(0,field0)
    for i in range(n):
        extra=np.exp(inv*a[:,i,:])
        field0*=mask
        field0[1:,:half]*=extra[:,None,:]
        field0=fft.dct(field0,type=2,axis=-2,norm='ortho',workers=1,overwrite_x=True)
        field0=fft.fft(field0,axis=-1,workers=1,overwrite_x=True)
        field0*=free
        field0=fft.ifft(field0,axis=-1,workers=1,overwrite_x=True)
        field0=fft.idct(field0,type=2,axis=-2,norm='ortho',workers=1,overwrite_x=True)
        field0*=mask
        field0[1:,:half]*=extra[:,None,:]
        measure(i+1,field0)
    assert len(states)==4
    folder=Path.cwd();table(folder/'trace.csv.gz',observed)
    np.savez_compressed(folder/'planes.npz',x=x,y_positive=y,fields_positive=np.array(states),modes_half=modes.reshape(2,ny,nx),
             s=grid[cut_indices],z=z[cut_indices],cut_indices=cut_indices,arm_names=np.array(['blank','A','B','AB']))
    tail=[r for r in observed if r['z_um']>=z[-1]-10.-1.e-7]
    metric={key:float(v)for key,v in observed[-1].items()if key.endswith('_db')}
    changes={k[:-3]+'_span_db':float(np.ptp([r[k]for r in tail]))for k in metric}
    summary=dict(route=m['route'],tier=tier,events=m['events'],third=m['third_corner'],lead_um=m['lead_um'],
       arc_first=grid[0],arc_last=grid[-1],z_first=z[0],z_last=z[-1],length_um=m['z_length_um'],steps=n,nx=nx,ny=ny,
       initial_gram=mode_gram.tolist(),reported_power_basis='positive y * sqrt(2), sum abs(field)^2, two in-plane bound modes; y-odd symmetry forbidden',
       dx=dx,ds=h,xhalf_um=X,yhalf_um=Y,cap_x_um=capx,cap_y_um=capy,field_basis=info,tail_samples=len(tail),
       checks=check,parity_error=parity,max_gain=max_gain,max_modal_excess=max_defect,window_end=prev.tolist(),
       method='Frenet scalar forward rectangular split step, full three vertices within x window. No secondary-port XT.',
       input_sha=sha(folder/'input.json'),kernel=inp['kernel'],sha=sha(Path(__file__)),runtime=time.monotonic()-start,**metric,**changes)
    save(folder/'analysis.json',summary);print(summary)
def plan():
    jobs=[];ledger=[]
    for k,n in enumerate(TRI):
        for tier,p in [('M',20.49),('F',22.59),('T',24.45),('W',24.46),('U',26.4)]:
            name='tri_fft_'+str(n)+'_'+tier
            m=describe(n,'m');a,b=[events()[m['board'],eid,n]for eid in m['events']]
            inp=dict(tier=tier,m=m,a=a,b=b,sources={f:sha(ROOT/'scalar_lib'/f)for f in ('common.py','field.py')},
               kernel={f:sha(ROOT/f)for f in ('p8_triangle_fft.py','p8_fft.py','p8_geometry.py')},
               design_generator_sha=sha(ROOT/'p8_triangle_native.py'))
            deps=[]if tier=='M'else['p8_tri_fft_'+str(n)+'_'+('F'if tier=='U'else'M')]
            job=after(name,['p8_triangle_fft.py','--run'],['analysis.json','planes.npz','trace.csv.gz'],p+.001*k,deps,
                lane='num',ram={'M':240,'F':320,'T':250,'W':270,'U':470}[tier])
            jobs.append(job);put(JOBS/name/'input.json',jdump(inp))
            ledger.append(dict(id=job['id'],cwd=job['cwd'],route=n,events=m['events'],tier=tier,z_um=m['z_length_um'],spacing=m['separation_um'],
                 input_sha=sha(JOBS/name/'input.json'),grid=GRIDS_T[tier]))
    table('triangle_690_fft_inputs.csv',ledger)
    if '--register'in sys.argv:emit('14_triangle_fft',jobs)
def check_geometry():
    for n in TRI:
        m=describe(n,'m')
        a,b=[events()[m['board'],eid,n]for eid in m['events']]
        for tier in ('M','F'):
            grid,h,x,y=extent(m,tier)
            _,v=material(dict(m=m,a=a,b=b),grid,h,x)
            print(n,tier,v['center_vs_area_cells'],v['largest_center_vs_area_distance_um'],v['intersection_area'])
if __name__=='__main__':
    if '--run'in sys.argv:run(jread(Path.cwd()/'input.json'))
    elif '--check'in sys.argv:check_geometry()
    else:plan()

