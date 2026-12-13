"""Projection of complex native local outputs onto a source-orthogonal receiver.
A numerical diagnostic, not the true modal power of a separated output port.
The source direction is fixed by a wide, nearly bound field solving the discrete
Helmholtz problem in the *single*-core transverse map. The receive test functions
are the archived m0,m1,m2. A separate coherent blank comparison uses no common
phase reference. Reprojection uses the .fld phasor, never the square root of a
database power. Only the pure odd-Y runs have this exact entrance condition."""
from postbeam import *
from numpy.linalg import norm,eigh
D=ROOT/'10_crosstalk_validation/modal'
def orth(a):
    G=a@a.conj().T
    z,V=eigh(G)
    assert min(z)>.95
    b=(V/np.sqrt(z))@V.conj().T@a
    assert norm(b@b.conj().T-np.eye(len(b)))<1e-11
    return b,min(z)
def dbp(z):return 20*math.log10(norm(z))
def reduce_modes(r,save=None):
    active,blank=[S/r[v] for v in ['active','blank']]
    files=[active,blank];fields=[];sig={};p=r['tier'];meta=[]
    for label,d in zip(['active','blank'],files):
        m=jread(d/'execution.json')
        assert m['success'] and m['rc']==0 and sha(d/'out.mon')==r[label+'_sha']==m['outputs']['out.mon']
        assert sha(d/'incident.dat')==r['mode_sha'] and sha(d/'out.fld')==m['outputs']['out.fld']
        sig[label+'_field_digest']=m['outputs']['out.fld']
        a,b,v,L=read_field(d/'out.fld');q=m['data']
        if fields:assert np.array_equal(a,x) and np.array_equal(b,y)
        assert abs(L-6750)<.01 and np.isfinite(v).all()
        assert q['case']=='oddY_extended' and q['active']==(d==active)
        x,y=a,b;meta.append(q)
        fields.append(v.ravel())
    dx,dy=meta[0]['x'],meta[0]['y']
    assert meta[1]['x']==dx and meta[1]['y']==dy
    h=float(r['h'])
    assert abs(x[1]-x[0]-h)+abs(y[1]-y[0]-h)<1.e-9
    # Sample the extended launch on the physical output grid.
    u,v,F,_=read_field(active/'incident.dat')
    X,Y=np.meshgrid(x,y)
    source=RegularGridInterpolator((v,u),F,bounds_error=True)((Y,X)).ravel()*h
    n=norm(source);assert abs(n-1.)<.001
    e=source/n
    orig,area,dev=ortho_projector(tuple(x-dx),tuple(y-dy))
    B0=orig/h
    # Two conventions at the edge of the finite receiver template. The
    # strict cutoff misses the last fractional cell at C (-24.1 um).
    # Also replay the piecewise-linear extension to the first zero sample
    # outside the file. Keep both as a sensitivity, do not change the field.
    tests=[]
    for fn in BFILES:
        u,t,g,_=read_field(active/fn)
        du=u[1]-u[0];dv=t[1]-t[0]
        a=np.r_[u[0]-du,u,u[-1]+du];b=np.r_[t[0]-dv,t,t[-1]+dv]
        fnx=RegularGridInterpolator((b,a),np.pad(g,1),bounds_error=False,fill_value=0.)
        tests.append(fnx((Y-dy,X-dx)).ravel()*h)
    B=orth(np.array(tests))[0]
    R,minor=orth(B-np.outer(B@e,e))
    assert norm(R@e)<1.e-11
    E0,E1=np.stack(fields)*h
    aa,bb=np.vdot(e,E0),np.vdot(e,E1)
    assert min(abs(aa),abs(bb))>.99
    # Phase and normalization referred to the same source amplitude.
    # The combination is invariant to separate global phase factors in A,B.
    z0=R@E0;z1=R@E1
    w=E0/aa-E1/bb
    assert norm(e@w)<1.e-11
    assert norm(R@w-z0/aa+z1/bb)<1.e-12
    assert norm(R@w)<=norm(w)+1.e-12
    normfactor=math.sqrt(float(r['input_odd']))
    raw=dbp(B@E0/normfactor);control=dbp(B@E1/normfactor)
    ob=dbp(z0/normfactor);bgb=dbp(z1/normfactor)
    B1,_=orth(B0-np.outer(B0@e,e))
    other=dict(strict_file_db=dbp(B0@E0/normfactor),strict_file_blank_db=dbp(B0@E1/normfactor),
               strict_db=dbp(B1@E0/normfactor),strict_blank_db=dbp(B1@E1/normfactor))
    # Unknown relative phase between the apparent blank and active signal.
    t0,t1=norm(B@E0),norm(B@E1)
    side=abs((B@E0).conj()@(B@E1))
    assert t0>t1
    lo=dbp(math.sqrt(t0*t0+t1*t1-2*side)/normfactor)
    hi=dbp(math.sqrt(t0*t0+t1*t1+2*side)/normfactor)
    aligned=dbp(R@w*aa/normfactor)
    raw_coh=dbp(B@w*aa/normfactor)
    if save is not None:
        for k,q in dict(x=x,y=y,B=B,R=R,e=e,active=E0,blank=E1).items():save[p+'_'+k]=q
    return dict(tier=p,h_um=h,dz_um=r['dz'],pad_um=r['pad'],dx_um=dx,dy_um=dy,neff=r['neff'],input_odd=r['input_odd'],
         launch_captured=n*n,receiver_min_gram=minor,receiver_template_defect=dev,source_at_receiver_db=dbp(B@e),
         monitor_db=r['active_db'],blank_db=r['blank_db'],raw_db=raw,raw_blank_db=control,monitor_delta_db=raw-float(r['active_db']),
         blank_delta_db=control-float(r['blank_db']),raw_unknown_phase_lo_db=lo,raw_unknown_phase_hi_db=hi,orthogonal_db=ob,
         orthogonal_blank_db=bgb,orthogonal_margin_db=ob-bgb,blank_aligned_db=aligned,blank_raw_db=raw_coh,
         oddY_only_db=dbp(z0[2:]/normfactor),oddX_only_db=dbp(z0[1:2]/normfactor),fund_only_db=dbp(z0[:1]/normfactor),
         source_amplitude_A=abs(aa),source_amplitude_B=abs(bb),model_db=r['theory_db'],model_gap_db=ob-float(r['theory_db']),
         profile_digest=r['mode_sha'],**other,**sig)
def run(final):
    data=cread(D/'odd_extended.csv');w={}
    if final:assert [v['tier'] for v in data]==['C','M','F','pad']
    result=[]
    for r in data:
        q=reduce_modes(r,w)
        print(q['tier'],[(k,round(q[k],5)) for k in ('monitor_delta_db','blank_delta_db','raw_db','raw_unknown_phase_lo_db','raw_unknown_phase_hi_db','orthogonal_db','orthogonal_blank_db','blank_aligned_db','blank_raw_db','model_gap_db')])
        result.append(q)
    if final:
        for r in result:
            assert max(abs(r[z]) for z in ('monitor_delta_db','blank_delta_db'))<.005
        cwrite(D/'odd_receiver.csv',result)
        # Retain enough measured output to reproduce the projection. M/F
        # share the grid and the same source and monitor templates.
        out={}
        for k,v in w.items():
            if k.startswith('F_') and k[2:] not in ('active','blank'):
                assert np.array_equal(v,w['M'+k[1:]]);continue
            if k.split('_',1)[-1]=='R':continue
            out[k]=v
        np.savez_compressed(D/'odd_receiver.npz',**out)
if __name__=='__main__':run('--final' in sys.argv)
