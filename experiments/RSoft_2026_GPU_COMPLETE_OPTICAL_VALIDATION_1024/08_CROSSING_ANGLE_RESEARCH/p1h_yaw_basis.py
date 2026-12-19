"""Independent interpolation and vector projection for P3 supplementary readouts.
Use the archived P3 vector files. Scalar EY monitors do not measure this field norm.
"""
from p1h_yaw_measure import *
@lru_cache(maxsize=1)
def archive():
    h={}
    block=[];source={}
    for i in range(6):
        modes=[]
        for name in ('ex','ey','hx','hy'):
            p=BASE/f'mode_{name}.m{i:02d}'
            assert sha(p)==sha(MODES/p.name)
            x,y,f,*_=pp.g.field(p)
            h[p.name]=sha(p)
            if not source:source=dict(x=x,y=y)
            assert np.array_equal(x,source['x'])and np.array_equal(y,source['y'])
            modes.append(f)
        block.append(modes)
    arr=np.array(block)
    assert np.isfinite(arr).all()and np.all(np.diff(x)>0)and np.all(np.diff(y)>0)
    gram=pp.g.form(arr.reshape(6,4,-1),arr.reshape(6,4,-1),pp.g.weights(x,y))
    assert np.min(np.linalg.eigvalsh(gram))>0
    return x,y,arr/np.sqrt(gram.diagonal().real)[:,None,None,None],uid(h)
def interp(axis,points):
    i=np.clip(np.searchsorted(axis,points,side='right')-1,0,len(axis)-2)
    u=(points-axis[i])/(axis[i+1]-axis[i])
    assert np.min(u)>=-1.e-9 and np.max(u)<=1+1.e-9
    return i,u
@lru_cache(maxsize=3)
def on_grid(xx,yy):
    x,y=np.asarray(xx),np.asarray(yy)
    u,v,block,h=archive()
    # Direct bilinear resampling without SciPy's implementation used in 03.
    X,Y=np.meshgrid(x,y)
    ii,a=interp(u,X.ravel());jj,b=interp(v,Y.ravel())
    mat=((1-a)*(1-b)*block[:,:,jj,ii]+a*(1-b)*block[:,:,jj,ii+1]+
        (1-a)*b*block[:,:,jj+1,ii]+a*b*block[:,:,jj+1,ii+1])
    reference=pp.RegularGridInterpolator((v,u),block.transpose(2,3,0,1))
    same=reference(np.column_stack((Y.ravel(),X.ravel()))).transpose(1,2,0)
    interpolation=float(np.max(abs(mat-same)))
    assert interpolation<1.e-11
    w=pp.g.weights(x,y)
    # Compare the two finite vector spaces with separate 2- and 6-mode fits.
    orig=pp.cached(xx,yy).both[:6]
    metrics={}
    for name,n in [('fund',2),('guided',6)]:
        a=orig[:n].reshape(n,-1);b=mat[:n].reshape(n,-1)
        z=np.linalg.solve(a.conj()@a.T,a.conj()@b.T)
        metrics[name+'_subspace_residual']=float(np.linalg.norm(a.T@z-b.T)/np.linalg.norm(b))
        metrics[name+'_transform_condition']=float(np.linalg.cond(z))
    full=np.concatenate([mat,mat.conj()*np.array([1.,1.,-1.,-1.])[None,:,None]])
    gram=pp.g.form(full,full,w)
    assert np.min(np.linalg.eigvalsh(gram[:6,:6]))>0 and np.max(np.linalg.eigvalsh(gram[6:,6:]))<0
    diag=dict(P3_raw_modes_sha=h,interpolation_peak_error=interpolation,independent_gram_condition=float(np.linalg.cond(gram)),
           independent_gram_hermitian_error=float(np.max(abs(gram-gram.conj().T))),**metrics)
    return full,gram,w,diag
def independent(d,p,m):
    x,y,f,policy=pp.tangent(d,p['field'],p['phi'],m['half'],m['pol'])
    raw=pp.cached(tuple(x),tuple(y)).calculate(f)
    full,g,w,metrics=on_grid(tuple(x),tuple(y))
    rhs=pp.g.form(full,f.reshape(1,4,-1),w).ravel()
    amplitude=np.linalg.solve(g,rhs)
    residue=g@amplitude-rhs
    total=float(np.vdot(amplitude,g@amplitude).real)
    residual=f.reshape(1,4,-1)-np.einsum('ijk,i->jk',full,amplitude)
    rest=float(pp.g.form(residual,residual,w).item().real)
    defect=raw['net']-total-rest
    yerr=float(np.max(abs(np.asarray(y)+np.asarray(y)[::-1])))
    # The linear components Ex,Ey,Hx,Hy have odd, even, even, odd parity for pol1.
    parity=np.asarray([-1.,1.,1.,-1.])[:,None,None]*(1 if m['pol']==1 else -1)
    zero=np.abs(y)>1.e-9
    parity_residual=float(np.linalg.norm((f-parity*f[:,::-1])[:,zero])/max(np.linalg.norm(f[:,zero]),1.e-20))
    result=dict(**metrics,scalar_monitor_is_independent_vector=False,parity_handling=policy,y_symmetry_error_um=yerr,
      reflected_parity_mismatch=parity_residual,projection_closure_error=defect,independent_normal_equation_error=float(np.max(abs(residue))))
    for name,lo,sign in [('positive',0,1),('negative',6,-1)]:
        b=amplitude[lo:lo+6];G=g[lo:lo+6,lo:lo+6]*sign
        c=np.linalg.solve(G[:2,:2],G[:2]@b)
        for k,v in [(name,float(np.vdot(b,G@b).real)),(name+'_fund',float(np.vdot(c,G[:2,:2]@c).real))]:
            result['P3_'+k]=v
            result['reference_'+k]=raw[k]
            result['P3_minus_reference_'+k+'_power']=v-raw[k]
            result['P3_over_reference_'+k+'_db']=dec(v/raw[k])if raw[k]>1.e-14 else None
    return result
def check():
    table=[]
    for suffix in ('off','on'):
        d=B/'jobs'/('bisect_45_180_P1_'+suffix)
        m=jread(d/'meta.json')
        for p in m['probes']:
            r=independent(d,p,m)
            table.append(dict(job=d.name,port=p['port'],distance=p['distance_um'],**r))
    assert len(table)==24
    output(Y/'basis_witness.csv',clear(table))
    for k in ['fund_subspace_residual','guided_subspace_residual','interpolation_peak_error','independent_gram_condition',
              'projection_closure_error','reflected_parity_mismatch','P3_minus_reference_positive_power','P3_minus_reference_negative_power']:
        print(k,max(abs(v[k])for v in table))
if __name__=='__main__':check()

