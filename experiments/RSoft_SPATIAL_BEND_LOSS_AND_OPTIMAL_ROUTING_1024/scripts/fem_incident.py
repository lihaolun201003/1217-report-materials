"""Paired cross-section study using native full-vector fields.
Launch/receiver polarization choices refer to the parallel section only.
Neither a vector simulation of the bends nor a resolved port crosstalk.
"""
from fem_sites import select,IDS
from fem_power import fields,mix,K,db_power,U,X,S
from xt_incident import *
from postbeam import read_field,BFILES,BASIS
from scipy.interpolate import RegularGridInterpolator
from numpy.linalg import eigh,norm,svd
from functools import lru_cache
import csv,psutil
D=U/'sections'
def phases(x):
    a=np.array(json.loads(x))
    return a[:,0]+1j*a[:,1]
def normalized(x):return x/norm(x)
def grid():
    for tag,i,j in IDS:
        if i==178:
            for t in ['C','W','M','MW']:yield tag,i,j,'fem_ok','178_'+t
        else:
            for t in ['C','W','M']:yield tag,i,j,'fem_sites',f'site_{i}_{t}'
@lru_cache(maxsize=1)
def gauges():
    # Sign convention verified by first moments of the positive lobes in the
    # same x/y axes as the prefix model. The isolated fields are used only to
    # fix rotations of the four-dimensional, power-localized subspaces.
    out=[]
    for a,name in zip('xy',BFILES[1:]):
        x,y,f,_=read_field(BASIS/name)
        z=x[None,:] if a=='x' else y[:,None]
        assert abs((f*z).sum())>1.e-5
        f=f*np.sign((f*z).sum())
        out.append(RegularGridInterpolator((y,x),f,bounds_error=False,fill_value=0.))
    return out
def polar(A):
    U,s,V=svd(A,full_matrices=False)
    return U@V,s
def localized(d,r,L):
    neff=np.loadtxt(d/'out.nef')
    assert neff.shape==(12,3) and np.max(abs(neff[:,2]))<1.e-9
    assert neff[-1,1]>1.5
    ids=np.arange(4,12);n=neff[ids,1]
    x,y,E,H,diag=fields(d,neff[:,1],ids)
    dx,dy=float(r['dx_um']),float(r['dy_um'])
    t=mix(n,x,y,E,H,dx,dy,L)
    assert t['status']=='section_conditional'
    a=E.reshape(8,-1);b=H.reshape(8,-1)
    def metric(w):
        A=(E*w).reshape(8,-1)@b.T
        return (A+A.T)/2
    G=metric(1.);g,N=eigh(G);T=(N*g**-.5)@N.T
    Hxy=dx*x[None,:]+dy*y[:,None]
    f,R=eigh(T@metric((Hxy<-1.e-8)+.5*(abs(Hxy)<=1.e-8))@T)
    assert f[3]<.01 and f[4]>.99
    def site(k,sign):
        # E coordinates are [polarization, spatial parity]. The actual FEM
        # multiplet sets the transported phases. Orthogonal fitting fixes only
        # the axes, without changing the site singular values.
        B=R[:,k]
        u=y[:,None]-sign*.5*dy;v=x[None,:]-sign*.5*dx
        J=np.array([normalized(p((u,v))).ravel() for p in gauges()])
        A=np.kron(np.eye(2),J)
        raw=B.T@T@a
        R0=raw/norm(raw,axis=1)[:,None]
        op,s=polar(R0@A.T)
        assert .90<s.min() and s.max()<1.08,(s,d)
        return B@op,s
    P,p=site(slice(4,None),-1.)
    Q,q=site(slice(None,4),1.)
    assert norm(Q.T@P)<1.e-10
    z=np.exp(1j*K*L*(n-n.mean()))
    cmp=Q.T@(z[:,None]*P)
    alt=Q.T@G@T@(z[:,None]*(T@P))
    assert np.max(abs(svd(cmp,compute_uv=False)-t['sv_amplitude']))<1.e-12
    assert norm(P.T@(z[:,None]*Q)-cmp.T)<1.e-10
    meta={**diag,**t,'min_spatial_overlap':float(min(p.min(),q.min())),
        'orientation_singular_values':np.concatenate((p,q)),'n0':n.mean(),
        'transfer_sensitivity_amp':norm(cmp-alt,ord=2)}
    return cmp,alt,meta
def guide(tag,i,j,r,z):
    a=load_routes(tag)
    b=next(w for w in cread(WORK/(tag+'_sections.csv')) if sorted([int(w['i']),int(w['j'])])==sorted([i,j]) and float(w['length_mm'])>5)
    u,v=(assemble(a[int(b[k])-1]) for k in ['i','j'])
    m=match(u,v,b)
    which='i' if int(b['i'])==j else 'j'
    _,suffix=cut(u if which=='i' else v,m,which)
    assert m['frame_error']<1.e-7
    # Separate scalar suffix for both polarizations. Ignore vector evolution
    # outside this section. Save projection as a complex 3x3 matrix.
    L=suffix+[[z.c.lead,0.,0.]]
    y=np.column_stack([z.modes@prop(z,z.modes[k].astype(complex),L) for k in range(3)])
    assert norm(y,ord=2)<1.00001
    probe=phases(r['post_coupling'])
    assert norm(y@probe-phases(r['exit']))<1.e-8*norm(probe)
    return b,y
def metrics(y):
    a=svd(y,compute_uv=False)
    val=np.sum(abs(y)**2,axis=0)
    return dict(x_db=db_power(val[0]),y_db=db_power(val[1]),unpolarized_db=db_power(np.mean(val)),
             max_db=db_power(a[0]**2),min_db=db_power(a[-1]**2))
def add(row,label,y):
    row.update({label+'_'+k:v for k,v in metrics(y).items()})
def run(final):
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    rows=[];probes=[];archives={}
    z=Solver(CONFIGS['h28w'],save_min=1)
    x,y=np.meshgrid(z.x,z.x)
    for k,w in enumerate((x,y),1):
        v=(z.U@z.modes[k].reshape(z.n,z.n)@z.U.T)*np.sqrt(np.outer(z.weights,z.weights))
        assert (w*v).sum()>0
    out=D if final else S/'partial/fem_sections'
    out.mkdir(exist_ok=True,parents=True)
    sides={}
    for tag,i,j,root,name in grid():
        found=[f for f in (S/root/name).glob('*/attempt-*/execution.json') if jread(f)['success']]
        if not found and not final:continue
        assert len(found)==1
        raw=found[0];d=raw.parent;info=jread(raw);p=info['data']
        assert info['rc']==0 and sha(d/'design.ind')==info['design_sha256']
        assert sha(d/'out.nef')==info['outputs']['out.nef']
        assert all(sha(d/key)==info['outputs'][key] for key in info['outputs'] if '.m' in key)
        r=select(tag,i,j)
        assert abs(p['dx']-float(r['dx_um']))+abs(p['dy']-float(r['dy_um']))<1.e-7
        if i not in sides:sides[i]=guide(tag,i,j,r,z)
        b,post=sides[i];length=1000.*float(r['shared_mm'])
        a,c,s=localized(d,r,length)
        seen=phases(r['entrance_coefficients'])[1:]
        # Only higher-to-higher coupling. No zero replacement of unresolvable
        # fundamental splitting. A scalar receiver may convert higher modes.
        f=np.kron(np.eye(2),seen[:,None])
        received=np.kron(np.eye(2),post[:,1:])
        v=a@f
        w=received@v
        key=dict(board=tag,source=i,victim=j,case=name,h_um=p['grid'],pad_um=p['pad'],dx_um=p['dx'],dy_um=p['dy'],length_um=length)
        row=dict(**key,**s,pre_odd_power=norm(seen)**2,pre_odd_fraction=r['pre_odd_share'],scalar_pure_upper_db=b['odd_db'],
            scalar_local_all_db=r['local_3_db'],scalar_port_all_db=r['path_db'],path_length_mm=r['path_length_mm'],
            unresolvable_fundamental=True,raw=d.relative_to(S).as_posix(),run_sha=sha(raw),nef_sha=sha(d/'out.nef'))
        add(row,'local',v);add(row,'local_alt',c@f)
        # Isotropic assumed attenuation on total source-to-observation distance.
        q=10**(-.005*float(r['path_length_mm'])/20)
        add(row,'after',w*q);add(row,'after_alt',q*received@c@f)
        row.update(angular_resolution_amplitude=K*length*.5e-9*norm(seen),
            scalar_gap_local_db=row['local_max_db']-float(r['local_3_db']),
            conditional_basis='odd block only, scalar lead and receiver, polarization entering the section')
        rows.append(row)
        for axis,odd in enumerate(np.eye(2)):
            m=a@np.kron(np.eye(2),odd[:,None])
            probes.append(dict(**key,axis='xy'[axis],**metrics(m)))
        archives.update({name+'_T':a,name+'_Talt':c,name+'_incident':seen,name+'_suffix':post,name+'_odd_exit':v,name+'_receive':w})
        print(name,'section',np.round([row[k] for k in ['best_db','local_max_db','local_min_db','after_max_db','after_min_db','min_spatial_overlap']],5),flush=True)
    if final:assert len(rows)==10
    if rows:
        cwrite(out/'conditional.csv',rows);cwrite(out/'axes.csv',probes)
        np.savez_compressed(out/'operators.npz',**archives)
if __name__=='__main__':run('--final' in sys.argv)

