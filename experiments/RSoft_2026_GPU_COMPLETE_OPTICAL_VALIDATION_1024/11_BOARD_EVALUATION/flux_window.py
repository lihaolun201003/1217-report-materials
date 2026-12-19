"""Straight, finite, source-normal windows. Independent surface-flux and core-volume evaluations."""
from board_base import *
from flux_fields import Full,MODE,table,SEM,norm,quadrature,np
from angular_basis import mesh,tail,weights,leggauss
from datetime import datetime
ROUTES=JOB/'targets/routes_analytic.json'
CONFIG={'C':(6,56.,8,12,1400.,12),'M':(8,72.,10,16,750.,16),'F':(10,84.,14,22,375.,18),'U':(14,100.,16,28,200.,18)}
PAIRS={312:324,530:666}
def plan(tag,tiers):
    inp=[]
    for s in PAIRS:
        for t in tiers:
            name=f'flux{s}_{t}'
            inp.append((name,'flux_window.py',[str(s),t],['checks.json','components.csv','operators.npz','sources.csv'],
              dict(lane='num',priority=16.32+.01*(s==530)+.02*list(CONFIG).index(t),ram=440,group='board_flux',limit=1,deps=['board_flux_field_probe'])))
    return feed(tag,inp)
def geometry(s):
    route=jread(ROUTES)['Z1778'];a=route[str(s)];b=route[str(PAIRS[s])]
    meta=JOB/f'mix{s}_M_src/meta.json';rec=jread(meta);loc=rec['real_geometry']
    points=np.array(loc['points']);L=float(loc['L']);d=points[0,:2]
    frames=[];xyz=[]
    for j,(r,start,end,hash_)in enumerate([(a,loc['entry_mm'],loc['entry_mm']+L/1.e3,rec['source_sha']),(b,points[0,3],points[1,3],rec['receiver_sha'])]):
        assert r['route_sha256']==hash_
        line=r['analytic'][5]
        assert line['kind']=='line3' and line['s0_mm']-1.e-8<=start<=end<=line['s1_mm']+1.e-8
        axes=np.array([line[q]for q in ['frame_x','frame_y','t']])
        assert norm(axes@axes.T-np.eye(3))<1.e-10 and abs(np.linalg.det(axes)-1.)<1.e-10
        frames.append(axes)
        xyz.append(np.asanyarray(line['p'])*1.e3+((np.array([start,end])-line['s0_mm'])*1000.)[:,None]*axes[2])
    R=frames[1]@frames[0].T;R[abs(R)<1.e-13]=0.
    offset=(xyz[1]-xyz[0])@frames[0].T
    assert np.max(abs(offset[:,:2]-points[:,:2]))<1.e-7 and np.max(abs(offset[:,2]))<1.e-7
    A=R[:2,:2];c=R[2,:2];q=R[2,2];b=R[:2,2];B=np.linalg.inv(A)
    assert q>.99 and abs(np.linalg.det(A)-q)<1.e-10
    assert norm(c/q+B@b)<1.e-10 and norm(d+L*c/q-points[1,:2])<1.e-7
    assert abs((points[1,3]-points[0,3])*1.e3-L/q)<1.e-6
    out=dict(s=s,receiver=PAIRS[s],R=R,A=A,B=B,c=c,b=b,q=q,L=L,d=d,
        start_um=loc['entry_mm']*1000.,receiver_entry_um=points[0,3]*1.e3,receiver_exit_um=points[1,3]*1.e3,
        angle_deg=float(loc['heading_difference_deg']),end_d=points[1,:2],src_sha=rec['source_sha'],rx_sha=rec['receiver_sha'])
    return out,meta
def surface(full,g,z,n,bound,order):
    # Wronskian divided by 2i sqrt(beta_i*beta_j), over one common source-normal plane.
    # At a fixed transverse point receiver coordinates change by b*dz and station by q*dz.
    d=g['d']+g['c']*z/g['q'];A=g['A'];beta=full.d['beta'];q=g['q']
    x,u=quadrature(n,bound,(d[0],1./A[0,0]));y,v=quadrature(n,bound,(d[1],1./A[1,1]))
    assert min(x)<-45. and max(x)>45. and min(y)<-45. and max(y)>45.
    strength=np.zeros((3,3),complex);grad=np.zeros_like(strength)
    psrc=np.zeros((3,3));prx=np.zeros_like(psrc)
    for lo in range(0,len(y),64):
        yy=y[lo:lo+64];X,Y=np.meshgrid(x,yy);X=X.ravel();Y=Y.ravel()
        area=np.outer(v[lo:lo+64],u).ravel()
        U=A[0,0]*(X-d[0])+A[0,1]*(Y-d[1])
        V=A[1,0]*(X-d[0])+A[1,1]*(Y-d[1])
        T=g['c'][0]*(X-g['d'][0])+g['c'][1]*(Y-g['d'][1])+q*z
        src,_=full(X,Y,order=order);rx,der=full(U,V,b=g['b'],order=order)
        psrc+=(src*area)@src.T;prx+=(rx*area)@rx.T*q
        phase=np.exp(-1j*beta[:,None]*T[None,:]);active=src.T*area[:,None]
        strength+=(rx*phase)@active
        grad+=(der*phase)@active
    ph=np.exp(1j*beta[None,:]*z)
    scale=1./(2.*np.sqrt(np.outer(beta,beta)))
    plain=strength*ph
    flux=((beta[None,:]+beta[:,None]*q)*strength+1j*grad)*scale*ph
    return flux,plain,psrc,prx,len(x)*len(y)
def volume(d,g,side,n,ng,h,order):
    # Both core choices use identical source-normal cuts. A tilted receiver gets a factor 1/q in the source plane.
    beta=d['beta'];q=g['q'];A=g['A'];B=g['B'];c=g['c'];L=g['L'];offset=g['d']
    nodes,w=leggauss(n);nx,ny,P=mesh(d,ng)
    core=np.stack([nx,ny]);xy=B@core
    panels=math.ceil(L/h)
    edges=np.linspace(0.,L,panels+1);half=.5*L/panels;mid=.5*(edges[:-1]+edges[1:])
    if side=='source':
        omega=beta[None,:]-q*beta[:,None]
        phase=np.exp(-1j*beta[:,None]*(c@(core-offset[:,None]))[None,:])
    else:
        assert side=='receiver'
        omega=beta[None,:]-beta[:,None]/q
        phase=np.exp(-1j*beta[:,None]*(c@xy)[None,:])/q
    moments=weights(n,omega*half)*half
    scale=d['nu']/(2.*np.sqrt(np.outer(beta,beta)))
    totals=[]
    for k,y in enumerate(mid):
        z=y+half*nodes;shift=offset[:,None]+c[:,None]*z/q
        if side=='source':
            pt=(A@core)[:,None,:]-(A@shift)[:,:,None]
            f=tail(*pt.reshape(2,-1),d,order=order).reshape(3,n,-1).transpose(1,0,2)
            kernel=((f*phase)@P.T)*scale
        else:
            pt=xy[:,None,:]+shift[:,:,None]
            f=tail(*pt.reshape(2,-1),d,order=order).reshape(3,n,-1).transpose(1,2,0)
            kernel=((phase*P)@f)*scale
        integral=np.sum(kernel.transpose(1,2,0)*moments,axis=-1)*np.exp(1j*omega*y)
        totals.append(1j*integral)
    return np.stack(totals),edges
def control(s,t):
    d=table(MODE);g,meta=geometry(s)
    f=Full(d);n,bound,nz,ng,step,order=CONFIG[t]
    out={k:v for k,v in g.items()};out['beta']=d['beta'];normals=[];counts=[]
    for z,key in ((0.,'start'),(g['L'],'end')):
        flux,plain,P,Q,count=surface(f,g,z,n,bound,order)
        out[key+'_flux']=flux;out[key+'_plain']=plain;out[key+'_source_gram']=P;out[key+'_receiver_gram']=Q
        normals.extend([norm(P-np.eye(3)),norm(Q-np.eye(3))]);counts.append(count)
    for side in ('receiver','source'):
        panel,edges=volume(d,g,side,nz,ng,step,order)
        out['panels_'+side]=panel;out['edges_um']=edges;out['K_'+side]=panel.sum(axis=0)
    # ∆S = i∫(Vs−Vr), so S(start) + i∫Vs = S(end) + i∫Vr.
    out['projection_by_source']=out['start_flux']+out['K_source']
    out['projection_by_receiver']=out['end_flux']+out['K_receiver']
    out['surface_difference']=out['end_flux']-out['start_flux']
    out['volume_difference']=out['K_source']-out['K_receiver']
    out['closure']=out['projection_by_source']-out['projection_by_receiver']
    assert all(np.isfinite(v).all()for k,v in out.items()if not isinstance(v,str))
    units=['fund','X','Y'];rows=[]
    for i in range(3):
        for j in range(3):
            sample=dict(source=s,receiver=g['receiver'],tier=t,in_mode=units[j],out_mode=units[i],length_um=g['L'],tilt_deg=g['angle_deg'])
            for key in ['start_flux','end_flux','K_source','K_receiver','projection_by_source','projection_by_receiver','closure','surface_difference','volume_difference']:
                m=out[key][i,j];sample[key+'_db']=db(abs(m)**2);sample[key+'_phase_deg']=np.angle(m,deg=True)
            den=max(abs(out[k][i,j]) for k in ('K_source','K_receiver','start_flux','end_flux'))
            sample['closure_relative_to_largest']=abs(out['closure'][i,j])/den if den else None
            sample['absolute_valid']=False;rows.append(sample)
    delta=norm(out['closure']);relative=delta/max(norm(out[x])for x in ('K_source','K_receiver','start_flux','end_flux'))
    ident=delta/max(norm(out['surface_difference']),norm(out['volume_difference']))
    measures=dict(source=s,receiver=g['receiver'],tier=t,scope='isolated source and receiver in a finite straight region',
        L_um=g['L'],tilt_deg=g['angle_deg'],surface_nodes=counts,surface_order=n,pad_um=bound,volume_order=nz,
        core_order=ng,max_panel_um=step,tail_order=order,panels=len(edges)-1,maximum_gram_residual=max(normals),
        flux_error=delta,relative_flux_error=relative,relative_surface_change_error=ident,
        raw_core_gap_db=db(norm(out['K_receiver']-out['K_source'])**2),
        algebra_pass=bool(max(normals)<1.e-5 and relative<1.e-5 and ident<1.e-5),
        interpretation='This tests the scalar reciprocity surface term. It is not evidence of a physical detector floor.',
        omissions='finite incident field truncation, other neighbors, vector flux, backward scattering, bends outside isolated straight windows',
        nominal_port=False,absolute_valid=False)
    print(measures,flush=True)
    jwrite('checks.json',measures);np.savez_compressed('operators.npz',**out);cwrite('components.csv',rows)
    files=[Path(__file__),HERE/'flux_fields.py',HERE/'angular_basis.py',HERE/'board_base.py',ROUTES,meta,MODE,
       JOB/'flux_field_probe/checks.json',SEM/'spectral.py']
    cwrite('sources.csv',manifest(files))
if __name__=='__main__':control(int(sys.argv[1]),sys.argv[2])
