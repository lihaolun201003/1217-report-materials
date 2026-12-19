"""Oscillatory 3D local scalar overlap on actual curved guides, with two core integration choices.
Projection asymmetry and phase cancellation are diagnostics. Never a validated port estimate.
"""
from board_base import *
import time
from angular_basis import MODE,mesh,tail,weights,leggauss
from angular_geometry import loadsite,FRAME,TARGET,col,dot
from history_xt import table,mag
import numpy as np
LEVELS={'C':(9,12,18,120.,28.,10),'M':(12,16,24,65.,14.,12),'F':(16,22,30,35.,7.,16),
        'U':(18,26,34,20.,4.,16)}
DX=np.diag([1.,-1.,1.])
MASK=np.array([[1.,0.,0.],[0.,1.,1.],[0.,1.,1.]])
WINDOW=(140.,180.,220.)
def split(knots,h):
    edges=np.concatenate([np.linspace(a,b,max(int(np.ceil((b-a)/h)),1)+1)[:-1] for a,b in zip(knots,knots[1:])]+[np.array([knots[-1]])])
    assert np.min(np.diff(edges))>1.e-9
    return edges
def response(c,d,s0,t0,which,knots,data,n,ng,h,order):
    nodes,gw=leggauss(n);u,v,phi=mesh(data,ng)
    norm=data['nu']/(2*np.sqrt(np.outer(data['beta'],data['beta'])))
    b=data['beta']
    edges=split(knots,h)
    panel=np.diff(edges);mid=.5*(edges[:-1]+edges[1:])
    src_edges=c.nearest(d.at(edges)[0])
    halfS=.5*np.diff(src_edges)
    halfT=panel*.5
    output={};background={};local=[];all_terms={}
    for sense,label in ((1,'out'),(-1,'back')):
        q,p=(1.,-sense) if which=='receiver' else (-sense,1.)
        freq=q*b[None,None,:]*halfS[:,None,None]+p*b[None,:,None]*halfT[:,None,None]
        coeff=weights(n,freq)*halfT[:,None,None,None]
        output[label]=(q,p,freq,coeff.transpose(0,3,1,2))
        for bound in WINDOW:
            for measure in ('total','center_no_phase','absolute'):
                all_terms[label,bound,measure]=[]
    batch=max(1,40000//(ng*ng*n))
    for base in range(0,len(panel),batch):
        sl=slice(base,base+batch)
        y=(mid[sl,None]+halfT[sl,None]*nodes[None,:]).ravel()
        P,X,Y,T,kx,ky=d.at(y)
        station,dx,dy,gap,Ts=c.project(P)
        points=P[:,None,:]+u[None,:,None]*X[:,None,:]+v[None,:,None]*Y[:,None,:]
        proj,x,z,dist,_=c.project(points.reshape(-1,3))
        assert dist.min()>39.,dist.min()
        F=tail(x,z,data,order=order).reshape(3,len(y),-1)
        jac=1.-kx[:,None]*u[None,:]-ky[:,None]*v[None,:]
        assert np.max(abs(jac-1))<.005
        phase=proj.reshape(len(y),-1)-station[:,None]
        kappa=(F*jac[None,...])*np.exp(1j*b[:,None,None]*phase[None,...])
        # kappa[station, core_mode, sampled_tail_mode]
        kappa=(kappa@phi.T).transpose(1,2,0)*norm
        m=len(y)//n
        z0=(gw[None,:]*halfT[sl,None]).reshape(m,n,1,1)
        taper={r:(.5-.5*np.cos(np.pi*np.clip((r-gap)/20.,0.,1.))).reshape(m,n,1,1) for r in WINDOW}
        for label,(q,p,freq,Q) in output.items():
            value=kappa if q>0 else kappa.conj()
            central=(q*(station-s0)[:,None,None]*b[None,None,:]+p*(y-t0)[:,None,None]*b[None,:,None]).reshape(m,n,3,3)
            residual=central-freq[sl,None,:,:]*nodes[None,:,None,None]
            raw=value.reshape(m,n,3,3)
            w=raw*Q[sl]*np.exp(1j*residual)
            for bound in WINDOW:
                scale=taper[bound]
                step={'total':np.sum(w*scale,axis=1),
                      'center_no_phase':np.sum(raw*z0*scale,axis=1),
                      'absolute':np.sum(abs(raw)*z0*scale,axis=1)}
                for metric,K in step.items():
                    if which=='source':K=K.transpose(0,2,1)
                    if label=='back' and metric!='absolute':K=DX[None]@K
                    all_terms[label,bound,metric].append(K)
        kl=np.linalg.norm(kappa[:,1:,1:],ord='fro',axis=(1,2))
        local.append(np.column_stack((y,station,gap,dx,dy,np.degrees(np.arccos(np.clip(dot(T,Ts),-1,1))),kl,abs(kappa[:,0,0]))))
    vals={k:np.vstack(v) for k,v in all_terms.items()}
    return vals,mid,np.vstack(local),panel
def peak(B):return np.linalg.norm(B,2)
def numeric(B):
    v=float(B)
    return db(v*v) if v>0. else None
def run(level,subset):
    times=time.perf_counter();files=[Path(__file__),HERE/'board_base.py',HERE/'angular_basis.py',HERE/'angular_geometry.py',
            HERE/'history_xt.py',FRAME/'sites.json',FRAME/'history.npz',MODE,TARGET/'routes_analytic.json']
    routes=jread(TARGET/'routes_analytic.json');events=jread(FRAME/'sites.json')
    hist=table(FRAME/'history.npz');data=table(MODE)
    n,ng_slow,ng_fast,hslow,hfast,order=LEVELS[level]
    rows=[];diagnostics=[];arrays={};probes=[];emitted=[]
    for e in events:
        fast=min(e['angle_deg'],180.-e['angle_deg'])>3.
        if subset not in ('all',e['site'],'fast' if fast else 'slow'):continue
        start=time.perf_counter()
        ng,h=(ng_fast,hfast) if fast else (ng_slow,hslow)
        a,b=loadsite(e,routes);i=e['source_s_um'];j=e['receiver_s_um']
        site=e['site'];emitted.append(site)
        for which,c,d,s0,t0 in [('receiver',a,b,i,j),('source',b,a,j,i)]:
            knobs=e[which+'_cuts_um']
            values,mid,points,width=response(c,d,s0,t0,which,knobs,data,n,ng,h,order)
            uid0=site+'_'+which
            arrays[uid0+'_trace']=points
            arrays[uid0+'_mid_um']=mid;arrays[uid0+'_panel_um']=width
            bmeta=dict(site=site,board=e['board'],source=e['source'],receiver=e['receiver'],nominal_gap_um=e['nearest_um'],
               nominal_angle_deg=e['angle_deg'],integration_core=which,level=level,ng_core=ng,ng_long=n,angular_order=order,
               largest_panel_um=max(width),n_panels=len(mid),n_core_samples=len(points)*ng*ng,
               start_um=knobs[0],end_um=knobs[-1])
            print(site,which,len(mid),'panels',ng,'^2 core nodes',int(time.perf_counter()-start),'s',flush=True)
            for target in ('out','back'):
                for bound in WINDOW:
                    T=values[target,bound,'total']
                    U=1j*T.sum(axis=0)
                    straight=1j*values[target,bound,'center_no_phase'].sum(axis=0)
                    absolute=values[target,bound,'absolute'].sum(axis=0)
                    assert np.max(abs(U)-absolute)<1.e-10
                    q=uid0+'_'+target+str(int(bound));arrays[q]=U
                    arrays[q+'_no_longitudinal']=straight;arrays[q+'_absolute']=absolute
                    if bound==180.:arrays[q+'_increments']=T
                    base={**bmeta,'destination':'other_output' if target=='out' else 'other_input','projection':target,
                           'radial_cut_um':bound,'taper_um':20.,'operator_key':q}
                    diagnostics.append({**base,'op_peak_raw_db':numeric(peak(U)),
                         'op_odd_raw_db':numeric(peak(U[1:,1:])),'op_00_raw_db':numeric(abs(U[0,0])),
                         'op_0toodd_raw_db':numeric(np.linalg.norm(U[1:,0])),
                         'op_oddto0_raw_db':numeric(np.linalg.norm(U[0,1:])),
                         'unphased_operator_db':numeric(peak(straight)),'absolute_integrand_norm_db':numeric(peak(absolute)),
                         'cancellation_ratio':peak(U)/peak(absolute),'physical_valid':False})
                    for lvl in ('h28w','s28w','h24w','s24w','h32w','s32w'):
                        name=site+'_'+lvl
                        f=hist[name+'_f'];post=hist[name+('_forward' if target=='out' else '_back')]
                        path=e['path_'+target+'_mm'];att=10**(-.005*path/20.)
                        phase=np.exp(1j*hist[lvl+'_carrier']*(1000*path+200))
                        v=U@f;z=post@v*att*phase
                        val=peak(absolute)*np.linalg.norm(f)*np.linalg.norm(post,2)*att
                        assert np.linalg.norm(z)<=val+1.e-10
                        r={**base,'history':lvl,'path_reference_mm':path,'odd_fraction':mag(f[1:])/mag(f),
                           'raw_local_power':mag(v),'raw_local_db':db(mag(v)),'raw_tail_power':mag(z),
                           'raw_tail_db':db(mag(z)),'raw_tail_0_db':db(mag(z[:1])),
                           'same_family_raw_tail_db':db(mag(post@((U*MASK)@f)*att)),
                           'fund_launch_only_raw_tail_db':db(mag(post@U[:,0]*f[0]*att)),
                           'cross_family_raw_tail_db':db(mag(post@((U*(1.-MASK))@f)*att)),
                           'geometric_phase_ignored_tail_db':db(mag(post@straight@f*att)),
                           'absolute_integrand_stress_db':numeric(val),'relative_amplitude':np.linalg.norm(z)/val,
                           'raw_field_key':q+'_'+lvl,'nominal_absolute_db':None,'absolute_valid':False}
                        rows.append(r);arrays[r['raw_field_key']]=z
            step=max(1,len(points)//650)
            for x in points[::step]:
                probes.append(dict(site=site,core=which,relative_um=x[0]-t0,other_um=x[1],gap_um=x[2],
                        local_x_um=x[3],local_y_um=x[4],angle_deg=x[5],odd_coupling_fro_um_inv=x[6],
                        fund_coupling_um_inv=x[7]))
    assert emitted
    np.savez_compressed('operators.npz',**arrays)
    cwrite('diagnostic.csv',diagnostics);cwrite('response.csv',rows);cwrite('trace.csv',probes);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(level=level,subset=subset,sites=emitted,elapsed_seconds=time.perf_counter()-times,
       longitudinal_quadrature='piecewise oscillatory Legendre with analytic exponential moments',
       transverse_quadrature='tensor Gauss-Legendre with isolated modes and multipole exterior',
       envelope='raised cosine in last 20 um before radial cutoff',
       phase_reference='isolated reference planes at each pair closest station',
       interpretation='raw local scalar first-order sensitivity; full bends, radiation and reflections absent from overlap',
       physical_valid=False,receiver_valid=False))
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
