"""Real-space finite skew slab integral with direct, signed emitter and receiver core quadratures."""
from board_base import *
from angular_basis import MODE,mesh,SEM,tail,leggauss
from history_xt import table
from gauge_check import pack,decode
from numpy.linalg import norm
import numpy as np
import time
OTHER=SEM/'skew/bare_O2'
INPUT=JOB/'signed_gauge'
CONFIG={'C':(12,8,190.,235.,10),'M':(18,12,110.,280.,14),'F':(26,16,70.,320.,18)}
JX=np.diag([1.,-1.,1.]);JY=np.diag([1.,1.,-1.])
def job(k):
    return (f'real_slab_{k}','bare_contrast.py',[k],
      ['checks.json','results.csv','elements.csv','reversal.csv','operators.npz','sources.csv'],
      dict(lane='num',ram=348,priority=17.08+.002*list(CONFIG).index(k),group='board_slab',limit=1,
       deps=['board_signed_gauge','skew_bare_O2']))
def power(a):return np.vdot(a,a).real
def direct(d,p,k,receiver):
    g,n,h,radial,order=CONFIG[k]
    U,V,phi=mesh(d,g);b=d['beta']
    alpha=np.deg2rad(float(p['signed_receiver_in_source_deg']));s=np.sin(alpha);c=np.cos(alpha)
    assert c>.99 and abs(s)>.009
    dy=float(p['dy_um'])
    assert abs(float(p['dx_um']))<1.e-8 and abs(float(p['dlong_um']))<1.e-8
    sa,sb,ra,rb=[float(p[q+'_straight_'+r+'_um'])for q in ('source','receiver')for r in ('before','after')]
    if receiver:
        # Source coordinates at a point U,V in the receiving core.
        lo=np.maximum(-ra,(-sa+U*s)/c)
        hi=np.minimum(rb,(sb+U*s)/c)
    else:
        # Receiver coordinates at a point U,V in the source core. No sign correction after quadrature.
        lo=np.maximum(-sa,(-ra-U*s)/c)
        hi=np.minimum(sb,(rb-U*s)/c)
    full=max(hi-lo)
    # Independent truncation of very long exponential tails, varied at each grid.
    L=(radial+3.5)/abs(s)
    lo=np.maximum(lo,-L);hi=np.minimum(hi,L)
    length=hi-lo;assert min(length)>0.
    u,w=leggauss(n);m=int(np.ceil(max(length)/h))
    node=((np.arange(m)[:,None]+.5+u*.5)/m).ravel();weight=np.tile(w*.5/m,m)
    ans=np.zeros((3,3),complex);scale=d['nu']/(2.*np.sqrt(np.outer(b,b)))
    batch=max(1,32000//(g*g));minimum=1.e6;cost=0.
    for l in range(0,len(node),batch):
        sl=slice(l,l+batch)
        z=lo[None,:]+node[sl,None]*length[None,:];wt=weight[sl,None]*length[None,:]
        zgen=(c*z+(-1 if receiver else 1)*s*U).ravel()
        x=(c*U+(1 if receiver else -1)*s*z).ravel();y=np.broadcast_to(V+(dy if receiver else -dy),z.shape).ravel()
        gaps=np.hypot(x,y);minimum=min(minimum,min(gaps));cost+=len(gaps)
        gamma=tail(x,y,d,order)
        # Combine the two rapid phases in a cancellation-safe form element by element.
        center=z.ravel()
        delta=(c-1.)*center+(-1. if receiver else 1.)*np.broadcast_to(U,z.shape).ravel()*s
        assert max(abs(center+delta-zgen))<1.e-8
        for j in range(3):
            for i in range(3):
                if receiver:
                    arg=(b[i]-b[j])*center+b[i]*delta
                    integrand=gamma[i]*np.exp(1j*arg)
                    ans[j,i]+=np.sum(wt*integrand.reshape(z.shape)*phi[j])
                else:
                    arg=(b[i]-b[j])*center-b[j]*delta
                    integrand=gamma[j]*np.exp(1j*arg)
                    ans[j,i]+=np.sum(wt*integrand.reshape(z.shape)*phi[i])
    return 1j*scale*ans,dict(slab_longest_um=full,integrated_longest_um=max(length),n_panels=m,min_gap_to_other_axis_um=minimum,
        quadrature_points=int(cost),n_core=g,n_long=n,maximum_panel_um=max(length)/m,radial_limit_um=radial,multipole_order=order)
def change(x,y):return norm(x-y,2)/norm(y,2)
def run(k):
    d=table(MODE);src=cread(INPUT/'bare_aligned.csv');query=cread(OTHER/'operators.csv')
    assert len(src)==6
    keys={(int(r['source']),int(r['receiver']),r['window'],int(r['order'])):r for r in query}
    matrices={};arr={};res=[];element=[];audit=[];cost=time.perf_counter()
    for p in src:
        s=int(p['source']);t=int(p['receiver'])
        f=decode(p['incident_04']);R=decode(p['suffix_04']);assert np.allclose(f,decode(p['incident_modals']))
        for label,target,receive in [('receiver','limited',True),('emitter','limited_dual',False)]:
            M,stats=direct(d,p,k,receive)
            matrices[s,t,label]=M
            u=keys[s,t,target,16];w=keys[s,t,target,20];N=decode(u['operator']);Q=decode(w['operator'])
            name=f'u{s}_{t}_'+label
            arr[name+'_direct']=M;arr[name+'_fourier16']=N;arr[name+'_fourier20']=Q
            anchor=dict(board='O2',source=s,receiver=t,integrated_core=label,tier=k)
            z=M@f;y=R@z
            x=R@(M[:,0]*f[0]);v=R@(M[:,1:]@f[1:])
            assert norm(y-x-v)<1.e-14
            change0=change(M,N);change1=change(M,Q)
            # Off-diagonal parity is tested directly, not inferred from modal power.
            r=dict(**anchor,angle_deg=p['signed_receiver_in_source_deg'],dy_um=p['dy_um'],**stats,
              maximum_direct_db=db(norm(M,2)**2),local_pre_alpha_db=db(power(z)),post_pre_alpha_db=db(power(y)),
              port0_pre_alpha_db=db(power(y[:1])),post_even_input_db=db(power(x)),post_odd_input_db=db(power(v)),
              fourier16_db=u['suffix_db'],fourier20_db=w['suffix_db'],relative_matrix_16=change0,relative_matrix_20=change1,
              direct_minus_fourier16_db=db(power(y)/power(R@N@f)),direct_minus_fourier20_db=db(power(y)/power(R@Q@f)),
              relative_error_if_X_flipped=change(M,JX@N@JX),relative_error_if_Y_flipped=change(M,JY@N@JY),
              relative_error_if_XY_flipped=change(M,(JX@JY)@N@(JX@JY)),operator_key=name,absolute_valid=False)
            res.append(r)
            for j in range(3):
                for i in range(3):
                    element.append(dict(**anchor,input_mode='FXY'[i],output_mode='FXY'[j],
                        direct_re=M[j,i].real,direct_im=M[j,i].imag,fourier16_re=N[j,i].real,fourier16_im=N[j,i].imag,
                        fourier20_re=Q[j,i].real,fourier20_im=Q[j,i].imag,absolute_difference=abs(M[j,i]-N[j,i]),
                        difference_over_matrix_norm=abs(M[j,i]-N[j,i])/norm(N,2)))
            print(s,t,label,round(r['post_pre_alpha_db'],7),round(r['direct_minus_fourier16_db'],8),change0,
              int(time.perf_counter()-cost),'s',flush=True)
    for (s,t,role),M in matrices.items():
        opposite='emitter'if role=='receiver'else'receiver'
        if(t,s,opposite)not in matrices:continue
        N=matrices[t,s,opposite];err=change(M,-N.conj().T)
        audit.append(dict(board='O2',source=s,receiver=t,core=role,swapped_core=opposite,tier=k,
          relative_reversal_error=err,error_if_transpose_only=change(M,N.T),
          relative_same_direction_dual_difference=change(M,matrices[s,t,opposite]),absolute_valid=False))
    assert len(audit)==8
    cwrite('results.csv',res);cwrite('elements.csv',element);cwrite('reversal.csv',audit)
    np.savez_compressed('operators.npz',**arr)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',HERE/'gauge_check.py',HERE/'angular_basis.py',MODE,
        SEM/'skew.py',SEM/'skew_board.py',OTHER/'operators.csv',OTHER/'summary.csv',OTHER/'task.json',
        INPUT/'bare_aligned.csv',INPUT/'overlap.csv',INPUT/'task.json']))
    jwrite('checks.json',dict(tier=k,cases=len(res),elements=len(element),reversal_controls=len(audit),
        largest_relative_matrix_16=max(x['relative_matrix_16']for x in res),largest_relative_matrix_20=max(x['relative_matrix_20']for x in res),
        largest_post_difference_db=max(abs(x['direct_minus_fourier20_db'])for x in res),
        largest_role_reversal_error=max(x['relative_reversal_error']for x in audit),
        gauge='F positive. Local X and Y positive on their positive half-axes. Signed receiver yaw and height relative to source frame.',
        identity='M_emitter(i,j) = -adjoint(M_receiver(j,i)) for role exchange with unchanged forward directions. Not an S-parameter measurement.',
        omitted='Bending outside the common interval, radiation at joins, source depletion and material loss',absolute_valid=False))
if __name__=='__main__':run(sys.argv[1])
