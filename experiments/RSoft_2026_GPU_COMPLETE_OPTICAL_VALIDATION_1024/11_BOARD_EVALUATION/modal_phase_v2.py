"""Phase pressure for a specified set of complex three-mode amplitudes, unit source powers."""
from board_base import *
import numpy as np
from numpy.linalg import norm,eigh,eigvalsh
SEED=20261219
DRAWS=4096
def draws(source_ids):
    # Stable streams are shared between receivers, charts and boards by source port label.
    return np.stack([np.exp(2j*np.pi*np.random.default_rng(np.random.SeedSequence([SEED,int(i)])).random(DRAWS))
           for i in source_ids],axis=1)
def extremum(A):
    """Find a feasible coherent phase and a positive diagonal majorant for its Hermitian Gram matrix."""
    m=A.shape[1]
    p=norm(A)**2
    if p==0.:
        return np.ones(m,complex),0.,0.,0.,0.,0.
    G=(A.conj().T@A)/p
    G=(G+G.T.conj())*.5
    tri=float(np.sum(norm(A,axis=0))**2)
    sigma=float(norm(G-np.diag(np.diag(G)))*p)
    if m==1:return np.ones(1,complex),p,p,tri,0.,sigma
    if m==2:
        z=np.r_[1.,np.exp(1j*np.angle(G[1,0]))]
        hi=p*(1.+2.*abs(G[1,0]));lo=p*(1.-2.*abs(G[1,0]))
        v=norm(A@z)**2
        assert abs(hi-v)<1.e-10*p
        return z,v,max(hi,v),max(tri,v),max(lo,0.),sigma
    H=G-np.diag(np.diag(G));e,V=eigh(G)
    start=np.column_stack((np.ones(m,complex),np.exp(1j*np.angle(V[:,-min(m,3):])),
        np.exp(2j*np.pi*np.random.default_rng(np.random.SeedSequence([SEED,101,m])).random((m,16)))))
    Z=start.copy()
    prior=np.sum(abs(A@Z)**2,axis=0)/p
    for _ in range(90):
        for k in range(m):
            grad=H[k]@Z;take=abs(grad)>1.e-15
            Z[k,take]=np.exp(1j*np.angle(grad[take]))
        y=np.sum(abs(A@Z)**2,axis=0)/p
        assert min(y-prior)>-1.e-10
        if max(y-prior)<1.e-13:break
        prior=y
    best=int(np.argmax(y));z=Z[:,best]*Z[0,best].conj();value=norm(A@z)**2
    # For a diagonal D and |z_i|=1, z^H G z <= trace(D) whenever D-G is PSD.
    # Shift every diagonal equally until the smallest eigenvalue is positive.
    weights=(z.conj()*(G@z)).real
    offset=max(0.,-eigvalsh(np.diag(weights)-G)[0])+1.e-12
    upper=float(min(tri,p*abs(G).sum(),p*m*e[-1],p*(weights.sum()+m*offset)))
    assert value<=upper+1.e-9*p
    return z,value,max(value,upper),max(value,tri),None,sigma
def evaluate(tag,chart,a,d,V):
    assert V.shape==(len(a),3)and np.isfinite(V).all()
    active=np.unique(d);arrivals=np.unique(a)
    phases=draws(arrivals);rng_ids=np.searchsorted(arrivals,a)
    assert np.array_equal(arrivals[rng_ids],a)
    y=np.empty((len(active),DRAWS));det=np.empty((len(active),4));unit=np.empty(len(a),complex);rows=[]
    for n,r in enumerate(active):
        i=np.flatnonzero(d==r);A=V[i].T;G=A.conj().T@A
        w,feasible,upper,triangle,exact_min,sigma=extremum(A);unit[i]=w
        m=len(i);random=phases[:,rng_ids[i]];same=norm(A.sum(axis=1))**2
        p=float(np.trace(G).real);peak_source=a[i[int(np.argmax(np.diag(G).real))]]
        # Numerical cancellation in a synthetic zero is retained, never promoted to a physical null.
        random_power=np.sum(abs(random@A.T)**2,axis=1);y[n]=random_power
        det[n]=p,same,feasible,upper
        assert max(max(random_power),same,feasible)<=upper+1.e-9*max(p,1.e-30)
        assert feasible+1.e-9*max(p,1.e-30)>=same
        p95,p99=np.quantile(random_power,[.95,.99])
        analytic=(p+(feasible-p)*np.cos(np.pi*(1.-np.array([.95,.99]))))if m<=2 else (None,None)
        rows.append(dict(board=tag,chart=chart,receiver=r,count=m,strongest_source=peak_source,
            incoherent_power=p,phase_zero_power=same,coherent_feasible_power=feasible,coherent_majorant_power=upper,
            triangle_power=triangle,minimum_power_if_n_le2=exact_min,random_sigma=sigma,
            random_p95_power=p95,random_p99_power=p99,exact_p95_if_n_le2=analytic[0],exact_p99_if_n_le2=analytic[1],
            incoherent_db=db(p),phase_zero_db=db(same),feasible_db=db(feasible),majorant_db=db(upper),triangle_db=db(triangle),
            phase_lift_db=db(feasible/p)if p else None,optimization_gap_db=db(upper/feasible)if feasible else None,
            monte_carlo_mean_minus_theory_over_mean=(np.mean(random_power)/p-1.)if p else None,
            mean_error_over_standard_error=((np.mean(random_power)-p)*np.sqrt(DRAWS)/sigma)if sigma>1.e-8*p else None,
            absolute_valid=False))
    peak_row=np.argmax(y,axis=0);pmax=y[peak_row,np.arange(DRAWS)]
    summary=dict(board=tag,chart=chart,sources=len(arrivals),receivers=len(active),multiple=sum(1 for r in rows if r['count']>1),
        most_simultaneous=max(r['count']for r in rows),draws=DRAWS,seed=SEED,absolute_valid=False)
    for j,label in enumerate(('incoherent','phase_zero','feasible','majorant')):
        h=np.argmax(det[:,j]);summary[label+'_peak_db']=db(det[h,j]);summary[label+'_receiver']=active[h]
    idx=int(np.argmax(det[:,2]));g=det[idx,2]
    summary.update(maximum_gain_at_a_receiver_db=max(r['phase_lift_db']or 0. for r in rows),
       conditional_peak_gain_db=db(g/max(det[:,0])),conditional_peak_gap_db=db(max(det[:,3])/g),
       random_peak_median_db=db(float(np.median(pmax))),random_peak_p95_db=db(float(np.quantile(pmax,.95))),
       random_peak_p99_db=db(float(np.quantile(pmax,.99))),random_peak_max_db=db(float(max(pmax))),
       random_peak_receiver_count=len(set(active[peak_row])),
       maximum_station_optimization_gap_db=max(r['optimization_gap_db']or 0. for r in rows))
    archive=dict(source=a,receiver=d,station=active,phase_to_maximize_own_receiver=unit,
       incoherent_sum=det[:,0],all_sources_phase_zero=det[:,1],feasible_max_each=det[:,2],majorant_each=det[:,3],
       draw_peak_power=pmax,draw_peak_receiver=active[peak_row],draw_active_mean_power=np.mean(y,axis=0))
    return rows,summary,archive
