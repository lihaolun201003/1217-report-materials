"""Two complex odd-mode coefficients at exactly fixed total odd fraction.

For a trial power ratio s=a/b, minimize the signed Hermitian form E-sF
on the odd sphere. The stationary multiplier must make the 2x2 reduced
Hessian positive semidefinite. A nonzero residual contributes at most
4*r*||residual|| to the power bound, where r is the odd amplitude.
A positive lower bound on F comes from its fundamental output alone.
This certifies the conditional linear-model endpoint, not physical accuracy.
"""
import math,itertools
import numpy as np
from scipy.optimize import brentq
def minimize(H,eta):
    r=math.sqrt(eta);x0=math.sqrt(1.-eta)
    if not eta:return np.array([1.,0.,0.],complex),0.
    C=H[1:,1:];g=x0*H[1:,0]
    vals,Q=np.linalg.eigh(C)
    lam=vals[0];diff=vals-lam;v=Q.conj().T@g
    zeros=diff<1.e-14
    t=np.zeros(2,complex)
    t[~zeros]=-v[~zeros]/diff[~zeros]
    if np.linalg.norm(v[zeros])<1.e-14 and np.linalg.norm(t)<=r:
        t[0]=math.sqrt(max(0.,eta-float(np.linalg.norm(t)**2)))
        b=0.
    else:
        def fn(b):return float(np.linalg.norm(v/(diff+b))-r)
        if fn(1.e-16)<=0:
            # Tiny component along a nearly singular direction.
            t[0]=math.sqrt(max(0.,eta-float(np.linalg.norm(t)**2)))
            b=0.
        else:
            b=brentq(fn,1.e-16,1.+2.*float(np.linalg.norm(v))/r,xtol=1.e-17,rtol=1.e-13)
            t=-v/(diff+b)
    u=Q@t;u*=r/np.linalg.norm(u)
    e=np.linalg.norm(C@u+g-(lam-b)*u)
    assert e<=1.e-9 and abs(np.linalg.norm(u)-r)<1.e-13
    return np.r_[x0,u],float(e)
def evaluate(H,x):return float((x.conj()@H@x).real)
def extreme(E,F,eta,sign,lb):
    frac=float((E[0,0]/F[0,0]).real);tol=0.
    for i in range(18):
        H=sign*(E-frac*F);x,station=minimize(H,eta)
        pe,pf=evaluate(E,x),evaluate(F,x)
        assert pe>0 and pf>=lb-1.e-10
        ratio=pe/pf
        tol=(abs(evaluate(H,x))+4.*math.sqrt(eta)*station+1.e-13)/lb
        if abs(ratio-frac)<1.e-12 and tol<1.e-9:break
        frac=ratio
    else:raise RuntimeError((eta,sign,frac,ratio,tol))
    assert abs(np.linalg.norm(x)-1.)<1.e-11
    return 10*math.log10(ratio),x,tol,station
def matrix(bundle,scope,eta):
    T,U,L=bundle
    t=T[:1,:] if scope=='fund' else T
    u=U[:1,:] if scope=='fund' else U
    rf=np.linalg.norm(u[:,0])**2;ro=.5*np.linalg.norm(u[:,1:])**2
    reference=(1.-eta)*rf+eta*ro
    fee=10.**(-.005*L/10.)
    G=(t.conj().T@t)*(fee/reference)
    low=math.sqrt(1.-eta)*abs(t[0,0])-math.sqrt(eta)*np.linalg.norm(t[0,1:])
    assert low>0
    return .5*(G+G.conj().T),float(low**2*fee/reference)
def direct(b,scope,x):
    T,U,L=b;sl=slice(0,1 if scope=='fund' else 3)
    return float(-20*math.log10(np.linalg.norm((T@x)[sl])/np.linalg.norm((U@x)[sl]))+.005*L)
def compute(case,banks,weights):
    labels=sorted(case['arms'],key=('E','F','D','Dhalf').index)
    out=[];errs=[]
    for method in sorted({k[0] for k in banks}):
        for sc in ['fund','guided']:
            for eta in weights:
                mapping={a:matrix(banks[method,a],sc,eta) for a in labels}
                for A,B in itertools.combinations(labels,2):
                    if B=='F':a,b=B,A
                    elif A=='D':a,b=B,A
                    else:a,b=A,B
                    # native convention: contrast a-b, so measured ratio is P_b/P_a
                    T,lower=mapping[a];U,_=mapping[b]
                    low,x,e1,r1=extreme(U,T,eta,1,lower)
                    high,y,e2,r2=extreme(U,T,eta,-1,lower)
                    assert high+1.e-10>=low
                    checks=[];detail={}
                    for tag,selected,ans in [('min',x,low),('max',y,high)]:
                        l1=direct(banks[method,a],sc,selected)
                        l2=direct(banks[method,b],sc,selected)
                        checks.append(abs(l1-l2-ans))
                        detail.update({tag+'_first_db':l1,tag+'_second_db':l2})
                        for k,axis in ((1,'X'),(2,'Y')):
                            detail[tag+'_'+axis+'_real']=float(selected[k].real)
                            detail[tag+'_'+axis+'_imag']=float(selected[k].imag)
                    assert max(checks)<1.e-7
                    # Extra test points use both phase axes and eight power partitions.
                    t=np.arange(32);a0=(t%8)/7.
                    vec=np.vstack([np.ones(32)*math.sqrt(1.-eta),np.sqrt(eta*a0)*np.exp(.5j*np.pi*(t//8)),
                                   np.sqrt(eta*(1-a0))*np.exp(2j*np.pi*t/7.)])
                    u=(vec.conj()*(U@vec)).sum(axis=0).real;v=(vec.conj()*(T@vec)).sum(axis=0).real
                    probe=10*np.log10(u/v)
                    assert np.min(probe)>=low-1.e-8 and np.max(probe)<=high+1.e-8
                    out.append(dict(pair=case['pair'],method=method,scope=sc,fraction=eta,contrast=a+'-'+b,
                          angle_deg=case['angle_deg'],height_um=case['height_um'],R_mm=case['R_mm'],
                          F_run_mm=case['F_run_mm'],F_ratio=case['F_ratio'],
                          both_local=case['arms'][a]['local'] and case['arms'][b]['local'],
                          min_db=low,max_db=high,range_db=high-low,
                          maximum_witness_error_db=max(checks),ratio_error_bound=max(e1,e2),min_denominator=lower,
                          max_stationarity=max(r1,r2),**detail))
                    errs.extend([r1,r2])
    return out,errs
