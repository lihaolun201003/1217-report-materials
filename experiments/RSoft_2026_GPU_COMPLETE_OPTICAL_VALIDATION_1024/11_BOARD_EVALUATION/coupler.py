"""Evaluate the frozen scalar Green kernel at signed offsets, with independent checks."""
from board_base import *
from scipy.special import k0
import numpy as np
from functools import lru_cache
KFILE=OLDXT/'modal/exposure/kernel.npz'
GREEN=OLDXT/'modal/green_checks.csv'

def mixer(k,L):
    """(A_0,A_x,A_y) order. No cross-family phase matching assumed."""
    w,M=np.linalg.eigh(k)
    C=(M*np.cos(w*L))@M.T
    T=(M*np.sin(w*L))@M.T
    return C,T

def main():
    sections=JOB/'sections'
    files=[KFILE,GREEN,sections/'events.csv',sections/'outside_domain.csv',Path(__file__),HERE/'board_base.py']
    with np.load(KFILE,allow_pickle=False) as z:
        X,Y,gamma,beta,auto=[z[k] for k in ('X','Y','gamma','beta','auto')]
    assert np.max(abs(beta**2-gamma**2-(2*np.pi*1.5/1.31)**2))<1e-10
    assert X.shape==Y.shape==(55,55) and np.max(abs(np.diff(X,axis=1)-.25))<1e-10
    @lru_cache(maxsize=None)
    def lookup(dx,dy):
        r=np.hypot(X-dx,Y-dy)
        c0=k0(gamma[0]*r)
        c1=k0(gamma[1]*r)
        m=np.zeros((3,3))
        m[0,0]=np.sum(c0*auto[0])
        m[1,1],m[1,2],m[2,2]=np.sum(c1*auto[1:],axis=(1,2))
        m[2,1]=m[1,2]
        return m
    check=[]
    for row in cread(GREEN):
        if (float(row['grid_um']),float(row['half_um']))!=(.25,49.):continue
        d=float(row['dy_um'])
        k=lookup(0.,d)
        a=np.linalg.norm(k[1:,1:],2)
        check.append(dict(dy_um=d,rel0=abs(k[0,0]/float(row['k0_um_inv'])-1),rel1=abs(a/float(row['kmax_odd_um_inv'])-1)))
    assert max(max(r['rel0'],r['rel1']) for r in check)<1e-10
    ref={}
    for name in ('Z1778','Z2177'):
        f=OLDXT/('modal/'+name+'_sections.csv')
        files.append(f)
        for r in cread(f):ref[name,int(r['i']),int(r['j'])]=r
    direct=cread(sections/'events.csv')
    opposing=[r for r in cread(sections/'outside_domain.csv') if r['sense']=='counter']
    coef=[];control=[];ex=[];matrix=[];stat=[];unitarity=[];reciprocity=[]
    for r in direct+opposing:
        tag=r['board'];i=int(r['source']);j=int(r['receiver']);dx=float(r['dx_um']);dy=float(r['dy_um']);L=float(r['length_um'])
        assert math.hypot(dx,dy)>49.99998
        k=lookup(dx,dy);kr=lookup(-dx,-dy)
        C,T=mixer(k,L)
        unitarity.append(np.linalg.norm(C.T@C+T.T@T-np.eye(3)))
        reciprocity.append(np.linalg.norm(k-kr)/np.linalg.norm(k))
        assert np.max(abs(T.T-T))<1e-12 and np.max(abs(C.T@T-T.T@C))<1e-12
        p0=float(T[0,0]**2);pOdd=float(np.linalg.norm(T[1:,1:],ord=2)**2)
        n=np.linalg.norm(k[1:,1:],ord=2)
        assert abs(pOdd-math.sin(L*n)**2)<1e-12
        subset=dict(board=tag,event=int(r['event']),source=i,receiver=j,dx_um=dx,dy_um=dy,length_um=L,
           k0_um_inv=k[0,0],kxx_um_inv=k[1,1],kxy_um_inv=k[1,2],kyy_um_inv=k[2,2],kmax_odd_um_inv=n,
           theory_only=True,physical_fundamental_split_resolved=False)
        if r['sense']!='co':
            control.append({**subset,'use':'geometry-only kernel values; counter-propagating endpoint not represented'})
            continue
        out=dict(**subset,p0=p0,pOdd=pOdd,x_pure_power=float(T[:,1]@T[:,1]),y_pure_power=float(T[:,2]@T[:,2]),
             pure_fund_db=db(p0),pure_odd_strong_axis_db=db(pOdd),one_pct_odd_strong_axis_db=db(.99*p0+.01*pOdd))
        coef.append(out)
        matrix.append(T)
        if (tag,i,j) in ref:
            prior=ref[tag,i,j]
            ex.append(dict(board=tag,event=int(r['event']),source=i,receiver=j,
                gap_delta_um=abs(math.hypot(dx,dy)-float(prior['gap_um'])),L_delta_um=abs(L-1000*float(prior['length_mm'])),
                fund_delta_db=abs(db(p0)-float(prior['fund_db'])),odd_delta_db=abs(db(pOdd)-float(prior['odd_db']))))
    assert len(ex)==199
    assert max(max(r[k] for k in ('gap_delta_um','L_delta_um','fund_delta_db','odd_delta_db')) for r in ex)<1e-6
    assert max(unitarity)<1e-10 and max(reciprocity)<1e-10
    cwrite('kernel_checks.csv',check);cwrite('legacy_sections.csv',ex)
    cwrite('local_coefficients.csv',coef)
    cwrite('counter_kernel_only.csv',control)
    np.savez_compressed('operators.npz',transfer_without_i=np.array(matrix),
        tags=np.array([r['board'] for r in coef]),event=np.array([r['event'] for r in coef]),
        gamma_um_inv=gamma,beta_um_inv=beta)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(events=len(coef),kernel_cache_unique=lookup.cache_info().currsize,reference_sections=len(ex),
        max_fund_db_difference=max(r['fund_delta_db'] for r in ex),max_odd_db_difference=max(r['odd_delta_db'] for r in ex),
        max_unitarity_residual=max(unitarity),max_reciprocal_coefficient_error=max(reciprocity),
        numerical_type='binary64',mode_profile='scalar_0.25um_49um',absolute_native=False))
if __name__=='__main__':main()
