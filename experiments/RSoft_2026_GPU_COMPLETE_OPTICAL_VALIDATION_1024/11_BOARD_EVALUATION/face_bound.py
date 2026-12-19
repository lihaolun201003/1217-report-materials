"""Limit a specific endpoint projection term inside the frozen-tangent, scalar, three-mode calculation.
This is not a bound on XT, scattering, curved-geometry modeling error or Maxwell fields.
"""
from board_base import *
from trace_operator import get,mapping,subdivide
from flux_fields import MODE,SEM,table
from scipy.special import k0,k1,i0,k0e,i0e
from scipy.integrate import quad
import numpy as np,time
def entry(h=24.):
    name='face_shell_'+str(round(h))
    deps=['board_signed_gauge']+['board_traj_geom_'+t for t in BOARDS]
    return (name,'face_bound.py',[str(h)],['checks.json','sides.csv','pairs.csv','boards.csv','proof.csv','sources.csv','catalog_items.json'],
        dict(priority=12.087 if h<30 else 12.093,lane='num',ram=377,group='board_true_core',limit=3,deps=deps))
def numerical(D,g):
    # Positive angular integral of K0 via its zeroth harmonic, independent radial quadrature.
    def integrand(x):
        return x*k0e(g*x)*k0e(g*max(D,x))*i0e(g*min(D,x))*np.exp(g*(D-x-max(D,x)+min(D,x)))
    computed=sum(quad(integrand,a,b,epsabs=1.e-10,epsrel=1.e-11,limit=200)[0]for a,b in [(0.,D),(D,np.inf)])*2.*np.pi*np.exp(-g*D)
    exact=np.pi*D*k1(g*D)/g
    return dict(distance_um=D,gamma_per_um=g,analytic_um2=exact,quadrature_um2=computed,relative_error=abs(computed/exact-1.))
def envelope(d,c,gamma,nu):
    # Drop sqrt(c) <= 1. Upper bound the 3x3 norm by 3 times the worst entry.
    core=3.5*np.sqrt(2.);D=d-core*(1.+1./c)
    assert min(np.atleast_1d(D))>0.
    g=gamma*c
    return 3.*(7.*nu/(2.*np.pi))**2*(np.pi*D/g)*k1(g*D)
def analysis(tag,h,gamma,nu):
    q,C=get(tag);n=len(q['source']);idx=np.arange(n)
    x=q['knots'];v=q['reverse_row0']
    assert np.array_equal(v[v],idx)and np.array_equal(q['source'][v],q['receiver'])
    i=x[:,0].astype(int);left=x[:,1];right=x[:,2]
    # Exact straight middle never reaches the active shell if its distance is below 120 um.
    flat=x[:,3].astype(bool);a=np.full(n,np.inf);b=np.full(n,-np.inf)
    np.minimum.at(a,i,left);np.maximum.at(b,i,right)
    for z in [a,b]:
        t,d,c,*_=mapping(C,q,idx,z)
        assert min(d)>219.99999 and max(d)<220.00001
    if np.any(flat):assert max(q['gap_um'][i[flat]])<120.
    keep=~flat
    num=np.maximum(1,np.ceil((right[keep]-left[keep])/h).astype(int))
    I,l,u,_=subdivide(i[keep],left[keep],right[keep],num,flat[keep])
    kappa=max(C.k)+1.e-12;minc=np.ones(n)
    # At the middle of each subinterval, |d'| <=1 guarantees d <= 225+h/2.
    budget=235.+.5*h;speed=1./(1.-kappa*budget);assert speed<1.08
    data={g:np.zeros((n,5))for g in (140.,180.)}
    for start in range(0,len(I),12000):
        sl=slice(start,start+12000)
        ids=I[sl];span=u[sl]-l[sl]
        t,d,c,rate,A,B=mapping(C,q,ids,.5*(u[sl]+l[sl]))
        assert max(abs(rate))<=speed+1.e-9
        cc=np.maximum(0.,c-1.e-9-kappa*(1.+speed)*.5*span)
        assert min(cc)>.85
        dp=np.sqrt(np.maximum(0.,1.-cc*cc));rad=.5*span*dp+2.e-6
        np.minimum.at(minc,ids,cc)
        for radius,acc in data.items():
            low=radius-20.;lo=np.maximum(low,d-rad);hi=np.minimum(radius,d+rad)
            selected=hi>=lo
            if not np.any(selected):continue
            # On relevant panels the nearest station remains within the actual guide.
            y=t[selected];ix=ids[selected];half=.5*span[selected]
            assert min(y-speed*half)>-.01 and min(C.L[q['receiver'][ix]]-y-speed*half)>-.01
            where=np.minimum(hi[selected],np.maximum(lo[selected],low+10.))
            slope=np.sin(np.pi*(where-low)/20.)*(np.pi/40.)+1.e-12
            var=span[selected]*dp[selected]*slope
            scale=envelope(lo[selected],cc[selected],gamma,nu)
            np.add.at(acc[:,0],ix,var)
            np.add.at(acc[:,1],ix,var*scale)
            np.add.at(acc[:,2],ix,1.)
            np.add.at(acc[:,3],ix,span[selected])
            np.maximum.at(acc[:,4],ix,scale)
    sides=[];pairs=[];boards=[]
    for radius,acc in data.items():
        for r,l0 in enumerate(acc):
            common=dict(board=tag,source=int(q['source'][r]),receiver=int(q['receiver'][r]),trace_row0=r,cap_um=radius,
              taper_start_um=radius-20.,panel_max_um=h,absolute_valid=False)
            sides.append(dict(**common,min_cos_lower=minc[r],max_route_kappa_um_inv=kappa,max_nearest_speed=speed,
              gate_total_variation_allowance=l0[0],face_amplitude_allowance=l0[1],allowance_db=db(l0[1]**2),
              intersected_panels=int(l0[2]),support_length_um=l0[3],largest_local_overlap=l0[4]))
            total=acc[r,1]+acc[v[r],1]
            assert l0[0]>=1.999 and total>0.
            pairs.append(dict(**common,reverse_row0=int(v[r]),source_allowance=acc[r,1],receiver_allowance=acc[v[r],1],
              both_charts_amplitude_allowance=total,both_charts_allowance_db=db(total**2)))
        z=acc[:,1]+acc[v,1];j=np.argmax(z)
        boards.append(dict(board=tag,cap_um=radius,panel_max_um=h,directions=n,min_cos_lower=min(minc),worst_face_source=int(q['source'][j]),
          worst_face_receiver=int(q['receiver'][j]),max_total_variation=max(acc[:,0]),max_allowance_db=db(max(z)**2),
          median_allowance_db=db(np.median(z)**2),absolute_valid=False))
    print(tag,boards[-1],flush=True)
    return sides,pairs,boards
def main(h):
    assert 0.<h<=96.
    F=table(MODE);gamma=float(min(F['gamma']))-1.e-9;nu=float(F['nu'])+1.e-9
    assert abs(nu-(2.*np.pi/1.31)**2*(1.5065**2-1.5**2))<1.e-6
    files=[Path(__file__),HERE/'board_base.py',HERE/'trace_operator.py',HERE/'trace_geometry.py',HERE/'flux_fields.py',
       SEM/'spectral.py',MODE,JOB/'signed_gauge/overlap.csv']
    proof=[numerical(d,g)for d in (40.,110.,150.,180.,220.)for g in [.9*gamma,gamma,.509]]
    error=max(p['relative_error']for p in proof);assert error<1.e-8
    cwrite('proof.csv',proof)
    sides=[];pairs=[];boards=[]
    for tag in BOARDS:
        folder=JOB/f'traj_geom_{tag}';files.extend(folder/n for n in ['curve.npz','task.json','intervals.csv','knots.csv'])
        a,b,c=analysis(tag,h,gamma,nu);sides+=a;pairs+=b;boards+=c
    assert len(pairs)==2*3978
    cwrite('sides.csv',sides);cwrite('pairs.csv',pairs);cwrite('boards.csv',boards);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(cases=len(pairs)//2,boards=len(BOARDS),gamma=gamma,nu=nu,max_convolution_relative_error=error,panel_max_um=h,
        model='Lossless frozen tangent. Scalar source and receive longitudinally phased unit-power bases, three orthogonal isolated guides modes each.',
        term='The sum of projected differences attributable solely to an overlap term integrated against the radial gate derivative in each chart.',
        limit='Positive convolution in the frozen-mode model with unit norm input and suffix, verified for the selected continuous interior feet. Not a physical upper bound for transfer, solver errors, curvature, radiation or reflections.',
        absolute_valid=False))
    jwrite('catalog_items.json',[dict(board='ALL',section='real_structure',kind='gate_projection_'+p.split('.')[0]+'_'+str(round(h)),name=p,
        units='um, amplitude, dB',scope='Finite frozen-tangent face term, summed independently for the two chart cutoffs.',
        tier='conditional_model_diagnostic',status='PARTIALLY_VALIDATED',notes='Norm estimate on endpoint projection contamination only. Physical crosstalk is unresolved.')
        for p in ['sides.csv','pairs.csv','boards.csv','proof.csv']])
if __name__=='__main__':main(float(sys.argv[1]))
