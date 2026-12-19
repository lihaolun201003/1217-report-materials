"""Refine the finite-template estimate by parity and bound the scalar normal flux including the receiving gradient."""
from board_base import *
from flux_fields import MODE,SEM,table
from scipy.special import k1,k0,k1e,i0e,k0e
from scipy.integrate import quad
import numpy as np
def job(h):
    return (f'flux_cap_{h}','face_flux_cap.py',[str(h)],['checks.json','moments.csv','pairs.csv','sides.csv','boards.csv','proof.csv','sources.csv','catalog_items.json'],
        dict(lane='num',ram=307,priority=12.11,group='board_true_core',limit=3,deps=[f'board_face_shell_{h}']))
def normal_factor(c,d,D,fast,slow,b0,b1,m):
    # All arguments except m can be row vectors. c is a LOWER estimate, d the radial start of the taper.
    a=3.5*np.sqrt(2.)
    # Opposite fundamental/odd rates matter. The F-to-F entry is bounded by relaxing only one rate to the odd rate.
    mixed=np.minimum(1.,2.*slow/(D*c*(fast*fast-slow*slow)))
    # Exact normalization factors for each tangent plane stay within these constants for all three modes.
    phase=b0/b1
    z=slow*c*D
    grad=(2.*slow+np.pi*np.exp(2.)/(c*D)*np.sqrt(z/(z-2.)))*np.sqrt(1.-c*c)/(2.*b1)
    # Replace isotropic endpoint distance D by d minus only the signed projected core offsets.
    parity=np.sqrt((d+a*(1.+1./c))/D)*np.exp(-slow*a*(1.+c))
    def factor(g,ph):
        # Positive symmetric three by three envelope. Compute its Perron root analytically using X/Y degeneracy.
        f=m[0];o=max(m[1],m[2]);mix=mixed*ph+g;odd=ph+g
        u=f*f*mix;v=2.*o*o*odd;w2=2.*(f*o*mix)**2
        root=.5*(u+v+np.sqrt((u-v)**2+4.*w2))
        return parity*root/(3.*49.)
    return factor(grad,phase),factor(0.,1.),grad,mixed,parity
def convolution(D,g,a):
    # Independent radial quadrature around the differentiated pole, before imposing core moments.
    def radial(x,mode):
        if mode=='gradient':
            amp=g*k1e(g*x);rate=g
        elif mode=='mixed':
            amp=k0e(a*x);rate=a
        else:
            amp=k0e(g*x);rate=g
        return x*amp*i0e(g*min(x,D))*k0e(g*max(x,D))*np.exp(g*(D+min(x,D)-max(x,D))-rate*x)
    def integ(mode):return sum(quad(radial,x,y,args=(mode,),epsrel=1.e-10,epsabs=1.e-9,limit=240)[0]for x,y in [(0.,D),(D,np.inf)])*2.*np.pi*np.exp(-g*D)
    q0=integ('normal');q1=integ('gradient');qm=integ('mixed')
    exact=np.pi*D*k1(g*D)/g;cross=2.*np.pi*(k0(g*D)-k0(a*D))/(a*a-g*g)
    GM=2.*g+np.pi*np.exp(2.)/D*np.sqrt(g*D/(g*D-2.))
    CM=2.*g/(D*(a*a-g*g))
    return dict(distance_um=D,gamma=g,fundamental_rate=a,equal_relative_error=abs(q0/exact-1.),mixed_relative_error=abs(qm/cross-1.),
       exact_gradient_ratio=q1/q0,gradient_allowance_per_um=GM,mixed_ratio=qm/q0,mixed_allowance=CM,
       gradient_utilization=q1/(q0*GM),mixed_utilization=qm/(q0*CM))
def main(h):
    src=JOB/f'face_shell_{h}';files=[Path(__file__),HERE/'board_base.py',HERE/'face_bound.py',MODE,SEM/'spectral.py',
                              *(src/n for n in ['sides.csv','pairs.csv','proof.csv','checks.json','task.json'])]
    f=table(MODE);slow,fast=float(min(f['gamma']))-1.e-9,float(max(f['gamma']))-1.e-9
    high,low=float(max(f['beta']))+1.e-9,float(min(f['beta']))-1.e-9
    assert abs(jread(src/'checks.json')['gamma']-slow)<1.e-13
    x=f['x'];w=f['w'];phi=f['f'];W=np.outer(w,w);r=np.hypot(x[:,None],x[None,:])
    assert max(abs(x+x[::-1]))<1.e-8 and min(w)>0. and abs(sum(w)-7.)<1.e-8
    modes=abs(phi)*W[None,:,:]
    # For an exact even distribution, integrate cosh. Pair weights conservatively for rounded stored fields.
    symmetric=np.maximum(modes,modes[:,::-1,::-1])
    p=np.sum(phi**2*W,axis=(1,2));l1=np.sum(modes,axis=(1,2));m=np.sum(symmetric*np.cosh(slow*r),axis=(1,2))+1.e-8
    cont=7.*np.sqrt((1.+np.exp((7.*slow)**2/6.))/2.)*np.ones(3)
    assert max(abs(m-m[[0,2,1]]))<1.e-8
    cwrite('moments.csv',[dict(mode='FXY'[i],core_probability=p[i],l1_area=l1[i],core_moment_cap=m[i],continuum_unit_moment=cont[i],
             discrete_symmetry_padding=np.sum(symmetric[i]-modes[i]),absolute_valid=False)for i in range(3)])
    proof=[convolution(d,slow*c,fast*c)for d in (40.,105.,148.,161.,228.)for c in (.85,.95,1.)]
    assert max(max(r['mixed_relative_error'],r['equal_relative_error'])for r in proof)<1.e-7
    assert max(max(r['gradient_utilization'],r['mixed_utilization'])for r in proof)<1.000001
    cwrite('proof.csv',proof)
    side=cread(src/'sides.csv');c=np.array([float(r['min_cos_lower'])for r in side]);d=np.array([float(r['taper_start_um'])for r in side])
    assert min(c)>.85 and max(c)<=1. and min(d)>=120.
    D=d-3.5*np.sqrt(2.)*(1.+1./c)
    z,y,g,e,v=normal_factor(c,d,D,fast,slow,high,low,m)
    pc,po,*_=normal_factor(c,d,D,fast,slow,high,low,cont)
    assert min(z)>0. and max(pc)<1. and max(z-pc)<0.
    store={};sides=[]
    def key(r):return (r['board'],int(r['source']),int(r['receiver']),int(float(r['cap_um'])))
    for j,r0 in enumerate(side):
        r=dict(r0);base=float(r0['face_amplitude_allowance'])
        r.update(legacy_allowance=base,legacy_allowance_db=db(base**2),continuous_flux_allowance=pc[j]*base,
            continuous_overlap_allowance=po[j]*base,face_amplitude_allowance=z[j]*base,allowance_db=db((z[j]*base)**2),
            discrete_overlap_allowance=y[j]*base,refinement=z[j],axial_gradient_factor=g[j],mixed_factor=e[j],parity_factor=v[j])
        sides.append(r);store[key(r)]=r
    pairs=[];group={}
    for r in cread(src/'pairs.csv'):
        t,i,j,cap=key(r);one=store[t,i,j,cap];two=store[t,j,i,cap]
        def total(k):return one[k]+two[k]
        a=total('face_amplitude_allowance');b=total('continuous_flux_allowance');q=total('discrete_overlap_allowance')
        base=total('legacy_allowance')
        assert abs(base-float(r['both_charts_amplitude_allowance']))<1.e-13
        r.update(legacy_both_db=db(base*base),continuous_both=b,continuous_both_db=db(b*b),discrete_L2_both=q,discrete_L2_both_db=db(q*q),
           both_charts_amplitude_allowance=a,both_charts_allowance_db=db(a*a),source_allowance=one['face_amplitude_allowance'],
           receiver_allowance=two['face_amplitude_allowance'],continuous_source=one['continuous_flux_allowance'],
           continuous_receiver=two['continuous_flux_allowance'],improvement_db=db((base/a)**2))
        pairs.append(r);group.setdefault((t,cap),[]).append(r)
    boards=[]
    for (tag,r),arr in group.items():
        g=max(arr,key=lambda x:x['both_charts_allowance_db'])
        boards.append(dict(board=tag,panel_max_um=h,cap_um=r,n=len(arr),max_discrete_normal_db=g['both_charts_allowance_db'],
            max_generic_normal_db=max(y['continuous_both_db']for y in arr),median_discrete_normal_db=np.median([q['both_charts_allowance_db']for q in arr]),
            min_improvement_db=min(z['improvement_db']for z in arr),source=g['source'],receiver=g['receiver'],absolute_valid=False))
    cwrite('pairs.csv',pairs);cwrite('sides.csv',sides);cwrite('boards.csv',boards);cwrite('sources.csv',manifest(files))
    diag=dict(cases=len(pairs)//2,boards=len(BOARDS),panel_max_um=h,maximum_gradient_utilization=max(r['gradient_utilization']for r in proof),
       maximum_mixed_utilization=max(r['mixed_utilization']for r in proof),min_improvement_db=min(r['improvement_db']for r in pairs),
       max_discrete_normal_db=max(r['both_charts_allowance_db']for r in pairs if float(r['cap_um'])==180.),
       max_continuous_normal_db=max(r['continuous_both_db']for r in pairs if float(r['cap_um'])==180.),absolute_valid=False)
    jwrite('checks.json',dict(**diag,scope='Aperture normal flux inner product for a phase-weighted isolated guided pair on a tangent-plane cut. Includes the receiver transverse normal derivative.',
         discrete='The positive stored quadrature and core amplitudes provide three distinct cosh moments. Singular values and geometry allowances vary by direction.',
         continuous='Companion envelope for any even-magnitude unit-norm mode on the seven micrometre square with the same decay constant.',
         limitations='Frozen tangent and unit amplitude propagation. Does not constrain physical transfer, distributed curvature or scattering.'))
    jwrite('catalog_items.json',[dict(board='ALL',section='real_structure',kind=f'normal_cap_{h}_'+p.split('.')[0],name=p,units='um, amplitude, dB',
       scope='Normal face term of the scalar isolated modes in the cutoff region, with separate quadrature and continuous estimates.',
       tier='conditional_model_diagnostic',status='PARTIALLY_VALIDATED',notes='Uses unequal fundamental and odd decay, paired core moments, and a transverse derivative envelope. No physical crosstalk bound.')
       for p in ['pairs.csv','sides.csv','boards.csv','proof.csv','moments.csv']])
    print(diag,flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
