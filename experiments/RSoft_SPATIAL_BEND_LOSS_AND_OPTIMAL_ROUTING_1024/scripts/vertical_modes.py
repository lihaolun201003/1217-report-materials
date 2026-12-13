"""Middle-plane decomposition of ordinary vertical S bends.
Transpose symmetry of the scalar propagator (unconjugated reciprocity)
makes the amplitude algebra exact in the retained nodal basis.
The residual includes the whole orthogonal complement; it is not all radiation.
"""
from sem_forward import Solver,CONFIGS,CACHE
from sem_check import guard
from field import vertical
from common import *
import gc,psutil
D=ROOT/'06_physical_mechanism/vertical'
R=15000.
HEIGHTS=[*range(50,451,50),700]
LEVELS=['s28w','h28w','h32w']
def expansion(level):
    guard()
    q=Solver(CONFIGS[level])
    lead=q.c.lead
    start=q.apply(lead,0.,0.,q.start)[0]
    first=vertical(50)[0]
    kval,(_,perm)=q.transform(*first[1:])
    _,(forward,_)=q.transform(*first[1:])
    w,U,W=q.get(kval)
    pre=W@start[forward]
    mirror=np.arange(q.n**2).reshape(q.n,q.n)[::-1,:].ravel()
    assert np.linalg.norm(start[mirror]-start)<1.e-10
    parity=np.array([1.,1.,-1.])
    assert np.max(abs(q.modes[:,mirror]-q.modes*parity[:,None]))<1e-10
    known={a['id']:a for a in jread(CACHE/'controls'/(level+'.json'))['records']}
    fixed={vertical(h)[0][0]:h for h in HEIGHTS}
    values=np.array(sorted({*np.arange(0.,max(fixed),5.),*fixed}))
    rows=[];checks=[]
    def power(u):return abs(u)**2
    def db(u):return -10*math.log10(u)
    for a in range(0,len(values),32):
        ls=values[a:a+32]
        v=(U@(np.exp(1j*w[:,None]*ls[None,:])*pre[:,None]))[perm,:].T.copy()
        coeff=v@q.modes.T
        amp=(v*v[:,mirror]).sum(axis=1)
        win=(abs(v)**2).sum(axis=1)
        ev=coeff[:,0]**2
        odd_y=-coeff[:,2]**2
        odd_x=coeff[:,1]**2
        rest=amp-ev-odd_x-odd_y
        assert np.max(abs(coeff[:,1]))<1.e-8
        un=win-(abs(coeff)**2).sum(axis=1)
        assert np.max(abs(rest)-un)<1e-9
        assert np.max(win)<1.+1.e-7
        for i,L in enumerate(ls):
            h=2*R*(1.-math.cos(L/R));ref=q.apply(2*(L+lead),0,0,q.start)[0]
            p=abs(q.modes[0]@ref)**2
            base=ev[i]+rest[i]+odd_x[i]
            cross=2*np.real(base*np.conj(odd_y[i]))
            assert abs(power(amp[i])-power(base)-power(odd_y[i])-cross)<1e-11
            ideal=db(power(amp[i])/p);dephase=db((power(base)+power(odd_y[i]))/p)
            row=dict(level=level,height_um=fixed.get(L,h),half_arc_um=L,anchor=L in fixed,reference_power=p,
                 fund_db=ideal,oddY_dephased_db=dephase,interference_db=ideal-dephase,
                 oddY_removed_db=db(power(base)/p),guided_middle_only_db=db(power(ev[i]+odd_y[i]+odd_x[i])/p),
                 fund_middle_only_db=db(power(ev[i])/p),oddY_contribution_to_P0=cross,
                 middle_window=win[i],middle_fund=abs(coeff[i,0])**2,middle_oddY=abs(coeff[i,2])**2,
                 middle_complement=un[i],complement_amp=abs(rest[i]),fund_abs=abs(ev[i]),odd_abs=abs(odd_y[i]),
                 phase_relative_deg=float(np.degrees(np.angle(odd_y[i]*np.conj(base)))) if abs(odd_y[i])>1e-12 else None)
            z=dict(fund=ev[i],oddX=odd_x[i],oddY=odd_y[i],complement=rest[i],actual=amp[i])
            for k,t in z.items():row.update({k+'_re':t.real,k+'_im':t.imag})
            rows.append(row)
            if L in fixed:
                name='V'+str(fixed[L]);seq=vertical(fixed[L])
                f=q.apply(*seq[0],start)[0]
                out=q.apply(*seq[1],f)[0];out=q.apply(lead,0.,0.,out)[0]
                check=q.modes[0]@out
                assert abs(check-amp[i])<1.e-8
                k=known[name];assert k['passed_reference'] and abs(k['fund_db']-ideal)<1.e-8
                checks.append(dict(level=level,id=name,abs_complex_error=abs(check-amp[i]),dB_error=ideal-k['fund_db'],
                     height_error_um=h-fixed[L],exit_odd_power=abs(q.modes[2]@out)**2,
                     passivity_gain=max(0.,win[i]-1.,np.vdot(out,out).real-win[i])))
    assert len(checks)==10 and len(rows)>600
    return rows,checks
def analyze(rows,checks):
    t={(r['level'],r['height_um']):r for r in rows if r['anchor']}
    v={int(r['height_um']):r for r in cread(ROOT/'03_real_geometry_simulations/vertical_laboratory.csv')}
    assert len(t)==30 and len(v)==10 and len(checks)==30
    comp=[];pair=[]
    for h in HEIGHTS:
        u=t['h28w',h];w=t['h32w',h];z=t['s28w',h]
        comp.append(dict(**u,lab_db=float(v[h]['fund_db']),lab_guided_db=float(v[h]['guided_db']),
            h28_minus_native_db=u['fund_db']-float(v[h]['fund_db']),h32_minus_h28_db=w['fund_db']-u['fund_db'],
            h32_interference_db=w['interference_db'],s28_db=z['fund_db'],s28_interference_db=z['interference_db']))
    for l in LEVELS:
        for h,k in zip(HEIGHTS[:-1],HEIGHTS[1:]):
            a,b=t[l,h],t[l,k]
            d=b['fund_db']-a['fund_db']
            smooth=b['oddY_dephased_db']-a['oddY_dephased_db']
            coherent=b['interference_db']-a['interference_db']
            assert abs(d-smooth-coherent)<1.e-12
            pair.append(dict(level=l,from_um=h,to_um=k,difference_db=d,oddY_dephased_diff_db=smooth,
                interference_change_db=coherent,lab_difference_db=float(v[k]['fund_db'])-float(v[h]['fund_db'])))
    for name,rec in [('arclength_scan',rows),('reconstruction',checks),('sensitivity',comp),('changes',pair)]:
        cwrite(D/(name+'.csv'),rec)
    print('reconstruction',max(r['abs_complex_error'] for r in checks))
    print('max h28 v lab',max(abs(r['h28_minus_native_db']) for r in comp))
    for r in pair:
        if r['from_um']==200:print(r)
if __name__=='__main__':
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    rows=[];checks=[]
    for level in LEVELS:
        print(utc(),level,flush=True)
        a,b=expansion(level);rows+=a;checks+=b;gc.collect()
    analyze(rows,checks)

