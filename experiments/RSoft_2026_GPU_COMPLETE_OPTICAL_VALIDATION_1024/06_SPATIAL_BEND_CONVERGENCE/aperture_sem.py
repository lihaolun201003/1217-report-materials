"""Disentangle the active window from the scalar spectral absorber.

Quarter-point or second-grid output is not interpolated onto any native field.
Instead the GLL field polynomial is evaluated independently at native stations
and integrated on every clipped element with Gauss and GLL quadratures.
"""
from suffix_sem import A,B,D,P,R,S,V,sha,queue,table,load,read,save
from datetime import datetime,timezone
from pathlib import Path
import sys,os,math
F=A/'apertures'
def prepare():
    from prepare_kbar import frozen
    from verify_migration import readmon
    plan=load(A/'plan.json')
    F.mkdir(exist_ok=True)
    checks=[];jobs=[]
    for row in read(A/'historical.csv'):
        if row['scope']!='window':continue
        key=row['history'];state=plan['inputs'][key];path=R/state['source']
        d=path if path.is_dir() else path.parent
        with (d/'out.fld').open('rt',encoding='ascii') as f:
            head=[f.readline().split() for _ in range(4)]
        n,x0,x1,z=head[2][:4];pad=float(x1)
        assert float(x0)==-pad and int(head[3][0])==int(n) and float(head[3][2])==pad
        assert row['source']==sha(d/'out.mon') and abs(float(z)-state['z_cut']-float(row['length_um']))<.05
        checks.append(dict(key=key,dim=int(n),pad=pad,dx=2*pad/(int(n)-1),path=str(d),
          shape_sha=sha(d/'out.fld'),mon_sha=sha(d/'out.mon'),station_um=float(z)))
    assert len(checks)==7
    names={'M':[24.,.25],'U':[26.,.2]}
    if not (F/'plan.json').exists():
        frozen(F/'plan.json',dict(inputs=checks,previous=sha(A/'plan.json'),resolutions=names,
            at=datetime.now(timezone.utc).isoformat(),generator=sha(Path(__file__)),
            observation='The original 40 um square half-width includes 16 um of scalar absorption per edge; active native half-width 24 or 26 um.',
            hypothesis='Removing the external region from the independent model should increase the apparent transfer loss and reduce the three largest negative window discrepancies.',
            previous_errors_sha=sha(A/'historical_errors.csv'),method='root',
            first_measure='same native lattice, endpoint trapezoid, output divided by input, raw native monitor unchanged',
            sensitivities=['full absorber','GLL and Gaussian element quadrature','uniform equal rectangles','native output shape against retained mode'],
            comparison_db=.005,independent_integration_db=.0005))
    z=load(F/'plan.json');assert z['previous']==sha(A/'plan.json') and z['inputs']==checks
    for i,n in enumerate([24,28,32]):
        d=F/str(n);d.mkdir(exist_ok=True)
        version=load(A/str(n)/'task.json');assert version['state']=='COMPLETED'
        frozen(d/'input.json',dict(n=n,settings=sha(F/'plan.json'),job=sha(Path(__file__)),
             previous_inputs=sha(D/str(n)/'input.json'),receipt=version['outputs']['predictions.csv'],
             alignment=version['outputs']['overlaps.csv']))
        jobs.append(dict(id='bfit_aperture_sem_'+str(n),lane='num',threads=1,ram={24:310,28:390,32:520}[n],
                cmd=['python','-B','../../../../06_SPATIAL_BEND_CONVERGENCE/aperture_sem.py','run'],
                group='tailsem',limit=1,priority=11.511+.001*i,timeout=2000,cwd=d.relative_to(R).as_posix(),
                deps=['bfit_aperture_sem_24'] if i else [],
                expects=['results.csv','fields.npz','diagnostics.json']))
    queue(B/'77_aperture_sem.queue.jsonl',jobs)

def run():
    folder=Path.cwd();assert folder.parent==F
    a=load(folder/'input.json');n=a['n']
    assert sha(Path(__file__))==a['job'] and sha(F/'plan.json')==a['settings']
    z=load(F/'plan.json');plan=load(A/'plan.json')
    assert sha(A/'plan.json')==z['previous'] and sha(V/'scripts/sem.py')==plan['sem_sha'] and sha(V/'scripts/sem_forward.py')==plan['root_sha']
    assert sha(D/str(n)/'input.json')==a['previous_inputs']
    assert sha(A/str(n)/'predictions.csv')==a['receipt'] and sha(A/str(n)/'overlaps.csv')==a['alignment']
    truth={(v['history'],v['target']):v for v in read(A/str(n)/'predictions.csv') if v['scope']=='window' and v['method']=='root'}
    phase=[complex(float(q['real']),float(q['imag'])) for q in read(A/str(n)/'overlaps.csv') if q['sem_mode']==q['native_mode']]
    sys.path.insert(0,str(V/'scripts'))
    import sem
    sem.CACHE=folder/'private_cache'
    from sem_check import CONFIGS
    from sem_forward import root
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from functools import lru_cache
    gauge=np.asarray(phase)/np.abs(phase)
    c=CONFIGS[f's{n}w'];assert c.half==40 and c.cap==16.
    class Forward(sem.Solver):
        def get(self,k):
            w,X,Y=super().get(k)
            return root(w,self.B),X,Y
    model=Forward(c,cache=False)
    basis=model.modes.T
    raw=np.zeros((len(model.x)+2,n));raw[1:-1]=model.U/np.sqrt(model.weights[:,None])
    # One-dimensional nodal interpolation per element. Shared endpoints
    # carry contributions from the two adjoining quadrature rules.
    degrees=c.deg+c.deg[-2::-1];bounds=[-40.,-24.,-3.5,3.5,24.,40.]
    elements=[];start=0
    for p,(x0,x1) in zip(degrees,zip(bounds,bounds[1:])):
        t,w,_=sem.rule(p)
        idx=np.arange(start,start+p+1)
        nodes=x0+(x1-x0)*(t+1)/2
        assert np.max(abs(nodes-np.r_[-40.,model.x,40.][idx]))<1.e-11
        dif=t[:,None]-t[None,:];np.fill_diagonal(dif,1)
        factors=1/np.prod(dif,axis=1)
        elements.append((p,t,w,x0,x1,factors,raw[idx]))
        start+=p
    def interp(el,x):
        p,t,w,x0,x1,factors,vals=el
        u=(x-x0)*2/(x1-x0)-1
        delta=u[:,None]-t[None,:];exact=abs(delta)<2.e-13
        table=factors[None,:]/np.where(exact,1.,delta)
        table=np.where(exact.any(axis=1)[:,None],exact,table);table/=table.sum(axis=1,keepdims=True)
        assert np.max(abs(table@(t**p)-u**p))<1.e-10
        return table@vals
    @lru_cache(maxsize=18)
    def integral(half,method):
        blocks=[]
        for e in elements:
            p,t,w,x0,x1=e[:5];lo=max(x0,-half);hi=min(x1,half)
            if hi<=lo:continue
            if method=='gauss':t,w=leggauss(p+2)
            grid=lo+(hi-lo)*(t+1)/2
            blocks.append(interp(e,grid)*np.sqrt(w*(hi-lo)/2)[:,None])
        target=np.concatenate(blocks,axis=0)
        return target
    @lru_cache(maxsize=3)
    def lattice(pad,dx):
        points=np.linspace(-pad,pad,round(2.*pad/dx)+1)
        total=np.zeros((len(points),n));count=np.zeros(len(points))
        for elem in elements:
            lo,hi=elem[3:5];mask=(points>=lo-1.e-10)&(points<=hi+1.e-10)
            if not np.any(mask):continue
            total[mask]+=interp(elem,points[mask]);count[mask]+=1
        assert min(count)>0
        return total/count[:,None]
    def power(v,T):
        field=T@v.reshape(n,n)@T.T
        return float(np.linalg.norm(field)**2)
    def uniform(f,dx):
        arr=abs(f)**2*dx**2
        a=float(arr.sum());arr[[0,-1],:]*=.5;arr[:,[0,-1]]*=.5
        return a,float(arr.sum())
    def db(u,v):return float(-10*np.log10(u/v))
    identity=integral(40.,'gll')
    gram_error=float(np.max(abs(identity.T@identity-np.eye(n))))
    assert gram_error<1.e-9
    detail=[];out={};power_error=0.
    for task in plan['targets']:
        key=task['input'];target=task['target'];prev=truth[key,target]
        q=plan['inputs'][key];seq=[g[:] for g in plan['ends'][target]['suffix']];seq[0][0]=q['lead']
        seq[-1][0]+=float(task['length'])-sum(v[0] for v in seq)
        amp=np.sqrt(np.array([q[k] for k in ('fund','oddX','oddY')])/q['guided'])
        amp=amp*np.exp(1j*np.deg2rad([0.,q['relX'],q['relY']]))*gauge
        v0=basis@amp;v1=v0
        for step in seq:v1=model.apply(*step,v1)[0]
        norm0=float(np.linalg.norm(v0)**2);norm1=float(np.linalg.norm(v1)**2)
        err=max(abs(power(v1,identity)-norm1),abs(norm1-float(prev['out'])),abs(norm0-1.))
        power_error=max(power_error,err)
        assert err<1.e-9
        fp=(key+'_'+target)
        out[fp+'_in']=v0;out[fp+'_out']=v1
        for tier,(pad,dx) in z['resolutions'].items():
            matrix=lattice(pad,dx);out['sample_'+tier]=matrix
            first=matrix@v0.reshape(n,n)@matrix.T
            last=matrix@v1.reshape(n,n)@matrix.T
            rect0,trap0=uniform(first,dx);rect1,trap1=uniform(last,dx)
            g0=power(v0,integral(pad,'gll'));g1=power(v1,integral(pad,'gll'))
            h0=power(v0,integral(pad,'gauss'));h1=power(v1,integral(pad,'gauss'))
            full=db(norm1,norm0);trap=db(trap1,trap0);gauss=db(h1,h0);gll=db(g1,g0);rect=db(rect1,rect0)
            detail.append(dict(history=key,target=target,n_basis=n,dim=tier,half_width=pad,spacing=dx,
                 sample_count=len(matrix),shape_key=fp,matched_length_um=task['length'],profile_sha=prev['source_sha'],
                 full_in=norm0,full_out=norm1,gll_in=g0,gll_out=g1,gauss_in=h0,gauss_out=h1,trap_in=trap0,trap_out=trap1,
                 rect_in=rect0,rect_out=rect1,exterior_in=norm0-g0,exterior_out=norm1-g1,
                 full_db=full,trap_db=trap,rect_db=rect,gauss_db=gauss,gll_db=gll,
                 crop_shift_db=trap-full,trap_minus_gauss_db=trap-gauss,rect_minus_trap_db=rect-trap,gll_minus_gauss_db=gll-gauss,
                 integration_spread_db=max(trap,gll,gauss,rect)-min(trap,gll,gauss,rect)))
    assert len(detail)==30
    out['basis']=basis;out['gauge']=gauge
    np.savez_compressed(folder/'fields.npz',**out)
    table(folder/'results.csv',detail)
    save(folder/'diagnostics.json',dict(finished=datetime.now(timezone.utc).isoformat(),n_basis=n,
         profile=sha(F/'plan.json'),cases=len(detail),max_full_power_error=power_error,gram_error=gram_error,
         max_aperture_range_db=max(r['integration_spread_db'] for r in detail),archive=sha(folder/'fields.npz'),
         code=sha(Path(__file__)),max_spectral_residual=float(max(v['eval_residual'] for v in model.events))))
if __name__=='__main__':
    if sys.argv[1:]==['queue']:prepare()
    elif sys.argv[1:]==['run']:run()
    else:raise SystemExit('queue|run')
