"""Test the unprojected launch component in homogeneous cladding, independent of native material propagation."""
from board_base import *
from native_projection import basis_files,BFILES,BASIS,read_field,read_monitor,surface
from flux_fields import Full,MODE,table,SEM
from paired_basis import aligned_indices
from scipy.signal import czt
from scipy.interpolate import RegularGridInterpolator
from numpy.polynomial import Chebyshev,Polynomial
from numpy.linalg import norm
import numpy as np
import time
B=2*np.pi*1.5/1.31
R=NEW/'05_REAL_3D_PROXIMITY/exposure_checks'
def job(s,t):
    name=f'free{s}_{t}'
    return (name,'residual_diffraction.py',[str(s),t],['checks.json','profiles.npz','endpoints.csv','diagnoses.csv','fields.npz',
         'stations.csv','sources.csv','catalog_items.json'],dict(lane='num',priority=18.32+.01*(t=='M'),group='board_free',ram=520,limit=1,
         deps=[f'board_ctrl{s}_{t}_setup',f'board_mix{s}_{t}_summary','board_flux_field_probe']))
def pwr(x):return float(np.vdot(x,x).real)
def step(x):
    v=np.diff(x);h=float(np.mean(v));assert max(abs(v-h))<1.e-9;return h
def linear_axis(a,x,p,z,axis):
    h=step(x);k=step(p)
    # Complex Fresnel chirp, cross term sampled directly at the receive coordinates.
    Y=czt(a,m=len(p),w=np.exp(-1j*B*h*k/z),a=np.exp(1j*B*h*p[0]/z),axis=axis)
    arg=np.exp(1j*B*(.5*p*p-p*x[0])/z)*h
    shape=[1]*a.ndim;shape[axis]=len(p)
    return Y*arg.reshape(shape)
def fresnel(a,x,y,u,v,z):
    b=a*np.exp((.5j*B/z)*(x[None,:]**2+y[:,None]**2))
    return B/(2j*np.pi*z)*linear_axis(linear_axis(b,x,u,z,-1),y,v,z,-2)
def correction(t,z):
    # Exact first Rayleigh-Sommerfeld kernel divided by its Fresnel leading term.
    w=np.sqrt(1.+t)
    return (w**-2+1j/(B*z)*w**-3)*np.exp(-.5j*B*z*t*t/(1.+w)**2)
def exact(a,x,y,u,v,z,n):
    # Expand the correction in powers of (dx^2 + dy^2). Separable moments evaluate the same finite source grid.
    h=step(x);assert z>=2000.
    fw=(u[:,None]-x[None,:])**2;gw=(v[:,None]-y[None,:])**2
    den=fw.max()+gw.max();arg=den/z**2
    ch=Chebyshev.interpolate(lambda p:correction(arg*p,z),n,domain=[0.,1.])
    poly=ch.convert(kind=Polynomial)
    check=np.linspace(0.,1.,1045);err=max(abs(poly(check)-correction(arg*check,z)))
    Kx=np.exp(.5j*B/z*fw);Ky=np.exp(.5j*B/z*gw)
    F=fw/den;G=gw/den
    # First contract x for every x moment. Then evaluate each weighted y moment.
    result=np.zeros((len(v),len(u)),complex)
    for r in range(n+1):
        W=np.zeros_like(Ky)
        for k in range(r,n+1):W+=poly.coef[k]*math.comb(k,r)*G**(k-r)
        result+=(Ky*W)@(a@(Kx*F**r).T)
    result*=B*h*h/(2j*np.pi*z)
    comparisons=[];direct=[]
    for i,j in ((0,len(u)//2),(len(v)//2,len(u)//2),(-1,-1)):
        rho=fw[j][None,:]+gw[i][:,None]
        D=np.sqrt(z*z+rho)
        # Independent direct spherical propagator at three actual detector nodes.
        K=(1./D-1j*B)*z/(2.*np.pi*D**2)*np.exp(1j*B*rho/(z+D))
        value=np.sum(K*a)*h*h
        comparisons.append(abs(result[i,j]-value));direct.append(abs(value))
    upper=float(max(comparisons)/max(max(direct),1.e-24))
    return result,err,upper
def detector(x,y,d,c,short):
    i=np.flatnonzero(abs(x-d[0])<=24.+1.e-9);j=np.flatnonzero(abs(y-d[1])<=24.+1.e-9)
    assert min(len(i),len(j))>100
    u=x[i];v=y[j];U,V=np.meshgrid(u-d[0],v-d[1])
    G=np.stack([f((V,U)).ravel()for f in short])
    G=G*np.exp(1j*B*(U*c[0]+V*c[1])).ravel()
    G=G/norm(G,axis=1)[:,None]*step(x)
    return u,v,G.conj(),i,j
def mode_bank(s,t,full,h,x,y):
    basis=JOB/f'basis{s}_{t}';setup=JOB/f'ctrl{s}_{t}_setup'
    with np.load(setup/'components.npz',allow_pickle=False)as z:fields={k:z[k]for k in z.files}
    assert np.array_equal(x,fields['x_um'])and np.array_equal(y,fields['y_um'])
    phi=fields['basis'].reshape(3,-1)
    gram=phi@phi.conj().T*h*h;assert norm(gram-np.eye(3))<1.e-7
    ef=[r for r in cread(basis/'eigen.csv')if float(r['halfwidth_um'])==91.]
    assert len(ef)==2 and ef[0]['symmetry']=='even'and ef[1]['symmetry']=='odd_y'
    b=np.array([float(ef[k]['beta_um_inv'])for k in [0,1,1]])
    X,Y=np.meshgrid(x,y);sph=full(X.ravel(),Y.ravel())[0]
    return [('FD',phi,b),('SEM',sph,full.d['beta'])],fields
def quadrature_test(x,y,z):
    U=x[::7];V=y[::7];w=4.;field=np.exp(-(x[None,:]**2+y[:,None]**2)/w**2)
    output=fresnel(field,x,y,U,V,z);wa=w*w+2j*z/B
    ideal=w*w/wa*np.exp(-(U[None,:]**2+V[:,None]**2)/wa)
    return norm(output-ideal)/norm(ideal)
def run(s,t):
    start=time.perf_counter();short=basis_files()
    lead=JOB/f'mix{s}_{t}_src';paired=JOB/f'mix{s}_{t}_summary';ctrl=JOB/f'ctrl{s}_{t}_setup';basis=JOB/f'basis{s}_{t}'
    meta=jread(lead/'meta.json');pair,=cread(paired/'summary.csv')
    old=R/f'bpm_test_{s}_{t}_blank';material=meta['real_geometry'];p=np.array(material['points'])
    L=p[-1,2];slope=(p[1,:2]-p[0,:2])/L;direction=slope/np.sqrt(1.+norm(slope)**2)
    x,y,w,_=read_field(lead/'out.fld');h=step(x)
    assert abs(h-step(y))<1.e-9 and meta['window_type']=='matched_window'
    assert sha(lead/'out.fld')==pair['incident_hash']
    sources=[Path(__file__),HERE/'board_base.py',HERE/'native_projection.py',HERE/'flux_fields.py',HERE/'paired_control.py',HERE/'angular_basis.py',
      MODE,SEM/'spectral.py',lead/'meta.json',lead/'out.fld',lead/'out.mon',lead/'task.json',
      ctrl/'components.npz',ctrl/'checks.json',ctrl/'task.json',paired/'summary.csv',paired/'traces.npz',paired/'task.json',
      basis/'eigen.csv',basis/'extended_basis.npz',basis/'task.json',old/'out.mon',old/'incident.dat',old/'task.json',*(BASIS/f for f in BFILES)]
    full=Full(table(MODE));banks,fd=mode_bank(s,t,full,h,x,y)
    assert np.max(abs(fd['raw']-w))<1.e-10
    with np.load(paired/'traces.npz',allow_pickle=False)as z:
        stations=z['z_um'];power=z['blank_received'].sum(axis=1);background=z['blank_receiver_phasor'];source_ref=z['blank_raw'][:,5]
    scale=float(jread(ctrl/'checks.json')['monitor_amplitude_scale'])/np.sqrt(float(pair['guided_power_at_source']))
    cases=[('mixed',w*scale,power,background,source_ref)]
    x0,y0,v0,_=read_field(old/'incident.dat')
    P=read_monitor(old/'out.mon',11)
    assert np.array_equal(P[:,0],stations)
    X,Y=np.meshgrid(x,y);V=RegularGridInterpolator((y0,x0),v0,bounds_error=False,fill_value=0.)((Y,X))
    V=V/np.sqrt(pwr(V)*h*h*P[0,4])
    cases.append(('extended_Y',V,P[:,8:11].sum(axis=1)/P[0,4],None,None))
    gerrs=[quadrature_test(x,y,z)for z in (500.,2500.,L)];assert max(gerrs)<1.e-8,gerrs
    edge=np.minimum.reduce([X-x.min(),x.max()-X,Y-y.min(),y.max()-Y])
    apod=.5-.5*np.cos(np.pi*np.minimum(1.,edge/8.))
    grid=np.arange(500.,L+.01,250.);assert grid[-1]==L
    measured=stations[np.searchsorted(stations,grid)]
    assert np.array_equal(measured,grid)
    q0=np.searchsorted(stations,grid)
    umin=np.max(abs(x[None,:]-x[:,None]));vmin=np.max(abs(y[None,:]-y[:,None]))
    assert max(umin,vmin)*B*h/min(grid)<np.pi
    arrays={'station_um':grid};traces=[];endpoints=[];summary=[];items=[]
    archive={'x_um':x,'y_um':y,'taper':apod}
    for kind,incident,raw,ref,ref0 in cases:
        for method,modes,beta in banks:
            key=f'{kind}_{method}';G=modes.conj()@modes.T*h*h
            coeff=np.linalg.solve(G,modes.conj()@incident.ravel()*h*h)
            main=coeff@modes;res=incident-main.reshape(incident.shape);residual=pwr(res)*h*h
            if kind=='mixed'and method=='FD':assert norm(res-scale*fd['residual'])/norm(res)<1.e-7
            assert abs(pwr(incident)*h*h-pwr(main)*h*h-residual)<1.e-8
            assert norm(modes.conj()@res.ravel())*h*h<1.e-8
            archive[key+'_residual']=res;archive[key+'_guided']=main.reshape(res.shape)
            archive[key+'_modal_coefficients']=coeff
            tests=np.stack([res,res*apod]);rec=[];close=[]
            for z,i in zip(grid,q0):
                d=p[0,:2]+slope*z;u,v,det,ii,jj=detector(x,y,d,direction,short)
                out=fresnel(tests,x,y,u,v,z)
                amp=out.reshape(2,-1)@det.T
                selected=modes.reshape(3,len(y),len(x))[:,jj][:,:,ii].reshape(3,-1)
                phi=coeff*np.exp(1j*(beta-B)*z)
                through=det@(phi@selected)
                total=through+amp[0]
                record=dict(board='Z1778',source=s,receiver=meta['receiver'],tier=t,input=kind,basis=method,
                    z_um=z,dx_um=d[0],dy_um=d[1],actual_blank_db=db(raw[i]),guided_tail_db=db(pwr(through)),
                    uniform_residual_db=db(pwr(amp[0])),edge_tapered_db=db(pwr(amp[1])),
                    model_sum_db=db(pwr(total)),model_minus_native_db=db(pwr(total)/raw[i]),
                    complement_minus_native_db=db(pwr(amp[0])/raw[i]),taper_change_db=db(pwr(amp[1])/pwr(amp[0])),
                    relative_mode_overlap=abs(np.vdot(ref[i],total))/(norm(ref[i])*norm(total))if ref is not None else None,
                    phase_span_low_db=db(max(0.,pwr(through)+pwr(amp[0])-2.*abs(np.vdot(through,amp[0])))),
                    phase_span_high_db=db(pwr(through)+pwr(amp[0])+2.*abs(np.vdot(through,amp[0]))),absolute_valid=False)
                rec.append(np.vstack((through,amp,total)))
                traces.append(record)
                if z in (2500.,L):
                    # Endpoint cross-check with full scalar diffraction, not used to tune the residual.
                    E,err,rel=exact(res,x,y,u,v,z,7)
                    q=det@E.ravel();trial=det@out[0].ravel()
                    check=dict(**record,correction_poly_max_absolute_error=err,three_points_relative_max_error=rel,
                      corrected_minus_fresnel_db=db(pwr(q)/pwr(trial)),field_change_relative=norm(E-out[0])/norm(E),
                      corrected_only_db=db(pwr(q)),corrected_sum_db=db(pwr(through+q)))
                    assert err<1.e-7 and rel<1.e-5,(err,rel,key,z)
                    close.append(check)
                    if z==L:
                        archive[key+'_terminal_fresnel']=out[0];archive[key+'_terminal_RS']=E
                        archive['terminal_x_um']=u;archive['terminal_y_um']=v
            final=close[-1];endpoints.append(dict(**final,raw_input=pwr(incident)*h*h,residual_input=residual,
                 residual_fraction=residual/(pwr(incident)*h*h),residual_edge_fraction=1.-pwr(res*apod)/pwr(res),
                 observed_peak_db=db(raw.max()),sampled_native_peak_db=db(raw[q0].max()),
                 max_analytic_control_db=max(abs(v['corrected_minus_fresnel_db'])for v in close)))
            print(key,round(time.perf_counter()-start,2),{k:final[k]for k in ['actual_blank_db','guided_tail_db','uniform_residual_db','model_sum_db','taper_change_db']},flush=True)
            summary.extend(close);arrays[key+'_components']=np.array(rec)
        arrays[kind+'_native_blank_power']=raw[q0]
        if ref is not None:arrays[kind+'_native_blank_phasor']=ref[q0]
    np.savez_compressed('profiles.npz',**arrays);np.savez_compressed('fields.npz',**archive)
    for name,rows in [('endpoints',endpoints),('stations',traces),('diagnoses',summary)]:cwrite(name+'.csv',rows)
    for name in ('endpoints.csv','stations.csv','diagnoses.csv','profiles.npz','fields.npz'):
        items.append(dict(board='Z1778',section='real_structure',kind=f'free{s}_{t}_'+name.split('.')[0],name=name,
          units='um, dB, fraction, complex amplitude',scope='uniform-cladding propagation of launch residual alongside isolated modal tail',
          tier='scalar_homogeneous_residual_diagnostic',status='UNRESOLVED',
          notes='No guiding or scattering of the residual. Orthogonal complement includes radiation, aperture and basis error. No receiver core in this control.'))
    cwrite('sources.csv',manifest(sources));jwrite('catalog_items.json',items)
    jwrite('checks.json',dict(source=s,receiver=meta['receiver'],tier=t,observations=len(traces),stations=len(grid),
        assumed_environment='homogeneous n=1.5, paraxial Fresnel propagation of complement, bound modes propagated separately',
        exact_control='first Rayleigh-Sommerfeld kernel on sampled input grid at 2500 um and exit via degree 7 correction. Three direct points each.',
        maximum_fresnel_gaussian_relative_error=max(gerrs),maximum_RS_point_relative_error=max(x['three_points_relative_max_error']for x in summary),
        maximum_RS_vs_fresnel_power_db=max(abs(x['corrected_minus_fresnel_db'])for x in summary),
        residual_basis=['native blank plane finite-difference modes ±91 um','SEM order 16, three modes and infinite-cladding extension'],
        components=['guided_tail','residual_fresnel','residual_taper_fresnel','coherent_sum'],relative_phase='models share original complex field; phase uncalibrated with actual solver along path',
        missing='scattering by source of the residual, edge returns and incident field outside window, vector polarization, receiver guide',
        conclusion='Magnitude diagnostics only. Not a fitted correction, subtraction or identified radiation fraction.',absolute_valid=False))
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2])
