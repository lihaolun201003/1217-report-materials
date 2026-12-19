"""Re-read the 2 and 5 degree straight calibration controls and fit terminal complex fields."""
from audit_common import *
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.interpolate import RectBivariateSpline
R=D.parent;B=P/'B_planar_single_arc'
BE=jread(PHASES[1]/'01_mode_analysis/weak_guidance_basis.json')['neff']
def field(p):
    with p.open(encoding='ascii')as f:
        next(f);next(f)
        n,a,b,z,kind,*_=next(f).split();m,c,d,*_=next(f).split()
        x=np.linspace(float(a),float(b),int(n));y=np.linspace(float(c),float(d),int(m))
        raw=np.loadtxt(f).reshape(len(x),len(y),-1).transpose(1,0,2)
    v=raw[...,0]
    if kind=='OUTPUT_AMP_PHASE_3D':v=v*np.exp(1j*np.deg2rad(raw[...,1]))
    else:assert kind=='OUTPUT_REAL_3D'
    assert np.isfinite(v).all()
    return x,y,float(z),v
def fit(folder,angle):
    # These calibration guides are uniform tilted lines through (x,z)=(0,0).
    # Use the actual field station, which can precede the requested endpoint.
    x,y,z,E=field(folder/'out.fld')
    t=math.radians(angle);xc=x-z*math.tan(t);dx=x[1]-x[0]
    near=np.flatnonzero(abs(xc[:-1])<2.);band=np.flatnonzero(abs(y)<2.)
    grad=float(np.angle(np.vdot(E[np.ix_(band,near)],E[np.ix_(band,near+1)]))/dx)
    expected=BE[0]*(2*math.pi/1.31)*math.sin(t)
    U=xc*math.cos(t);powers={}
    window=np.vdot(E.ravel(),E.ravel()).real
    for sign in (1,-1):
        vectors=[]
        for m,neff in enumerate(BE):
            bx,by,_,basis=field(folder/f'basis{m}.dat')
            profile=RectBivariateSpline(by,bx,basis,kx=3,ky=3)(y,U)
            profile*=((abs(y[:,None])<=by[-1])&(abs(U[None,:])<=bx[-1]))
            E0=profile*np.exp(1j*sign*neff*(2*np.pi/1.31)*math.sin(t)*xc)
            vectors.append(E0.ravel()/np.linalg.norm(E0))
        mat=np.column_stack(vectors)
        gh=mat.conj().T
        p=gh@E.ravel()
        gram=gh@mat
        coeff=np.linalg.solve(gram,p)
        captured=float(np.real(np.vdot(coeff,p))/window)
        powers[sign]=dict(fund=float(abs(p[0])**2/window),guided=captured,defect=float(np.linalg.norm(gram-np.eye(3),2)))
    best=max(powers,key=lambda s:powers[s]['guided'])
    return dict(field_z_um=z,field_axis_position_um=float(z*math.tan(t)),measured_phase_gradient_rad_um=grad,
           nominal_gradient_mag_rad_um=expected,phase_gradient_sign=1 if grad>0 else -1,best_fit_carrier_sign=best,
           fit_fund=powers[best]['fund'],fit_guided=powers[best]['guided'],fit_gram_defect=powers[best]['defect'],
           fit_plus_guided=powers[1]['guided'],fit_minus_guided=powers[-1]['guided'])
def observe(folder,meta,archive=False):
    if not archive:
        j=jread(folder/'task.json')
        assert j['state']=='COMPLETED' and j['rc']==0 and j['id']==meta['id']
        assert sha(folder/'design.ind')==j['inputs']['design.ind']==meta['design_sha256']
        for f,h in json.loads(meta['auxiliary']).items():assert j['inputs'][f]==h==sha(folder/f)
        for f in ('out.fld','out.mon','log.txt'):assert j['outputs'][f]==sha(folder/f)
    with (folder/'out.mon').open(encoding='ascii')as f:
        head=[next(f).split(':',1)[1].split()for _ in range(5)];a=np.loadtxt(f)
    assert head[2]==['FILE_POWER','TOTAL_POWER','FILE_PHASE','FILE_POWER','FILE_POWER','FILE_PHASE','FILE_PHASE']
    assert np.all(np.diff(a[:,0])>0)and a.shape[1]==8 and np.isfinite(a).all()
    inp=a[0,1]/a[0,2];end=a[-1,1]/a[-1,2]
    loss=-10*np.log10(a[:,1]/a[0,1]);stable=a[:,0]>a[-1,0]-25
    fitres=fit(folder,int(meta['angle_deg']))
    if archive:
        assert abs(inp-float(meta['input_fraction']))<1.e-10
        assert abs(loss[-1]-float(meta['intraguide_legacy_db']))<1.e-10
    return dict(id=meta.get('id',folder.name),angle_deg=int(meta['angle_deg']),option=meta['declared'],version='2020.03'if archive else'2026',
        variant='legacy_local'if archive else meta['variant'],domain_z_um=float(meta['nominal_z_um'])if not archive else None,
        grid_um=.5 if archive else float(meta['grid_um']),dz_um=float(meta['step_um'])if not archive else None,
        input_fraction=float(inp),output_fraction=float(end),terminal_z_um=float(a[-1,0]),input_window=float(a[0,2]),end_window=float(a[-1,2]),
        input_odd_x=float(a[0,4]),input_odd_y=float(a[0,5]),end_guided_fraction=float(a[-1,[1,4,5]].sum()/a[-1,2]),
        measured_through_change_db=float(loss[-1]),last25um_span_db=float(np.ptp(loss[stable])),historical_098_gate=bool(inp>=.98),
        normalized_fund_minus_fit=float(end-fitres['fit_fund']),end_field_vs_monitor_z_um=float(fitres['field_z_um']-a[-1,0]),
        pilot_status='PARTIALLY_VALIDATED'if inp>=.98 and abs(loss[-1])<=.005 else 'UNCONVERGED'if inp>=.98 else 'UNRESOLVED',
        monitor_sha256=sha(folder/'out.mon'),field_sha256=sha(folder/'out.fld'),
        projection_scope='Scalar amplitude fit on the reported terminal section. A failed launch is excluded from inference.',**fitres)
def reduce():
    data=[]
    for row in rows(D/'source/B_historical_oblique.csv'):
        data.append(observe(Path(row['legacy_path']),row,True))
    live=[];problems=[]
    for r in rows(D/'source/B_oblique_manifest.csv'):
        folder=R/r['cwd'];f=folder/'task.json'
        if not f.exists()or jread(f).get('state')!='COMPLETED':continue
        try:live.append(observe(folder,r))
        except Exception as e:problems.append(dict(id=r['id'],reason=repr(e)))
    data+=live
    keyed={(v['angle_deg'],v['option'],v['variant']):v for v in data}
    checks=[]
    for t in live:
        old=keyed[t['angle_deg'],t['option'],'legacy_local']
        local=keyed.get((t['angle_deg'],t['option'],'local'))
        global0=keyed.get((t['angle_deg'],t['option'],'global'))
        def diff(ref,k):return t[k]-ref[k] if ref else None
        checks.append(dict(id=t['id'],angle_deg=t['angle_deg'],option=t['option'],variant=t['variant'],passed_098=t['historical_098_gate'],
          delta_input_vs_2020_local=diff(old,'input_fraction'),delta_change_vs_2020_local_db=diff(old,'measured_through_change_db'),
          delta_input_vs_2026_local=diff(local,'input_fraction'),delta_change_vs_2026_local_db=diff(local,'measured_through_change_db'),
          delta_input_vs_2026_global=diff(global0,'input_fraction'),delta_change_vs_2026_global_db=diff(global0,'measured_through_change_db')))
    cwrite('source/B_oblique_readouts.csv',data)
    if checks:cwrite('source/B_oblique_comparisons.csv',checks)
    if live:
        cwrite('oblique.science.csv',[dict(id=v['id'],status=v['pilot_status'],evidence='00_HISTORICAL_AUDIT/source/B_oblique_readouts.csv',
                   reason='Uniform tilted straight input and terminal field fit. Passing the 0.98 entrance check alone does not establish propagation accuracy.')for v in live])
    result=dict(utc=utc(),expected_2026=22,verified_2026=len(live),legacy_rechecked=6,launch_098_gate_by_variant=Counter(t['variant']for t in data if t['historical_098_gate']),
         new_scientific_states=Counter(t['pilot_status']for t in live),read_errors=problems,entry_scope='Legacy P5 B. 0.98 is the original input fraction threshold. Joint refinement changes transverse and longitudinal steps together. No transfer coefficient interpreted as absolute power.')
    jwrite('B_OBLIQUE.json',result)
    if Path.cwd().resolve()==(D/'B_oblique/read').resolve():
        assert len(live)==22 and not problems,problems
        jwrite('B_oblique/read/reduction.json',result)
    print(result)
if __name__=='__main__':reduce()
