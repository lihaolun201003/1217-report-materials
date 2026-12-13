"""Double precision FemSIM payload diagnostics. Not accepted process successes.

Use both transverse components and all four or eight vector supermodes in a
manifold. A half-domain energy concentration operator constructs local bases.
This avoids labelling a polarization separation as a directional beat.
"""
from fem_validation import *
from numpy.linalg import eigh,norm,svd
from functools import lru_cache
U=X/'modal'/'femsim'
K=2*np.pi/1.31
L=6750.
def db_power(q):
    return 10.*np.log10(q) if q>0 else None
@lru_cache(maxsize=14)
def load(d,i):
    p=[]
    for tag in ('ex','ey'):
        x,y,f,z=read_field(d/f'out_{tag}.m{i:02d}')
        assert np.isrealobj(f) and np.isfinite(f).all()
        p.append(f)
    f=np.stack(p)
    return x,y,f/norm(f)
def shell(d,ids,rx,ry,neff,cut):
    # Bisector of the two core centers is perpendicular to (rx,ry).
    x,y,_=load(d,0);s=rx*x[None,:]+ry*y[:,None]
    s=s/np.hypot(rx,ry)-cut
    weight=(s<-1e-8).astype(float)+.5*(abs(s)<=1e-8)
    W=np.stack([load(d,i)[2] for i in ids])
    m=len(ids);k=m//2
    A=W.reshape(m,-1)
    G=A@A.T
    inv=A@W[:,:,::-1,::-1].reshape(m,-1).T
    # A and B use transverse E^2 rather than the full axial flux bilinear form.
    # Retain Gram defect, left/right concentration and a basis-choice sensitivity.
    B=(W*weight).reshape(m,-1)@A.T
    g,V=eigh(G)
    assert g.min()>.75 and g.max()<1.25
    GI=(V*g**-.5)@V.T
    levels,Q=eigh(GI@B@GI)
    R=Q[:,:k];P=Q[:,k:]
    assert levels[k-1]<.04 and levels[k]>.96
    f=K*(neff[ids]-neff[ids].mean())
    D=np.exp(1j*L*f)
    T=R.T@(D[:,None]*P)
    T2=(R.T@G@GI)@(D[:,None]*(GI@P))
    # An orthogonal rephasing of modal outputs cancels in the singular values.
    sv=svd(T,compute_uv=False)
    Kij=R.T@(f[:,None]*P)
    gnorm=norm(G-np.eye(m),ord=2)
    step=1e-9  # last decimal in the .nef file, not the total numerical error
    # For eigenvalues rounded to the nearest digit, an operator norm estimate
    # for the amplitude change is bounded by the phase error K*L*step/2.
    eps=K*L*step/2
    Vout=dict(bisector_shift_um=cut,gram_defect=gnorm,half_spectrum=levels,
      half_leak=max(levels[k-1],1-levels[k]),parity_spectrum=eigh(GI@inv@GI)[0],
      kappa_block_svd_um_inv=svd(Kij,compute_uv=False),amplitudes=sv,
      worst_db=db_power(sv[0]**2) if sv[0]>eps else None,
      alt_basis_db=db_power(norm(T2,ord=2)**2) if sv[0]>eps else None,
      basis_amplitude_delta=norm(T2-T,ord=2),
      output_step=step,output_only_amplitude_floor=eps,output_only_db=db_power(eps**2),
      status='conditional_modal_estimate' if sv[0]>eps else 'below_output_resolution')
    mode_rows=[]
    if cut==0:
        for j,i in enumerate(ids):
            mode_rows.append(dict(index=int(i),neff=neff[i],Ex_norm_fraction=float((W[j,0]**2).sum()),
                transverse_inversion=inv[j,j],energy_site_minus=B[j,j]))
    return Vout,mode_rows
def process(final=False):
    scope=[];modes=[];rows=[];groups=[];seen=[]
    for label in ['fem_precision','fem_cli','fem_ok']:
        for f in sorted((S/label).glob('*/*/attempt-*/execution.json')):
            d=f.parent;r=check(d);key=r['case'];r['series']=label
            assert r['exit_code'] in (0,3221225477)
            seen.append(key)
            scope.append({k:v for k,v in r.items() if k not in ['split','resolution_proxy','interpretation']})
            if r['cores']==1 or (final and label!='fem_ok'):continue
            if final:assert not r['exit_code']
            for cls,ids in [('fund',np.arange(4)),('higher',np.arange(4,12))]:
                values=[]
                for cut in (0.,-2.,2.):
                    stats,ms=shell(d,ids,r['dx'],r['dy'],r['neff'],cut)
                    values.append(stats)
                    prefix=dict(case=key,group=cls,grid_um=r['grid'],pad_um=r['pad'],x_um=r['dx'],y_um=r['dy'],L_um=L)
                    rows.append(dict(**prefix,**stats))
                    modes.extend(dict(**prefix,**v) for v in ms)
                g=values[0];grad=[z['worst_db'] for z in values if z['worst_db'] is not None]
                groups.append(dict(**prefix,process_exit=r['exit_code'],qualification='payload_only' if r['exit_code'] else 'diagnostic',
                    neff_group_1_to_2_minus_3_to_4=(np.mean(r['neff'][:2])-np.mean(r['neff'][2:4])) if cls=='fund' else None,
                    kappa_block_largest_um_inv=g['kappa_block_svd_um_inv'][0] if g['worst_db'] is not None else None,
                    self_gram_defect=g['gram_defect'],max_basis_change_amp=g['basis_amplitude_delta'],
                    base_db=g['worst_db'],alt_basis_db=g['alt_basis_db'],cut_span_db=np.ptp(grad) if len(grad)==3 else None,
                    output_only_floor_db=g['output_only_db'],status=g['status']))
                print(key,cls,'sv',g['amplitudes'],'dB',g['worst_db'],'G',g['gram_defect'],'cut',groups[-1]['cut_span_db'],flush=True)
    if final:
        assert {'double','double_tight','cli_hide','cli_win','178_C','axial_C','178_M','axial_M','178_W','178_MW','positive_C'}<=set(seen)
        assert all(r['neff_sha256']==scope[[z['case'] for z in scope].index('double')]['neff_sha256'] for r in scope if r['cores']==1)
        assert sum(r['series']=='fem_ok' and r['exit_code']==0 for r in scope)==7
        assert len(groups)==14 and len(modes)==84
        assert all(v['status']=='below_output_resolution' for v in groups if v['group']=='fund' and v['case']!='positive_C')
    base=U if final else S/'partial'/'femsim'
    for tab,o in [('attempts',scope),('mode_parities',modes),('power',rows),('directions',groups)]:cwrite(base/(tab+'.csv'),o)
if __name__=='__main__':process('--final' in sys.argv)

