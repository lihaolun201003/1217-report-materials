"""Inspect numerical payloads separately from process return codes.
Windows post-solve crashes remain failures in the ledger even with valid payloads.
"""
from xt_native import *
from postbeam import read_field
from scipy.interpolate import RegularGridInterpolator
from itertools import product
import re

def recover():
    for n,m,vector in [(6,6,2),(8,1,2),(8,0,2),(5,5,0)]:
        raw=fullvector(0.,0.,.35,21.,1).decode()
        raw=raw.replace('fem_nev = 8',f'fem_nev = {n}').replace('fem_nev_output = 8',f'fem_nev_output = {m}').replace('vector = 2',f'vector = {vector}')
        name=f'recovery_{n}_{m}_{vector}'
        opts=dict(dx=0,dy=0,grid=.35,pad=21,cores=1,vector=vector,nev=n,output=m)
        d,r=execute_aux(name,raw.encode(),opts,exe=FEM,expected=['out.nef'],label='fem_control')
        print('rc',r['rc'],'nef',np.loadtxt(d/'out.nef',ndmin=2)[:2,1].tolist() if (d/'out.nef').exists() else None,flush=True)
        if r['success'] and m==n and vector==2:break

def check(d):
    meta=jread(d/'execution.json')
    plan=jread(d.parent/'plan.json'); cfg=plan['settings']
    assert sha(d/'design.ind')==plan['design_sha256']==meta['design_sha256']
    log=(d/'log.txt').read_text(errors='replace')
    value=np.loadtxt(d/'out.nef',ndmin=2)
    assert np.all(np.isfinite(value)) and value.shape==(cfg.get('nev',8),3) and 1.50<value[0,1]<1.5065
    assert np.max(abs(value[:,2]))<1e-9
    assert re.search(r'fem sim\s*=\s*[\d.]+ sec',log) and not meta['errors']
    dx=cfg['dx'];dy=cfg['dy']
    cores=cfg['cores']
    fields=[]; nmode=cfg.get('output',8)
    for i in range(nmode):
        comp=[]
        for pol in ('ex','ey') if cfg.get('vector',2)==2 else ('',):
            f=d/(('out_'+pol if pol else 'out')+f'.m{i:02d}')
            if not f.exists() and not pol:f=d/('out_ex'+f'.m{i:02d}')
            x,y,w,z=read_field(f)
            vv=float(f.open().readlines()[2].split()[5])
            assert abs(vv-value[i,1])<1.e-8
            assert np.max(abs(w))>0 or pol=='ey'
            assert np.isfinite(w).all()
            comp.append(w)
        u=np.asarray(comp);norm=np.vdot(u,u).real
        if len(comp)==2:fields.append([float(np.vdot(u[0],u[0]).real/norm),float((u*u[:,::-1,::-1]).sum()/norm)])
    assert all(sha(d/f)==h for f,h in meta['outputs'].items() if f.endswith('.nef') or '.m0' in f)
    # A split alone is not sufficient: near degeneracy allows rotations of both
    # position / polarization bases in the computed eigenspace.
    gap=(np.mean(value[:2,1])-np.mean(value[2:4,1])) if cores==2 else None
    floor=1.2e-7
    return dict(case=plan['name'],**cfg,exit_code=meta['rc'],marker_complete=True,
        expected_modes=cfg.get('nev',8),reported_modes=len(value),verified_fields=nmode,
        vector_ex_fraction_x_y_parity=fields,neff=value[:,1],split=gap,
        resolution_proxy=floor if cores==2 else None,
        status='failed_exit_payload_only' if meta['rc'] else 'completed',
        interpretation='near_floor_no_kappa' if gap is not None and abs(gap)<3*floor else 'modal_diagnostic_only',
        input_sha256=plan['design_sha256'],neff_sha256=sha(d/'out.nef'),local_dir=d.relative_to(S).as_posix())

def reduce():
    rows=[]
    for root in [S/'xt_native',S/'fem_control']:
        for name in sorted(root.glob('*/*/attempt-*/execution.json')):
            if jread(name)['exe'].lower()!='femsim.exe':continue
            try:r=check(name.parent)
            except Exception as e:
                r=dict(case=name.parents[2].name,exit_code=jread(name)['rc'],status='failed_readback',issue=repr(e),local_dir=name.parent.relative_to(S).as_posix())
                print('CHECK FAILED',r)
            rows.append(r)
    cwrite(X/'fem_controls.csv',rows)
    print('FemSIM probes',len(rows),[(r['case'],r.get('grid'),r.get('split'),r['status']) for r in rows])
if __name__=='__main__':
    if '--recover' in sys.argv:recover()
    reduce()

