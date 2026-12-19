"""Exact even/even symmetry reduction for a centered scalar straight input only.
A full 2n x 2n half-cell mesh even under each reflection has dimension n x n.
The DCT-II eigenvalue of discrete diffusion at k is -4 sin²(pi*k/(2n))/dx².
The half-step potential and the absorber are diagonal and reflection-even.
Each step, including the residual step at each original arc boundary, is preserved.
"""
import sys,os,math,json
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
from prepare_migration import P,R,V,sha
sys.path.insert(0,str(V/'scripts'))
from field import basis,Config,integrate
from scipy import fft
import numpy as np
def quarter(seq,cfg,field=False):
    assert cfg.law=='metric' and cfg.half==28 and cfg.dx==.35 and cfg.ds==.75
    x,n2,modes,kin,absorb,meta=basis(cfg)
    n=len(x)//2
    assert n==80 and modes.dtype==np.float64
    for a in (n2,modes[0],absorb):
        assert np.array_equal(a,a[::-1,:]) and np.array_equal(a,a[:,::-1])
    nu=-4*np.sin(math.pi*np.arange(n)/(2*n))**2/cfg.dx**2
    k=2*math.pi/cfg.wave;B=k*cfg.no
    assert np.max(abs(kin[:n,:n]-(nu[:,None]+nu[None,:])/(2*B)))<1e-13
    free0=np.exp(1j*kin[:n,:n]*cfg.ds)
    potential=1j*k*k*(n2[n:,n:]-cfg.no**2)/(2*B)-absorb[n:,n:]
    f=2*modes[0,n:,n:].astype(np.complex128)
    assert abs(np.vdot(f,f).real-1.)<1.e-10
    steps=0;ss=0.;axis=(0,1)
    for L in [cfg.lead,*[segment[0] for segment in seq],cfg.lead]:
        assert L>=0
        count=int(L/cfg.ds)
        for ds,N in [(cfg.ds,count),(L-count*cfg.ds,1)]:
            if ds<1.e-10 or N<=0:continue
            half=np.exp(potential*(ds/2));both=half**2
            free=free0 if ds==cfg.ds else np.exp(1j*kin[:n,:n]*ds)
            f*=half
            for m in range(N):
                f=fft.dctn(f,type=2,axes=axis,norm='ortho',overwrite_x=True,workers=1)
                f*=free
                f=fft.idctn(f,type=2,axes=axis,norm='ortho',overwrite_x=True,workers=1)
                f*=half if m==N-1 else both
            steps+=N;ss+=ds*N
    assert f.dtype==np.complex128 and np.isfinite(f).all()
    row=np.hstack((f[:,::-1],f))*.5
    full=np.vstack((row[::-1],row))
    a=modes.reshape(3,-1)@full.ravel();p=abs(a)**2;window=np.vdot(full,full).real
    assert 0<p[0]<=p.sum()+1e-10<=window+3e-10<=1.+3e-9
    assert max(p[1:])<1.e-20 and abs(np.vdot(f,f).real-window)<1e-10
    data=dict(length_um=ss,steps=steps,fund=float(p[0]),guided=float(sum(p)),odd_x=float(p[1]),odd_y=float(p[2]),
              window=float(window),amps=list(map(float,[*a.real,*a.imag])),**meta)
    return (data,full) if field else data
def paired(seq,cfg):
    sample,_=integrate(seq,cfg,False)
    ref=quarter(seq,cfg)
    assert abs(sample['length_um']-ref['length_um'])<1e-7 and sample['steps']==ref['steps']
    loss={key+'_db':-10*math.log10(sample[key]/ref[key]) for key in ['fund','guided','window']}
    return dict(sample=sample,reference=ref,**loss),None
