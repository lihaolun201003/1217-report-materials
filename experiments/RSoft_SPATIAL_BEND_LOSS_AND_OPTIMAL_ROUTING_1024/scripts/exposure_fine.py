"""Increase angular and radial resolution on the same scalar Green kernel.
Use D4 permutations after enclosing measured non-equivariance of the *actual*
floating-point autocorrelation. Never substitute a mirrored route response.
"""
from exposure import OUT,Green,run_bins,k0
from common import *
from itertools import product
import psutil
def folded(e):
    a=e.auto
    err=[]
    for transpose,l,r in product((False,True),(-1,1),(-1,1)):
        b=a[:,::l,::r].copy()
        b[2]*=l*r
        if transpose:b=b[[0,3,2,1]].transpose(0,2,1)
        d=np.abs(a-b).sum(axis=(1,2))
        err.append(dict(transpose=transpose,reflection_y=l,reflection_x=r,
            even_l1=d[0],odd_matrix_l1=max(d[1],d[3])+d[2]))
    cwrite(OUT/'square_symmetry.csv',err)
    errors=[max(r[k] for r in err)+1.e-19 for k in ['even_l1','odd_matrix_l1']]
    print(utc(),'max departure from square symmetry',errors,flush=True)
    assert max(errors)<1.e-11
    return errors
def work():
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    p=OUT/'kernel.npz'
    e=Green.__new__(Green)
    with np.load(p,allow_pickle=False) as f:
        for k in f.files:setattr(e,k,f[k])
    e.h=.25;e.half=49.;e.residual=None
    err=folded(e)
    edges=np.unique(np.round(np.r_[np.arange(49.95,55,.025),np.arange(55.,70.,.05),
          np.arange(70.,100.,.1),np.arange(100.,111.,.25),np.arange(111.,141.)],6))
    table=run_bins(e,1440,edges,True,err)
    out=[];rng=np.random.default_rng(117424)
    for i,r in enumerate(table):
        for t in ('fund','odd'):
            # A continuous majorant of the shell-wise step function. The
            # next node is exactly the current shell's outer envelope.
            r[t+'_upper']=table[max(0,i-1)][t+'_per_um']
        q=r['lower_um']
        for d,h in zip([q]*5+list(rng.uniform(q,r['upper_um'] or q+5,3)),[0,45,90,130,225]+list(rng.uniform(-180.,180.,3))):
            v=e.evaluate(d*np.cos(np.deg2rad(h)),d*np.sin(np.deg2rad(h)))
            record=dict(separation_um=d,azimuth_deg=h,shell=i)
            for k,s in [('fund','k0_um_inv'),('odd','kmax_odd_um_inv')]:
                assert 0<v[s]<=r[k+'_shell_per_um']<=r[k+'_per_um']<=r[k+'_upper']
                record[k+'_per_um']=v[s];record[k+'_ratio']=v[s]/r[k+'_upper']
            out.append(record)
    cwrite(OUT/'fine_shells.csv',table);cwrite(OUT/'fine_checks.csv',out)
    print('checks',len(out),max(r['odd_ratio'] for r in out),'50 um',table[2])
if __name__=='__main__':work()

