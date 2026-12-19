"""Independent 1.0 and 0.4 um spatial discretizations for the three highlighted layouts."""
from board_base import *
from collections import defaultdict
import numpy as np
TAGS=('Z1778','O2','Z2177')
def mixed(d):
    with np.load(d/'stress.npz')as z:
        p=.99*z['fund_upper']+.01*z['odd_upper'];q=.99*z['fund_lower']+.01*z['odd_lower']
        mask=z['stress_mask'];assert np.array_equal(np.isfinite(p),mask)and np.array_equal(np.isfinite(q),mask)
    return q,p,mask
def stats(x):
    r=np.nansum(x,axis=0);q=x[np.isfinite(x)]
    ij=np.unravel_index(np.nanargmax(x),x.shape)
    return dict(peak_source=ij[0]+1,peak_receiver=ij[1]+1,max_sum_receiver=np.argmax(r)+1,
         pair_peak_db=db(np.max(q)),pair_mean_db=db(np.mean(q)),rx_peak_db=db(np.max(r)),rx_mean_db=db(np.mean(r)),
         rx_median_db=db(np.median(r)),rx_p95_db=db(np.quantile(r,.95)),rx_p99_db=db(np.quantile(r,.99)),number_ge_minus70=int((r>=1e-7).sum()))
def main():
    files=[Path(__file__),HERE/'board_base.py',HERE/'sem_pressure.py'];bands=[];comparison=[];differences=[];routes=[];keys={}
    for tag in TAGS:
        bases=[JOB/('sem_press_'+tag),JOB/('sem_fin_'+tag)]
        results=[]
        for path,step in zip(bases,[1.,.4]):
            files.extend([path/'stress.npz',path/'summary.csv',path/'checks.json'])
            assert jread(path/'checks.json')['panel_um']==step
            q,p,m=mixed(path)
            results.append((q,p,m))
            for label,v in [('lower',q),('upper',p)]:
                item=dict(board=tag,step_um=step,side=label,**stats(v))
                bands.append(item);keys[tag,step,label]=item
        (q0,p0,m0),(q1,p1,m1)=results
        assert np.array_equal(m0,m1)
        error=10.*np.log10(p1[m1]/p0[m0])
        disjoint=np.maximum(q0[m0],q1[m0])>np.minimum(p0[m0],p1[m0])*(1.+1e-11)
        r0=np.nansum(p0,axis=0);r1=np.nansum(p1,axis=0);rq0=np.nansum(q0,axis=0);rq1=np.nansum(q1,axis=0)
        delta=10.*np.log10(r1/r0)
        comparison.append(dict(board=tag,valid_pairs=int(m1.sum()),disjoint_pairs=int(disjoint.sum()),disjoint_receivers=int(np.sum(np.maximum(rq0,rq1)>np.minimum(r0,r1)*(1.+1.e-11))),
            pair_p99_abs_change_db=np.quantile(abs(error),.99),pair_max_abs_change_db=max(abs(error)),rx_max_abs_change_db=max(abs(delta)),
            peak_upper_change_db=db(r1.max()/r0.max()),peak_width_1um_db=db(r0.max()/rq0.max()),peak_width_04um_db=db(r1.max()/rq1.max()),
            receiver_screen_1dB_changes=int(np.sum(abs(delta)>1)),physical_valid=False))
        for j in range(1024):routes.append(dict(board=tag,receiver=j+1,one_low_db=db(rq0[j]),one_high_db=db(r0[j]),
             refined_low_db=db(rq1[j]),refined_high_db=db(r1[j]),change_db=delta[j]))
    for a,b in (('Z1778','O2'),('Z1778','Z2177'),('Z2177','O2')):
        for k in ('pair_peak_db','pair_mean_db','rx_peak_db','rx_mean_db','rx_p95_db','rx_p99_db'):
            r=dict(a=a,b=b,metric=k)
            for h,name in [(1.,'one'),(.4,'refined')]:
                x=keys[a,h,'lower'][k];X=keys[a,h,'upper'][k];y=keys[b,h,'lower'][k];Y=keys[b,h,'upper'][k]
                r[name+'_delta_db']=Y-X;r[name+'_min_db']=y-X;r[name+'_max_db']=Y-x
                r[name+'_sign']=1 if y>X else -1 if Y<x else 0
            r['physical_valid']=False;differences.append(r)
    cwrite('intervals.csv',bands);cwrite('pairs.csv',comparison);cwrite('differences.csv',differences);cwrite('receivers.csv',routes)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(layouts=3,receiver_comparisons=len(routes),pair_comparisons=sum(t['valid_pairs']for t in comparison),
       disjoint_pairs=sum(t['disjoint_pairs']for t in comparison),disjoint_receivers=sum(t['disjoint_receivers']for t in comparison),
       scope='fixed 1% odd pressure. Geometry integration only. This excludes physical model, kernel, true phase and launch uncertainties.',
       physical_rank=False))
    jwrite('catalog_items.json',[dict(section='stress',kind='radial_refinement_'+n.split('.')[0],board='Z1778,O2,Z2177',
            name=n,units='dB, um, count',scope='1.0 versus 0.4 um quadrature',tier='sem_radial_stress',
            notes='Quadrature uncertainty only. No measured background.',status='PARTIALLY_VALIDATED')
            for n in ('intervals.csv','pairs.csv','differences.csv','receivers.csv')])
if __name__=='__main__':main()
