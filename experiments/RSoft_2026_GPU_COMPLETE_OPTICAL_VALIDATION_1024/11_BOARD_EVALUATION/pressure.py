"""Conditional whole-geometry exposure. No scattering, phase mismatch or port claim."""
from board_base import *
import numpy as np
import contact_integral as ci
import time
KERNEL=OLDXT/'modal/exposure/fine_shells.csv'
FRAC=(0.,.001,.01,.1,1.)

def decode(tag):
    folder=JOB/('geo_'+tag)
    with np.load(folder/'geometry.npz',allow_pickle=False) as g:
        near=g['near_100um'];blocked=(g['crossing_count']>0)|(g['gap_lo_um']<49.95)
        assert not blocked.diagonal().any()
    with np.load(folder/'contacts.npz',allow_pickle=False) as g:
        a=g['arc_mm'];ij=g['index'];d=g['lower_um'];length=g['length_um']
        route=a[:,0].astype(int)-1
        assert np.all(g['source_1based']==route[ij[:,0]]+1)
        assert np.all(g['receiver_1based']==route[ij[:,1]]+1)
    use=~blocked[route[ij[:,0]],route[ij[:,1]]]
    ij=ij[use];d=d[use]
    assert d.min()>=49.95
    P=a[:,3:6]*1000;Q=a[:,6:9]*1000;T=a[:,9:12];K=a[:,12:15];L=a[:,15]*1000
    R=1000./np.maximum(ci.norm(K),1e-21)
    N=K*(R*.001)[:,None]
    assert np.max(L/R)<np.pi/2 and R.min()>14999.999
    assert np.max(ci.norm(ci.positions(P,T,N,R,L)[0]-Q))<.0001
    assert np.max(abs(length-np.bincount(route,weights=L)))<.0001
    i,j=ij.T
    i,j=np.r_[i,j].astype('i8'),np.r_[j,i].astype('i8')
    codes=i*1024+route[j]
    order=np.argsort(codes,kind='stable')
    i,j,c,d=i[order],j[order],codes[order],np.r_[d,d][order]
    lo,hi=ci.spans(i,j,P,Q,L,R)
    return (P,Q,T,N,R,L,route,i,j,c,d,length,lo,hi),near,blocked
def metrics(tag,h,A,active,near,f):
    power=(1-f)*A[0]+f*A[1]
    assert np.array_equal(np.isfinite(power[1]),active)
    cols=np.nansum(power,axis=1)
    stress=np.nansum(np.sqrt(power[1]),axis=0)**2
    q=np.nanargmax(power[1]);i,j=np.unravel_index(q,active.shape)
    v=int(np.argmax(cols[1]));s=int(np.nanargmax(power[1,:,v]))
    subset=power[1][near&active];p=power[1][active]
    assert np.min(p)>0 and np.max(p)<1 and np.all(cols>0)
    assert np.all(stress>=cols[1]*(1-1e-13))
    return dict(board=tag,step_um=h,odd_fraction=f,scenario='nearest_scalar_stress_clamp100',
        covered_scenario=int(active.sum()),covered_near=int((active&near).sum()),
        missing_cross_pairs=1024*1023-int(active.sum()),source=int(i+1),receiver=int(j+1),
        pair_max_db=db(power[1,i,j]),pair_mean_db=db(np.mean(p)),pair_p95_db=db(np.quantile(p,.95)),pair_p99_db=db(np.quantile(p,.99)),
        near_pair_mean_db=db(np.mean(subset)),near_pair_p95_db=db(np.quantile(subset,.95)),near_pair_p99_db=db(np.quantile(subset,.99)),
        victim=int(v+1),victim_sources=int(active[:,v].sum()),main_source=s+1,main_share=float(power[1,s,v]/cols[1,v]),
        inbound_max_db=db(cols[1,v]),inbound_mean_db=db(np.mean(cols[1])),inbound_p50_db=db(np.median(cols[1])),
        inbound_p95_db=db(np.quantile(cols[1],.95)),inbound_p99_db=db(np.quantile(cols[1],.99)),
        aligned_magnitude_max_db=db(stress.max()),aligned_victim=int(np.argmax(stress)+1),
        inbound_ge_minus70=int((cols[1]>=1e-7).sum()),inbound_ge_minus60=int((cols[1]>=1e-6).sum()),
        inbound_max_numerical_width_db=db(cols[1].max()/cols[0].max()),
        inbound_widest_numerical_width_db=db((cols[1]/cols[0]).max()),
        pair_max_numerical_width_db=db(np.nanmax(power[1])/np.nanmax(power[0])),
        native_xt=False,strict_bound=False)
def run(tag,steps):
    source=JOB/('geo_'+tag)
    files=[HERE/'board_base.py',Path(__file__),source/'contacts.npz',source/'geometry.npz',source/'summary.json',KERNEL,Path(ci.__file__)]
    tab=cread(KERNEL)
    arg,near,blocked=decode(tag)
    active=~(blocked|np.eye(1024,dtype=bool))
    nr=[];issues=[];history=[];previous=None
    archive=OLDXT/('modal/exposure/'+tag+'_integrated.npz')
    if archive.is_file():
        files.append(archive)
        with np.load(archive,allow_pickle=False) as z:
            previous=np.stack([[z[m+'_'+k] for k in ('lower','upper')] for m in ('fund','odd')])
            assert np.array_equal(active,z['mask'])
            href=float(z['step_um'])
            assert href==.5
            for f in FRAC:history.append(metrics(tag,href,previous,active,near,f))
    for step in steps:
        A,w=ci.integrate(tag,arg,step,tab)
        A[:,:,~active]=np.nan
        assert np.nanmin(A)>0 and np.nanmax(A)<1
        if previous is not None:
            gap=np.maximum(A[:,0],previous[:,0])/np.minimum(A[:,1],previous[:,1])
            mis=int(np.sum(gap>1+2e-7))
            issues.append(dict(board=tag,old_step_um=href,new_step_um=step,n_disjoint=mis,
                largest_lower_over_upper=float(np.nanmax(gap)),near_pairs=int((near&active).sum())))
            assert not mis,issues[-1]
        previous=A;href=step
        for f in FRAC:nr.append(metrics(tag,step,A,active,near,f))
        print(next(r for r in nr if r['step_um']==step and r['odd_fraction']==.01),flush=True)
    assert np.all(w[~active]==0.)
    p=(1-.01)*A[0]+.01*A[1];s=np.nansum(p,axis=1)
    rows=[]
    for v in range(1024):
        a=int(np.nanargmax(p[1,:,v]));k=int(active[:,v].sum());sel=active[:,v]&near[:,v]
        rows.append(dict(board=tag,receiver=v+1,scenario_sources=k,missing_crossing_sources=1023-k,
          geometric_near_sources=int(sel.sum()),exposed_sources=int((w[:,v]>0).sum()),
          top_source=a+1,top_db=db(p[1,a,v]),top_share=p[1,a,v]/s[1,v],
          top_gap_lb_db=db(p[0,a,v]),rx_db=db(s[1,v]),rx_lb_db=db(s[0,v]),
          rx_near_only_db=db(np.sum(p[1,sel,v])),rx_tail_only_db=db(np.sum(p[1,active[:,v]&~near[:,v],v])),
          rx_aligned_magnitudes_db=db(np.nansum(np.sqrt(p[1,:,v]))**2)))
    cwrite('receivers_1pct.csv',rows)
    cwrite('summary.csv',nr);cwrite('checks.csv',issues)
    if history:cwrite('legacy_reused.csv',history)
    cwrite('sources.csv',manifest(files))
    np.savez_compressed('scenario.npz',route_ids=np.arange(1,1025),step_um=steps[-1],
        fund_lower=A[0,0],fund_upper=A[0,1],odd_lower=A[1,0],odd_upper=A[1,1],
        scenario_mask=active,near_100um=near,excluded=blocked,screened_um=np.where(active,w,np.nan))
    jwrite('status.json',dict(board=tag,directed_pairs=1047552,steps_um=steps,covered_stress=int(active.sum()),
         missing_crossings=int(blocked.sum()),n_physical_accepted=0,absolute_native=False,numerics_status='PARTIALLY_VALIDATED',
         scope='hypothetical conditional, including 100 um far-tail clamp, never a Maxwell bound',
         numerical_panel_overlap=all(k['n_disjoint']==0 for k in issues),sources=[f'H:{a}' for a in steps]))
if __name__=='__main__':run(sys.argv[1],[float(x) for x in sys.argv[2:]])
