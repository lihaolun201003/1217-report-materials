"""Independent scalar SEM angular envelope for a uniform board stress comparison."""
from board_base import *
import numpy as np
import pressure as p
from pressure import ci
from scipy.interpolate import PchipInterpolator
from collections import defaultdict
PATH=NEW/'04_INTERLAYER_COUPLING/sem_scan'
FRACTIONS=(0.,1.e-4,.001,.0035,.01,.1,1.)
def ref(tag):
    return JOB/f'matrix_{tag}/pressure.csv'
def radial():
    r=cread(PATH/'radial_envelope.csv');h=cread(PATH/'holdout.csv')
    pts=np.array([float(x['d']) for x in r]);k=np.array([[float(x[c]) for c in ('max_k0','max_kodd')] for x in r])
    assert pts[-1]==100. and np.all(np.diff(k[pts>15],axis=0)<0)
    fn=PchipInterpolator(pts,np.log(k),axis=0)
    edges=np.round(np.linspace(49.95,100.,5006),6)
    vals=np.exp(fn(edges))
    assert np.max(abs(vals[-1]/k[-1]-1))<1.e-12
    mid=.5*(edges[1:]+edges[:-1])
    delta=20*np.log10(.5*(vals[1:]+vals[:-1])/np.exp(fn(mid)))
    assert np.max(abs(delta))<.0001
    max_hold=max(abs(float(r[s])) for r in h for s in ('delta_F_db','delta_odd_db'))
    assert max_hold<.01
    block=[dict(lower_um=x,fund_upper=a,odd_upper=b) for x,(a,b) in zip(edges,vals)]
    return block,dict(max_logpchip_holdout_db=max_hold,max_linear_midpoint_db=float(np.max(abs(delta))),n_radial=len(edges),
             external_radial_table_rows=len(r),tail_100_fund_amplitude_coefficient_um_inv=vals[-1,0],
             tail_100_odd_amplitude_coefficient_um_inv=vals[-1,1])
def run(tag,step):
    files=[Path(__file__),HERE/'pressure.py',HERE/'board_base.py',Path(ci.__file__),ref(tag),
      PATH/'radial_envelope.csv',PATH/'holdout.csv',PATH/'methods.json',PATH.parent/'sweep.py',
      JOB/f'geo_{tag}/contacts.npz',JOB/f'geo_{tag}/geometry.npz']
    block,quality=radial()
    arg,near,excluded=p.decode(tag);valid=~(excluded|np.eye(1024,dtype=bool))
    A,screened=ci.integrate(tag,arg,step,block)
    A[:,:,~valid]=np.nan
    assert np.all(np.isfinite(A)==valid[None,None])
    assert np.nanmin(A)>0 and np.nanmax(A)<1.
    prior={float(r['odd_fraction']):r for r in cread(ref(tag))}
    rows=[]
    active=(screened>0)&valid
    assert np.all(~active|near)
    tail=np.array([block[-1]['fund_upper'],block[-1]['odd_upper']])[:,None,None]*arg[11][None,:,None]
    remainder=np.maximum(0,np.sqrt(A[:,1])-tail)**2
    remainder[:,~active]=np.nan
    for f in FRACTIONS:
        row=p.metrics(tag,step,A,valid,near,f)
        row['scenario']='nearest_sem_same_100um_clamp'
        row['radial_envelope']='maximum sampled over 0 to 45 degrees, logarithmic PCHIP'
        g=prior.get(f)
        if g:
            for key in ('pair_max_db','inbound_max_db','inbound_mean_db','inbound_p95_db','inbound_p99_db','aligned_magnitude_max_db'):
                row['minus_legacy_'+key]=float(row[key])-float(g[key])
            row.update(same_peak_pair=str(row['source'])==g['source'] and str(row['receiver'])==g['receiver'],
              same_peak_receiver=str(row['victim'])==g['victim'])
        m=(1-f)*A[0,1]+f*A[1,1];s=np.nansum(m,axis=0)
        pn=np.where(near&valid,m,np.nan);a=np.nansum(pn,axis=0)
        re=(1-f)*remainder[0]+f*remainder[1]
        extra=np.nansum(re,axis=0)
        pk=int(np.argmax(s))
        row.update(near_only_peak_rx=int(np.argmax(a))+1,near_only_max_rx_db=db(a.max()),near_only_rx_mean_db=db(a.mean()),
            near_only_rx_p99_db=db(np.quantile(a,.99)),near_only_rx_p95_db=db(np.quantile(a,.95)),
            removed_far_contribution_at_peak_db=db(a[pk]/s[pk]),far_share_at_peak=1-a[pk]/s[pk],
            excess_peak_rx=int(np.argmax(extra))+1,excess_max_rx_db=db(extra.max()),excess_mean_rx_db=db(extra.mean()),
            excess_definition='subtract 100 um clamp in amplitude at every station, unsupported pairs omitted')
        rows.append(row)
    cwrite('summary.csv',rows)
    p1=.99*A[0,1]+.01*A[1,1];p0=.99*A[0,0]+.01*A[1,0]
    top=np.nansum(p1,axis=0);bottom=np.nansum(p0,axis=0)
    channel=[]
    for j in range(1024):
        i=int(np.nanargmax(p1[:,j]));fr=p1[:,j][valid[:,j]&~near[:,j]]
        channel.append(dict(board=tag,receiver=j+1,stress_lower_db=db(bottom[j]),stress_upper_db=db(top[j]),
             primary_source=i+1,main_db=db(p1[i,j]),main_fraction=p1[i,j]/top[j],
             active_scenario_sources=int(valid[:,j].sum()),near_sources=int((valid[:,j]&near[:,j]).sum()),
             unresolved_native_sources=1023,far_share=fr.sum()/top[j],absolute_native=False))
    cwrite('receivers.csv',channel)
    np.savez_compressed('stress.npz',route_ids=np.arange(1,1025),step_um=step,stress_mask=valid,active_primitives=active,
        fund_lower=A[0,0],fund_upper=A[0,1],odd_lower=A[1,0],odd_upper=A[1,1],screened_um=np.where(valid,screened,np.nan))
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,support=int(valid.sum()),excluded_crossing=int(excluded.sum()),
       panel_um=step,strict_upper_bound=False,native_absolute=False,**quality))
def compile_all():
    files=[Path(__file__),HERE/'board_base.py',JOB/'release_01/BOARD_COMPARISON.csv']
    bill={r['board']:r for r in cread(JOB/'release_01/BOARD_COMPARISON.csv')}
    complete=[];results=[];items=[];candidates=[];refinement=[]
    for tag in BOARDS:
        d=JOB/f'sem_press_{tag}'
        paths=[d/'checks.json',d/'summary.csv',d/'receivers.csv',d/'stress.npz',ref(tag)]
        files.extend(paths)
        check=jread(paths[0]);prior={float(x['odd_fraction']):x for x in cread(paths[4])}
        allrows=cread(paths[1]);complete.extend(allrows)
        x=next(r for r in allrows if float(r['odd_fraction'])==.01)
        g=prior[.01]
        ch=cread(paths[2]);assert len(ch)==1024
        items.extend(ch)
        with np.load(paths[3]) as z:
            valid=z['stress_mask'];L=.99*z['fund_lower']+.01*z['odd_lower'];H=.99*z['fund_upper']+.01*z['odd_upper']
            assert int(valid.sum())==int(x['covered_scenario']) and np.array_equal(np.isfinite(H),valid)
            assert abs(db(np.nansum(H,axis=0).max())-float(x['inbound_max_db']))<1.e-7
            assert np.all(L[valid]<=H[valid]*(1+1.e-12))
        y=dict(board=tag,loss_mean_db=bill[tag]['v4_engineering_fund_mean_db'],loss_peak_db=bill[tag]['v4_engineering_fund_max_db'],
             green_source=g['source'],green_receiver=g['receiver'],green_peak_rx=g['victim'],
             sem_source=x['source'],sem_receiver=x['receiver'],sem_peak_rx=x['victim'],
             same_peak_pair=x['same_peak_pair'],same_peak_rx=x['same_peak_receiver'],
             sem_peak_lower_db=float(x['inbound_max_db'])-float(x['inbound_max_numerical_width_db']),
             sem_peak_upper_db=float(x['inbound_max_db']),sem_receiver_pct_ge_minus70=int(x['inbound_ge_minus70'])/10.24,
             sem_count_ge_minus70=x['inbound_ge_minus70'],sem_count_ge_minus60=x['inbound_ge_minus60'],
             sem_no_far_peak_db=x['near_only_max_rx_db'],sem_excess_peak_db=x['excess_max_rx_db'],
             sem_peak_width_db=x['inbound_max_numerical_width_db'],sem_largest_width_db=x['inbound_widest_numerical_width_db'],
             excluded_cross_pairs=check['excluded_crossing'],physical_rank_valid=False)
        for key in ('pair_max_db','inbound_max_db','inbound_mean_db','inbound_p95_db','inbound_p99_db','aligned_magnitude_max_db'):
            y['green_'+key]=g[key];y['sem_'+key]=x[key];y['delta_'+key]=float(x[key])-float(g[key])
        results.append(y)
    cwrite('SEM_PRESSURE.csv',results);cwrite('all_scenarios.csv',complete);cwrite('all_receivers.csv',items)
    comparisons=[]
    dr={r['board']:r for r in results}
    for a,b in [('Z1778','O2'),('Z2177','Z1778'),('O2','O6'),('O3','O6')]:
        x,y=dr[a],dr[b]
        q=dict(A=a,B=b,worst_rx_delta_low_db=y['sem_peak_lower_db']-x['sem_peak_upper_db'],
          worst_rx_delta_high_db=y['sem_peak_upper_db']-x['sem_peak_lower_db'],native_valid=False)
        for k in ('inbound_max_db','inbound_mean_db','inbound_p95_db','inbound_p99_db'):
            for m in ('sem','green'):q[m+'_B_minus_A_'+k]=float(y[m+'_'+k])-float(x[m+'_'+k])
        comparisons.append(q)
    cwrite('ranking_changes.csv',comparisons)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(boards=len(results),scenarios=len(complete),channels=len(items),absolute_physical=False,
       strict_upper_bound=False,same_peak_pairs=sum(r['same_peak_pair']=='True' for r in results),
       same_peak_receivers=sum(r['same_peak_rx']=='True' for r in results),
       comparison='new angular envelope and previous scalar shell table include different radial envelope conventions'))
if __name__=='__main__':
    if sys.argv[1]=='compile':compile_all()
    else:run(sys.argv[1],float(sys.argv[2]))
