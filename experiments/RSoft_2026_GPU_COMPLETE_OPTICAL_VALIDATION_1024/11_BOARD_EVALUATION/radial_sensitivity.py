"""Sensitivity of ranked receiver stress to launch fraction, radial tail and unknown source phases."""
from board_base import *
import numpy as np
from collections import defaultdict
BATCH=256
DRAWS=16384
F=np.unique(np.r_[0.,np.logspace(-18,0,181),[.0001,.001,.0035,.01,.1,1.]])
def pieces(a,b):
    """Upper envelope of affine positive powers a+(b-a)f on [0,1]."""
    slope=b-a
    ids=np.lexsort((np.arange(len(a)),a,slope))
    lines=[];starts=[]
    for j in ids:
        while lines:
            i=lines[-1]
            if slope[i]==slope[j]:
                if a[i]>a[j] or (a[i]==a[j] and i<j):break
                lines.pop();starts.pop();continue
            x=(a[i]-a[j])/(slope[j]-slope[i])
            if x<=starts[-1]:lines.pop();starts.pop();continue
            break
        if lines and slope[lines[-1]]==slope[j]:continue
        lines.append(j);starts.append(x if starts else -np.inf)
    result=[]
    for i,u,v in zip(lines,starts,starts[1:]+[np.inf]):
        x=max(0.,u);y=min(1.,v)
        if x>=y:continue
        for t in (x,.5*(x+y),y):
            ref=a+t*slope
            assert ref[i]>=ref.max()*(1.-1.e-11)
        result.append((int(i),float(x),float(y)))
    assert result[0][1]==0 and result[-1][2]==1
    return result
def phasors(tag,p,j):
    """Same seed for the same receiver on every layout, same source numbering."""
    valid=np.isfinite(p);power=p[valid];amp=np.sqrt(power)
    seed=13100000+j+1;rng=np.random.default_rng(seed)
    mu=power.sum();var=mu*mu-(power@power)
    hi=amp.sum()**2;lo=max(0.,2*amp.max()-amp.sum())**2
    z=np.zeros(DRAWS)
    for start in range(0,DRAWS,BATCH):
        phi=rng.uniform(0.,2.*np.pi,(BATCH,1024))[:,valid]
        z[start:start+BATCH]=np.abs(np.exp(1j*phi)@amp)**2
    mean=z.mean();err=(mean-mu)/np.sqrt(var/DRAWS)
    assert z.min()>=lo*(1.-1.e-12) and z.max()<=hi*(1.+1.e-12) and abs(err)<6.
    stats=dict(board=tag,receiver=j+1,sources=len(power),seed=seed,draws=DRAWS,
        incoherent_db=db(mu),polygons_min_db=db(lo),aligned_stress_db=db(hi),
        possible_exact_cancellation_in_model=lo==0.,dominant_share=power.max()/mu,
        source_effective_number=mu**2/(power@power),expected_variance=var,sampled_variance=z.var(),
        sampled_mean_db=db(mean),sampled_mean_standard_errors=err,
        measured_phase=False,strict_physical_bound=False,absolute_valid=False)
    for k,t in zip(('p01','p05','median','p95','p99','p999'),np.quantile(z,[.01,.05,.50,.95,.99,.999])):stats[k+'_db']=db(t)
    return stats,z
def metric(tag,x,f,tail):
    i=np.argmax(x)
    return dict(board=tag,tail=tail,fraction=f,worst_rx=i+1,peak_db=db(x[i]),mean_db=db(np.mean(x)),
       p95_db=db(np.quantile(x,.95)),p99_db=db(np.quantile(x,.99)),receivers_ge_minus70=int((x>=1.e-7).sum()),
       receivers_ge_minus60=int((x>=1.e-6).sum()),physical_rank=False)
def main():
    paths=[Path(__file__),HERE/'board_base.py',HERE/'sem_pressure.py',JOB/'sem_press_compare/SEM_PRESSURE.csv']
    records=[];segments=[];tails=[];bands=[];phase=[];sam={};results={}
    for tag in BOARDS:
        print(tag,flush=True)
        d=JOB/f'sem_press_{tag}'
        paths.extend([d/'stress.npz',d/'checks.json',d/'summary.csv',JOB/f'geo_{tag}/contacts.npz',JOB/f'geo_{tag}/geometry.npz'])
        q=jread(d/'checks.json')
        with np.load(paths[-2])as g,np.load(paths[-1])as e,np.load(d/'stress.npz')as z:
            L=g['length_um'][:,None];near=e['near_100um'];valid=z['stress_mask']
            assert valid.shape==near.shape==(1024,1024)
            dt=z['screened_um'];present=z['active_primitives']
            assert np.all(present==(dt>0.))
            u=z['fund_upper'];v=z['odd_upper'];lo=.99*z['fund_lower']+.01*z['odd_lower']
            hi=.99*u+.01*v
        k0=q['tail_100_fund_amplitude_coefficient_um_inv'];k1=q['tail_100_odd_amplitude_coefficient_um_inv']
        cur=np.nansum(hi,axis=0);bottom=np.nansum(lo,axis=0)
        a=np.nansum(u,axis=0);b=np.nansum(v,axis=0)
        assert np.all(cur>0.)and np.all(bottom<=cur*(1.+1.e-12))
        for label,data in [('min',bottom),('max',cur)]:
            result=metric(tag,data,.01,'100um_clamp')
            result.update(quadrature=label,excluded_crossings=int(q['excluded_crossing']))
            bands.append(result);results[tag,label]=result
        for i,l,r in pieces(a,b):segments.append(dict(board=tag,receiver=i+1,from_fraction=l,to_fraction=r,
              pure_fund_power=a[i],pure_odd_power=b[i],scope='100um_clamp'))
        for f in F:records.append(metric(tag,(1.-f)*a+f*b,f,'100um_clamp'))
        ref=next(x for x in cread(d/'summary.csv')if float(x['odd_fraction'])==.01)
        assert abs(db(cur.max())-float(ref['inbound_max_db']))<1.e-7 and int(ref['victim'])==np.argmax(cur)+1
        y=metric(tag,cur,.01,'100um_clamp');tails.append(y)
        retain=np.nansum(np.where(valid&near,hi,np.nan),axis=0)
        tails.append(metric(tag,retain,.01,'near_pairs_keep_tail'))
        for label,te in [('inside_100_panels',L-dt),('excess_over_100',L)]:
            w0=np.maximum(0.,np.sqrt(u)-k0*te)**2
            w1=np.maximum(0.,np.sqrt(v)-k1*te)**2
            step=.99*w0+.01*w1
            p=np.nansum(np.where(present,step,np.nan),axis=0)
            assert np.all(p<=retain*(1.+1.e-12))
            tails.append(metric(tag,p,.01,label))
        extra={323,390} if tag in ('O2','Z1778') else set()
        targets=sorted(set(np.argsort(cur)[-2:])|extra)
        for j in targets:
            item,w=phasors(tag,hi[:,j],int(j))
            key=tag+'_'+str(j+1);sam[key]=w
            item.update(field_key=key,is_peak=int(j)==int(np.argmax(cur)),excluded_crossing_sources=1023-int(np.sum(valid[:,j])))
            phase.append(item)
    ranks=[]
    for scope,boards in [('noncrossing',[t for t in BOARDS if not results[t,'max']['excluded_crossings']]),('all_with_exclusions',list(BOARDS))]:
        for key in ('peak_db','mean_db','p95_db','p99_db'):
            for tag in boards:
                l,u=[results[tag,s][key] for s in ('min','max')]
                others=[a for a in boards if a!=tag]
                best=1+sum(results[a,'max'][key]<l for a in others)
                worst=len(boards)-sum(results[a,'min'][key]>u for a in others)
                assert 1<=best<=worst<=len(boards)
                ranks.append(dict(board=tag,comparison_set=scope,metric=key,low_db=l,high_db=u,
                    best_numerical_rank=best,worst_numerical_rank=worst,numerical_rank_unique=best==worst,physical_rank=False))
    cwrite('rank_intervals.csv',ranks);cwrite('tail_choices.csv',tails);cwrite('quadrature_bands.csv',bands)
    cwrite('fraction_sweep.csv',records);cwrite('dominant_intervals.csv',segments)
    cwrite('random_phase.csv',phase);np.savez_compressed('phase_draws.npz',**sam)
    cwrite('sources.csv',manifest(paths))
    jwrite('checks.json',dict(boards=len(BOARDS),fractions=len(F),phase_samples=DRAWS,phase_receivers=len(phase),
       worst_sample_mean_standard_errors=max(abs(x['sampled_mean_standard_errors'])for x in phase),physical_rank=False,
       scope='Uniform random phase per source in one scalar receive mode. Integrated magnitude enters as amplitude. Not a distribution measured on the boards.',
       dominant='exact linear upper envelope of receiver sums as a function of assumed odd-power fraction',
       numerical_band='spatial quadrature only. Omitted crossings, coefficients and physical model uncertainty are not included',
       inside='Remove clamp from source stations outside the retained lower-distance panels. Threshold uncertainty remains.',
       excess='Remove the 100 um coupling amplitude times whole route length. This is not a physically derived kernel.'))
    jwrite('catalog_items.json',[dict(section='stress',kind='sensitivity_'+n.split('.')[0],name=n,board='all',units='dB, linear power, fraction',
       scope='stress sensitivity only',tier='sem_radial_scenarios',notes='No replacement for endpoint power. Crossing exclusions and tail variants remain explicit.',
       status='PARTIALLY_VALIDATED')for n in ('rank_intervals.csv','tail_choices.csv','fraction_sweep.csv','dominant_intervals.csv','random_phase.csv')])
if __name__=='__main__':main()
