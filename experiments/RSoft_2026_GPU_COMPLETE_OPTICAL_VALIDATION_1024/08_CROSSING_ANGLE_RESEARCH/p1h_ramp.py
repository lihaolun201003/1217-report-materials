"""Fits to observed wavefronts. No claim about the internal source waveform.
Check each smooth-launch P1 and P2 monitor using its *own* late level.
"""
from p1h_waveform import *
import sys
FRAC=np.array([.01,.05,.1,.25,.5,.75,.9,.95,.99])
def averaged(t,total,power,n=8):
    w=n*PER
    def F(x):
        u=np.clip(x,0.,total);a=.5*math.pi/total
        if power==2:f=.5*u-.25/a*np.sin(2*a*u)
        elif power==4:f=.375*u-.25/a*np.sin(2*a*u)+np.sin(4*a*u)/(32.*a)
        else:raise ValueError(power)
        return f+np.maximum(x-total,0.)
    return (F(t)-F(t-w))/w
def crossings(total,power):
    lo=np.zeros(len(FRAC));hi=np.full(len(FRAC),total+PER*8)
    for _ in range(60):
        mid=(lo+hi)/2
        under=averaged(mid,total,power)<FRAC
        lo=np.where(under,mid,lo);hi=np.where(under,hi,mid)
    assert np.max(np.abs(averaged(mid,total,power)-FRAC))<1.e-10
    return mid
def interpolate(t,p,q):
    m=np.flatnonzero(np.isfinite(p)&(p>=q));assert len(m)
    k=m[0]
    assert k>0 and p[k-1]<q
    return float(t[k-1]+(q-p[k-1])*(t[k]-t[k-1])/(p[k]-p[k-1]))
def fit(r,port,t,y):
    tau=float(r['ramp']);own=float(np.median(y[t>=t[-1]-8*PER]));power=y/own
    assert own>1.e-7 and np.all(np.isfinite(power[t>=t[0]+8*PER]))
    q=np.array([interpolate(t,power,f)for f in FRAC])
    est={};points=[]
    for x,tag in [(2,'sine2'),(4,'sine4')]:
        z=np.arcsin(FRAC**(1./x))*2./math.pi
        coeff=np.polyfit(z,q,1)
        est[tag+'_free_width']=coeff[0]
        est[tag+'_free_start']=coeff[1]
        est[tag+'_free_rms']=float(np.sqrt(np.mean((np.polyval(coeff,z)-q)**2)))
        for length in [tau,2*tau]:
            knots=crossings(length,x);origin=float(np.mean(q-knots));errors=q-origin-knots
            col=tag+('_2tau'if length>tau else '_tau')
            est[col+'_offset_ct']=origin
            est[col+'_rms_ct']=float(np.sqrt(np.mean(errors**2)))
            est[col+'_max_abs_ct']=float(np.max(abs(errors)))
            if col=='sine4_2tau':
                y0=averaged(t-origin,length,x)
                use=np.isfinite(power)&(t>=origin)&(t<=origin+2*tau+8*PER)
                est['wavefront_RMS_unit_power']=float(np.sqrt(np.mean((y0[use]-power[use])**2)))
                est['plateau_first_window_estimate']=origin+2*tau+8*PER
                est['available_after_plateau_estimate']=float(t[-1])-est['plateau_first_window_estimate']
                est['nominal_end_plus_96_periods']=est['plateau_first_window_estimate']+96*PER
                est['minimum_96_postplateau']=bool(t[-1]>=est['nominal_end_plus_96_periods'])
                for f,a,b in zip(FRAC,q,knots+origin):
                    points.append(dict(id=r['id'],port=port,ordinal=r['ordinal'],relative_level=f,observed_ct=a,
                                       fitted_ct=b,residual_ct=a-b,model='sine4(2tau), 8 period rolling power'))
    rec=dict(id=r['id'],port=port,ordinal=r['ordinal'],angle=r['angle'],h=r['h'],ct=r['ct'],ramp_tau=tau,
         measured_late_own_power=own,t50_own_ct=q[4],t90_own_ct=q[6],t99_own_ct=q[8],**est,
         tail_96period_net_ratio_span=r['tail_96period_db_span'],raw_sha=r['raw_sha'],
         note='Observed power fitted to simple envelopes. This does not determine internal source logic. No acceptance of branch or absolute power.')
    return rec,points
def process(refresh=False):
    jobs=load_jobs();summary=[];detail=[];issues=[]
    source=TIME/'steady_03_verification.csv';by=defaultdict(list)
    for r in rows(source):
        if float(r['ramp'])>=50:by[r['id']].append(r)
    for k,cur in by.items():
        try:
            d=ROOT/jobs[k][1]['cwd'];cache=TIME/'steady_cache'/(k+'_ramp.json')
            key=[sha(Path(__file__)),uid(cur),sha(d/'task.json')]
            obj=jread(cache)if cache.exists()and not refresh else {}
            if obj.get('key')!=key:
                t,get,doc,mask=scalar(d,k);view=[];points=[]
                for r in cur:
                    assert doc['outputs']['out.tmn']==r['raw_sha']
                    for port,sign in [('P1',-1),('P2',1)]:
                        i=int(r[port+'_cIndex']);assert mask[i]==128
                        info,knots=fit(r,port,t,get(i)*sign);view.append(info);points.extend(knots)
                obj=dict(key=key,fit=view,points=points);save(cache,obj)
            summary.extend(obj['fit']);detail.extend(obj['points'])
        except Exception as e:issues.append(dict(id=k,reason=repr(e),detail=traceback.format_exc()))
    output(TIME/'ramp_fit_issues.csv',issues,['id','reason','detail'])
    if summary:
        output(TIME/'ramp_fit.csv',summary)
        output(TIME/'ramp_9_thresholds.csv',detail)
    print('CW observed ramps',len(summary),'thresholds',len(detail),'issues',len(issues))
    if issues and refresh:raise ValueError(issues[:2])
if __name__=='__main__':process('--verify'in sys.argv)

