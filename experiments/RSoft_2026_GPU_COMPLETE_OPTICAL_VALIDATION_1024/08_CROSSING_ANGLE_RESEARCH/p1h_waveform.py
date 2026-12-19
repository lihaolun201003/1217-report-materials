"""Eight-cycle true-time averages from signed raw RSoft data for P1/H and P4.
Signal grammar (time monitors only): mask 128 signed sqrt(power), 1024 abs.
Separate each plane. No substitution for a phasor or a directed port budget.
"""
from p1h_arrival_check import *
PER=1.31
def average(t,p,n=8):
    span=n*PER
    x=t-span
    idx=np.searchsorted(t,x,side='right')-1
    idx=np.maximum(0,idx)
    c=np.r_[0.,np.cumsum(.5*np.diff(t)*(p[1:]+p[:-1]))]
    bx=x-t[idx]
    left=c[idx]+.5*bx*(p[idx]+np.interp(x,t,p))
    return np.where(x>=t[0],(c-left)/span,np.nan)
def first_at(t,p,f):
    i=np.flatnonzero(np.isfinite(p)&(p>=f))
    return None if not len(i) else float(t[i[0]])
def span(t,loss,n):
    x=t>=t[-1]-n*PER
    if t[-1]-t[0]<(n+8)*PER or not np.all(np.isfinite(loss[x])):return None
    return float(np.ptp(loss[x]))
def decibels(b,a):
    x=np.full(len(a),np.nan)
    ok=np.isfinite(b)&np.isfinite(a)&(b>0)&(a>0)
    x[ok]=10.*np.log10(b[ok]/a[ok])
    return x
def scalar(d,k,ind_sha=None):
    doc=check(d,k,ind_sha)
    hd,u=trace(d/'out.tmn',3)
    ts=u[:,0]
    assert len(ts)>32 and np.all(np.isfinite(u))and np.all(np.diff(ts)>0)
    idx={int(c):j for j,c in enumerate(hd[2],1)}
    assert len(idx)==len(hd[2])==u.shape[1]-1
    def probe(c):
        j=idx[c];x=u[:,j];mask=int(hd[1][j-1])
        assert mask in {128,1024}
        return average(ts,x*np.abs(x)if mask==128 else x**2)
    return ts,probe,doc,dict(zip(map(int,hd[2]),map(int,hd[1])))
def report(t,p,q):
    base=float(np.nanmedian(p[t>t[-1]-8*PER]));ref=base if base>0 else np.nan
    pin=p/ref;pout=q/ref
    loss=decibels(q,p)
    m=dict(end_time=float(t[-1]),samples=len(t),Pin_tail_median=base,
      t50_input=first_at(t,pin,.5),t50_output=first_at(t,pout,.5),
      t90_input=first_at(t,pin,.9),t90_output=first_at(t,pout,.9),
      tail_net_db=float(loss[-1])if np.isfinite(loss[-1])else None)
    for n in (8,32,96):
        m[f'tail_{n}period_db_span']=span(t,loss,n)
        m[f'Pin_{n}period_db_span']=span(t,decibels(pin,np.ones(len(pin))),n)
        m[f'Pout_{n}period_db_span']=span(t,decibels(pout,np.ones(len(pin))),n)
    for x in ('50','90'):
        a,b=m['t'+x+'_input'],m['t'+x+'_output']
        m['delay_'+x+'_ct']=delta(b,a)
        m['tail_after_'+x+'_ct']=delta(t[-1],b)
    return m,loss
def subtract(t,c,a):
    ll=c-a
    r=dict(tail_il_db=float(ll[-1])if np.isfinite(ll[-1])else None)
    for n in (8,32,96):
        r[f'tail_il_{n}period_db_span']=span(t,ll,n)
    return r
def through_screen(r,active):
    if r['t90_output']is None:return 'No_90pct_of_local_input_observed'
    if r['tail_after_90_ct']<96*PER:return 'Less_than_96_periods_after_90pct'
    if r['tail_net_db']is None:return 'Nonpositive_final_input_or_output'
    if r['tail_96period_db_span']is None:return 'Incomplete_96period_rolling_ratio'
    if r['tail_96period_db_span']>.005:return 'Time_variation_exceeds_0p005dB'
    if not active and abs(r['tail_net_db'])>.005:return 'Straight_blank_nonunit'
    return 'Pass_axial_signal_only'
def reference(jobs):
    path=B/'transient/arrival.csv'
    refs=defaultdict(list)
    for r in rows(path):
        if float(r['angle'])<=30:refs[r['id']].append(r)
    proof=[];curves=defaultdict(dict);paired=[]
    for k,rs in refs.items():
        d=ROOT/jobs[k][1]['cwd']
        meta=jread(d/'meta.json')
        t,read,doc,masks=scalar(d,k)
        end=k.rsplit('_',1)[1]; assert end in ('off','on')
        for r in rs:
            assert r['native_sha']==doc['outputs']['out.tmn']
            j=int(r['ordinal'])
            pair={a['port']:a for a in meta['probes'] if a['ordinal']==j}
            a,b=[pair[g]['net']for g in ('P1','P2')]
            assert masks[a]==masks[b]==128
            m,loss=report(t,-read(a),read(b))
            errors=[]
            for x in ['t50_input','t50_output','t90_input','t90_output','tail_net_db','tail_32period_db_span','tail_96period_db_span']:
                if m[x]is None:
                    assert not r[x],(x,r[x],k);continue
                errors.append(abs(m[x]-float(r[x])))
            assert max(errors,default=0)<1.e-7,(k,j,errors)
            proof.append(dict(id=k,amplitude='signed square',series=r['time'],h=r['h'],ct=r['ct'],ramp=r['ramp_ct'],
                   angle=r['angle'],ordinal=j,z1=pair['P1']['xyz'][2],z2=pair['P2']['xyz'][2],P1_cIndex=a,P2_cIndex=b,
                   **m,max_abs_error=max(errors,default=0.),checked=len(errors),time_check=through_screen(m,end=='on'),
                   raw_sha=r['native_sha']))
            curves[(k.rsplit('_',1)[0],j)][end]=(k,t,loss,m,r)
    for (stem,j),roles in curves.items():
        if len(roles)<2:continue
        (kc,t,c,mc,r),(ka,u,a,ma,_)=[roles[s]for s in ['off','on']]
        assert np.array_equal(t,u)
        paired.append(dict(source='03/transient',control=kc,pair=ka,angle=r['angle'],h=r['h'],ct=r['ct'],
           ramp=r['ramp_ct'],ordinal=j,span96_blank_db=mc['tail_96period_db_span'],span96_active_db=ma['tail_96period_db_span'],
           **subtract(t,c,a),control_time_check=through_screen(mc,False),device_time_check=through_screen(ma,True),
           accepted_branch_power=False))
    output(TIME/'steady_03_verification.csv',proof)
    output(TIME/'steady_03_pair.csv',paired)
    return dict(role_planes=len(proof),paired_planes=len(paired),max_abs_error=max(r['max_abs_error']for r in proof))
if __name__=='__main__':print(reference(load_jobs()))

