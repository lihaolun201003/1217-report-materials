"""Supplementary pass at the shallow arc/arc event.

Compare the two incident guides of the same co-directed event. The passive
guide is deactivated *only* for the matched reference. Recover the primary
power fractions independently by translating and de-tilting the final fields.
"""
from curve581 import *
def add():
    base=cread(OUT/'event_581.csv')
    assert len(base)==10
    new=[]
    for group in [('b',False,.25,.35,True,26),('b',False,.175,.35,True,26),
                  ('b',True,.175,.175,True,26),
                  *[(k,True,.25,.35,True,s) for s in [22,30,34] for k in ('a','b')]]:
        r=job(*group)
        if r:
            assert r['launch_ok']
            new.append(r)
            cwrite(OUT/'supplementary.csv',new)
    return new

def restore(d,k,half,n):
    x,y,E,z=read_field(d/'out.fld')
    a=read_monitor(d)[-1]
    assert abs(a[0]-z)<.01
    sn=(z-half)*k
    cx=(1.-math.sqrt(1.-sn*sn))/k if k else 0.
    b=2.*math.pi*n/1.31*sn
    P,dA,gram=ortho_projector(tuple(x-cx),tuple(y))
    Q=abs(P@(E*np.exp(-1j*b*x)).ravel())**2
    w=dA*np.vdot(E,E).real
    assert Q.sum()<=w+1.e-6
    return dict(n=n,x0=cx,sin=sn,gram=gram,P0=Q[0],Px=Q[1],Py=Q[2],window=w,
            error0_db=db(Q[0]/w,a[1]/a[2]),error3_db=db(Q.sum()/w,a[[1,3,4]].sum()/a[2]))
def collect(final=False):
    data=cread(OUT/'event_581.csv')
    if (OUT/'supplementary.csv').exists():data+=cread(OUT/'supplementary.csv')
    if final:assert len(data)==19
    pairs={};rows=[];out=[]
    for r in data:
        if r['tilt']!='True':continue
        k=float(EVENT['kappa_a_um_inv']) if r['curved']=='True' else 0.
        half=.5*float(r['expected_um'])
        sub=dict(route=int(r['route_id']),arc=bool(k),dx_um=float(r['dx']),dz_um=float(r['dz']),span_um=int(r['span']))
        key=tuple(sub.values())[1:]
        assert (key,r['source']) not in pairs
        obs={}
        for name in ['raw','control']:
            d=S/r[name];a=read_monitor(d)
            assert a[0,1]>.9995 and sha(d/'out.mon')==r['pair_sha256' if name=='raw' else 'control_sha256']
            # Weak-guidance bracket on the local tangential phase gradient.
            for n in (1.5,1.50325,1.5065):
                rec=restore(d,k,half,n)
                rows.append(dict(**sub,role=name,**rec,monitor0=a[-1,1],monitorX=a[-1,3],
                                 monitorY=a[-1,4],monitor_window=a[-1,2],field_sha=sha(d/'out.fld')))
            obs[name]=a[-1]
        v,t=obs['raw'],obs['control']
        e=-10*np.log10(v[[1,3,4]].sum()/t[[1,3,4]].sum())
        assert abs(e-float(r['guided_db']))<1.e-5
        pairs[key,r['source']]=dict(P0=v[1],Px=v[3],Py=v[4],ref_Px=t[3],fund=float(r['fund_db']),guided=e,
               neighbour=v[5:8].sum(),blank=t[5:8].sum(),window=v[2],ref_window=t[2],s=v[0])
    for key in sorted(set(i[0] for i in pairs)):
        if not all((key,s) in pairs for s in 'ab'):continue
        x,y=pairs[key,'a'],pairs[key,'b']
        diff={k:x[k]-y[k] for k in ['fund','guided','Px','P0','window','ref_Px']}
        out.append(dict(arc=key[0],dx_um=key[1],dz_um=key[2],span_um=key[3],
                   **{'r723_'+k:q for k,q in x.items()},**{'r743_'+k:q for k,q in y.items()},
                   **{'r723_minus_r743_'+k:q for k,q in diff.items()}))
    # The original .175 grid failed a 1e-4 dB line mirror test. Preserve
    # the threshold and both raw signs. Require a centered control rather
    # than interpreting this offset as physical nonreciprocity.
    for row in out:
        row['linear_mirror_tol_db']=.0001 if not row['arc'] else None
        row['linear_mirror_pass']=abs(row['r723_minus_r743_guided'])<.0001 if not row['arc'] else None
    if final:
        assert len(out)==9
        failed=[r for r in out if r['linear_mirror_pass']==False]
        assert len(failed)==1 and failed[0]['dx_um']==.175
        finding=jread(OUT/'mirror/finding.json')
        assert finding['recentred_pass'] and abs(finding['original_plus_reflected_db'])<.0001
        origin,=[a for a in cread(OUT/'mirror/difference.csv') if a['variant']=='original' and a['curved']=='False']
        assert abs(float(origin['guided_delta_db'])-failed[0]['r723_minus_r743_guided'])<1e-6
    cwrite(OUT/'translated_projection.csv',rows)
    cwrite(OUT/'arc_order_effect.csv',out)
    for row in out:
        print(*[row[k] for k in ('arc','dx_um','dz_um','span_um','r723_minus_r743_fund','r723_minus_r743_guided')])
    print('peak projection errors',[(n,max(max(abs(r['error0_db']),abs(r['error3_db'])) for r in rows if r['n']==n)) for n in [1.5,1.50325,1.5065]])
if __name__=='__main__':
    if '--run' in sys.argv:add()
    collect('--final' in sys.argv)

