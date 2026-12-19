"""Postprocess two pure-Y phase sweeps and test the held-out complex launch identity.
No field is propagated. Separate numerical predictions, native endpoints and fitted linear controls.
"""
from aggregate import *
from pose_modal_post import Z,audited
import numpy as np
N=Z/'native'
D=N/'phase'
ETA=.01
def db(a,b):
    a,b=np.asarray(a),np.asarray(b)
    assert np.all(a>0.) and np.all(b>0.)
    return -10*np.log10(a/b)
def modal(t):
    return np.sqrt(t[:,[1,3,4]])*np.exp(1j*np.deg2rad(t[:,5:8]))
def mag(x):return np.sum(abs(x)**2,-1)
def residual(s,t):
    assert s.shape==t.shape
    phase=np.angle(np.sum(s*t.conj(),axis=-1))
    x=np.sqrt(mag(s-t)/mag(t));e=s*np.exp(-1j*phase[...,None])
    y=np.sqrt(mag(e-t)/mag(t))
    return x,y,np.degrees(phase)
def val(g,eta,angle):
    x=np.exp(1j*np.deg2rad(angle))*np.sqrt(eta)
    v=g[0,0].real*(1-eta)+g[1,1].real*eta+2*np.real(g[0,1]*x*np.sqrt(1-eta))
    assert np.all(v>1.e-8)
    return v
def score(gram,eta,angle,fee):
    tf,ue,uf,te=(val(q,eta,angle) for q in gram)
    return db(tf*ue,uf*te)+fee
def polynomials(G,ratio,angle=None):
    def p(g):
        a,b,c=g[0,0].real,g[0,1],g[1,1].real
        if angle is None:
            d=a+c*ratio**2
            return [d+2*ratio*b.real,-4*ratio*b.imag,d-2*ratio*b.real]
        return [a,2*np.real(b*np.exp(1j*np.deg2rad(angle))),c]
    tf,ue,uf,te=map(p,G)
    return np.convolve(tf,ue),np.convolve(uf,te)
def boundaries(G,fee,target):
    # Tangent half-angle t gives a real quartic. Check the omitted pi point separately.
    a,b=polynomials(G,np.sqrt(ETA/(1.-ETA)))
    roots=np.roots((a-b*10**((fee-target)/10))[::-1])
    assert abs(score(G,ETA,180.,fee)-target)>1.e-9
    q=sorted(float(2*np.degrees(np.arctan(z.real))) for z in roots if abs(z.imag)<1.e-7)
    assert all(abs(score(G,ETA,x,fee)-target)<1.e-9 for x in q)
    return q
def reversal(G,fee):
    # First connected region below -EPS at fixed phase, within 0..5% odd power.
    a,b=polynomials(G,0.,-90.)
    roots=np.roots((a-b*10**((fee+EPS)/10))[::-1])
    p=sorted(float(r.real**2/(1.+r.real**2)) for r in roots if abs(r.imag)<1.e-8 and 0.<r.real<np.sqrt(.05/.95))
    assert all(abs(score(G,x,-90.,fee)+EPS)<1.e-9 for x in p)
    edges=[0.]+p+[.05]
    return next((a for a,b in zip(edges,edges[1:]) if score(G,(a+b)/2,-90.,fee)<-EPS),None)
def gram(t,sc):
    p=t[:1 if sc=='fund' else 3,:]
    return p.conj().T@p
def models(items,p):
    forecasts=read(N/'model_readings.csv')
    expected={(q['pair'],q['scope'],q['model']+q['dim']+'w',q['launch']):q for q in forecasts}
    assert len(expected)==60
    test=[];data={};rows=[];trials=[]
    for n in (24,28,32):
        task='bfit_pose_batch00' if n==28 else 'bfit_efm_refine_v2_'+str(n)
        d,m=items[task];proof=audited(task,d,m)
        root=sha(d/'operators.npz')
        assert root==m['outputs']['operators.npz']==proof['operator_sha']
        with np.load(d/'operators.npz',allow_pickle=False) as f:
            for pair,sc,method in sorted({k[:3] for k in expected if int(k[2][1:3])==n}):
                y={tag:np.asarray(f['s'+pair+tag+'_'+method])[:,:,[0,2]] for tag in 'EF'}
                T,U=y['F'];A,Q=y['E']
                g=[gram(k,sc) for k in (T,Q,U,A)]
                a=expected[pair,sc,method,'pure']
                fee=float(a['delta_propagation_db'])
                for launch in ('pure','plus','minus'):
                    s=expected.get((pair,sc,method,launch))
                    if not s:continue
                    assert root==s['matrix_sha'] and p['launch'][launch]['incident_sha256']==s['input_sha']
                    assert abs(fee-float(s['delta_propagation_db']))<1.e-10
                    v=score(g,ETA if launch!='pure' else 0.,p['launch'][launch]['phase_y_deg'],fee)
                    err=v-float(s['delta_db'])
                    assert abs(err)<1.e-9
                    test.append(dict(pair=pair,model=method,scope=sc,launch=launch,calculated_db=v,archived_db=s['delta_db'],error_db=err,
                                    task=task,matrix_sha=root,source_sha=s['input_sha']))
                data.setdefault((pair,sc),{})[method]=(g,fee)
                for label,w in zip(('T_F','U_E','U_F','T_E'),g):
                    rows.append(dict(pair=pair,model=method,scope=sc,quadratic=label,P00=w[0,0].real,PYY=w[1,1].real,
                                 P0Y_real=w[0,1].real,P0Y_imag=w[0,1].imag,fee_db=fee,task=task,matrix_sha=root))
                trials.append(dict(pair=pair,model=method,scope=sc,phase_deg=-90.,eta_from=0.,eta_until=.05,
                                   first_eta_F_lower_by_005=reversal(g,fee)))
    assert len(test)==60 and len(rows)==96
    table(D/'checks.csv',test);table(D/'powers.csv',rows);table(D/'onset.csv',trials)
    return data,max(abs(a['error_db']) for a in test)
def intervals(data):
    cuts=[];zones=[];means=[];wave=[]
    for (pair,sc),maps in sorted(data.items()):
        assert len(maps)==6
        x=[-180.,180.]
        for method,(g,fee) in maps.items():
            for target in (-EPS,0.,EPS):
                for phase in boundaries(g,fee,target):
                    cuts.append(dict(pair=pair,scope=sc,model=method,target_db=target,phi_deg=phase,eta=ETA,
                                     residual_db=score(g,ETA,phase,fee)-target))
                    x.append(phase)
        x=sorted(set(x));regions=[]
        for a,b in zip(x,x[1:]):
            if b-a<1.e-9:continue
            pred=np.array([score(g,ETA,(a+b)*.5,fee) for g,fee in maps.values()])
            k='F' if max(pred)<-EPS else 'E' if min(pred)>EPS else 'uncertain'
            if regions and regions[-1][0]==k:regions[-1][2]=b
            else:regions.append([k,a,b])
        s=dict(pair=pair,scope=sc,eta=ETA)
        assert abs(sum(b-a for k,a,b in regions)-360)<1.e-6
        for tag in ('E','F','uncertain'):
            s[tag+'_deg']=sum(b-a for k,a,b in regions if k==tag)
            s[tag+'_arcs']=' | '.join(f'{a:.6f} / {b:.6f}' for k,a,b in regions if k==tag)
        z=np.arange(-180.,181.)
        values={k:score(g,ETA,z,fee) for k,(g,fee) in maps.items()}
        for k,a,b in regions:
            zones.append(dict(pair=pair,scope=sc,eta=ETA,lower=k,begin_deg=a,end_deg=b,width_deg=b-a))
            use=(z>a+1e-7)&(z<b-1e-7)
            lo,hi=np.min(list(values.values()),axis=0)[use],np.max(list(values.values()),axis=0)[use]
            if k=='F':assert np.all(hi<-EPS)
            elif k=='E':assert np.all(lo>EPS)
            else:assert np.all((lo<=EPS)&(hi>=-EPS))
        spread=np.ptp(list(values.values()),axis=0)
        s.update(max_sampled_model_span_db=float(max(spread)),at_sample_deg=z[spread.argmax()])
        means.append(s)
        for i,ang in enumerate(z):
            r={name:v[i] for name,v in values.items()}
            wave.append(dict(pair=pair,scope=sc,eta=ETA,phi_deg=ang,low_db=min(r.values()),high_db=max(r.values()),**r))
    for file,rows in [('phase_roots',cuts),('intervals',zones),('summary',means),('curves',wave)]:table(D/(file+'.csv'),rows)
    return max(abs(x['residual_db']) for x in cuts)
def closure(native):
    from verify_migration import readmon
    sys.path.insert(0,str(V/'scripts'))
    from postbeam import read_field
    obs={q['id']:q for q in native}
    actual=read(N/'readings.csv')
    cards={(r['pair'],r['grid'],r['arm'],r['launch']):r for r in actual if r['scope']=='fund'}
    records=[];errors={};replay=[]
    for pair,grid,arm in sorted({k[:3] for k in cards}):
        group=[cards.get((pair,grid,arm,t)) for t in ('pure','minus','plus')]
        if any(r is None for r in group):continue
        for ref in (False,True):
            ids=[r['reference' if ref else 'id'] for r in group]
            w=[];fields=[];z=None;xy=None
            for r,k in zip(group,ids):
                d=R/obs[k]['path']
                assert sha(d/'out.mon')==r['ruler_sha' if ref else 'monitor_sha']==obs[k]['monitor_sha256']
                t=readmon(d/'out.mon')[:int(r['ruler_row'])+1]
                if z is not None:assert np.array_equal(z,t[:,0])
                z=t[:,0];w.append(modal(t))
                if not ref:
                    assert sha(d/'out.fld')==r['field_sha']==obs[k]['field_sha256']
                    x,y,e,s=read_field(d/'out.fld')
                    if xy is not None:assert all(np.array_equal(a,b) for a,b in zip(xy,(x,y)))
                    xy=(x,y)
                    assert abs(s-z[-1])<.12
                    fields.append(e.ravel()*math.sqrt((x[1]-x[0])*(y[1]-y[0])))
            base,minus,plus=w
            # Fit two complex launch coefficients at z=0 only. Endpoints are all held out.
            col=np.column_stack([u[0,[0,2]] for u in (base,minus)])
            a,b=np.linalg.solve(col,plus[0,[0,2]])
            predicted=a*base+b*minus
            raw,aligned,phase=residual(predicted,plus)
            assert raw[0]<1.e-7 and abs(a-2*math.sqrt(.99))<.0001 and abs(b+1)<1.e-5
            fund=db(abs(predicted[:,0])**2,abs(plus[:,0])**2)
            guided=db(mag(predicted),mag(plus))
            q=dict(pair=pair,grid=grid,arm=arm,target='straight' if ref else 'device',z_end_um=z[-1],
                   pure_id=ids[0],minus_id=ids[1],plus_id=ids[2],coef_pure_re=a.real,coef_pure_im=a.imag,
                   coef_minus_re=b.real,coef_minus_im=b.imag,cond_launch_matrix=np.linalg.cond(col),
                   input_residual=raw[0],peak_relative_l2=max(raw),peak_z_um=z[raw.argmax()],
                   end_relative_l2=raw[-1],end_phase_deg=phase[-1],end_aligned_l2=aligned[-1],
                   fund_db=fund[-1],guided_db=guided[-1],peak_abs_fund_db=max(abs(fund)),peak_abs_guided_db=max(abs(guided)))
            if fields:
                p,m,y=fields;v=a*p+b*m
                r,s,w=residual(v,y)
                q.update(field_l2=r,field_aligned_l2=s,field_phase_deg=w,field_db=db(mag(v),mag(y)))
            for sc in SC:errors[pair,grid,sc,arm,ref]=q[sc+'_db']
            records.append(q)
    for r in read(N/'matches.csv'):
        if r['launch']!='plus':continue
        pair,grid,sc=[r[k] for k in ('pair','grid','scope')]
        if any((pair,grid,sc,arm,ref) not in errors for arm in 'EF' for ref in (False,True)):continue
        x,y=[errors[pair,grid,sc,'F',ref]-errors[pair,grid,sc,'E',ref] for ref in (False,True)]
        value=float(r['delta_total_db'])
        replay.append(dict(pair=pair,grid=grid,scope=sc,measured_db=value,reconstructed_db=value+x-y,raw_contribution_db=x,
                      straight_contribution_db=-y,closure_error_db=x-y,h_prior_error_db=r['h_error_db'],s_prior_error_db=r['s_error_db']))
    if records:table(D/'superposition.csv',records)
    if replay:table(D/'reconstructed.csv',replay)
    return len(records),len(replay)
def update(n,items):
    if len(readq(N/'model_readings.csv'))!=60 or not (N/'matches.csv').exists():return
    D.mkdir(parents=True,exist_ok=True)
    source={name:sha(N/name) for name in ('model_readings.csv','predictions.csv','protocol.json','readings.csv','matches.csv')}
    source.update(post=sha(Path(__file__)),parent=sha(P/'efmix_post.py'))
    if (D/'manifest.json').exists() and load(D/'manifest.json')['source']==source:return
    maps,e=models(items,load(N/'protocol.json'));r=intervals(maps);s,y=closure(n)
    save(D/'manifest.json',dict(source=source,eta=ETA,threshold_db=EPS,max_replay_error_db=e,max_root_error_db=r,
        checked_predictions=60,closure_records=s,closure_differences=y,description='postprocess only, z=0 pure and -90 used to recover +90 amplitudes',
        phase_scan='six scalar transfer operators, tangent half-angle polynomial roots, open intervals and independent 1-degree samples',
        outputs={f.name:sha(f) for f in D.glob('*.csv')}))
if __name__=='__main__':
    from reduce import done
    update(native(),done())
