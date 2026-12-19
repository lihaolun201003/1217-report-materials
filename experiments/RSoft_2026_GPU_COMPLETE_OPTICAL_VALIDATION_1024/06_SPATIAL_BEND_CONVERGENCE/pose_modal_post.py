"""Read validated transfer banks. No propagation is performed here."""
from aggregate import *
import json,hashlib
from pose_history import Z,HZ,actual_states
M=('h28w','s28w')
def audited(k,d,m):
    assert not m['missing'] and m['rc']==0 and m['state']=='COMPLETED' and m['id']==k
    for name,value in (m['inputs']|m['outputs']).items():
        if name!='console.log':assert sha(d/name)==value
    return load(d/'diagnostics.json')
def delta(bank,z,pair,method,scope,arm1,arm2,vec):
    from pose_extrema import direct
    a=z[pair]['arms']
    def one(tag):
        v=a[tag];T,U=bank[v['name']+'_'+method]
        return direct((T,U,v['length_mm']),scope,vec)
    return one(arm1)-one(arm2)
def classify(d):
    return 1 if d>EPS else (-1 if d< -EPS else 0)
def analyze(items):
    import numpy as np
    p=load(Z/'plan.json');labels=p['labels']
    assert all(sha(SW/k)==v for k,v in p['sources'].items())
    archived={(v['pair'],v['model'],v['scope'],v['contrast']):float(v['delta_including_prop_db'])
          for v in read(SW/'controlled_contrasts.csv') if v['model'] in M}
    assert len(archived)==952
    mat={};src={};quality=[];science=[];series=[];entries={}
    for k,(d,m) in sorted(items.items()):
        v=audited(k,d,m)
        assert v['plan']==sha(Z/'plan.json') and v['code']==sha(P/'pose_operator.py') and v['extrema']==sha(P/'pose_extrema.py')
        assert v['operator_sha']==m['outputs']['operators.npz']
        assert v['selected']==load(d/'input.json')['selected']
        with np.load(d/'operators.npz',allow_pickle=False) as f:t=dict(f)
        assert mat.keys().isdisjoint(t.keys());mat.update(t)
        path=(d/'extrema.csv').relative_to(R).as_posix()
        rows=read(d/'extrema.csv');checks=read(d/'replay.csv')
        assert len(rows)==v['forecasts'] and len(checks)==len(t)==v['cases']
        for case in v['selected']:
            assert case not in src
            src[case]=dict(task=k,operator_sha=v['operator_sha'],evidence=path)
        maxerr=0.;replay=0
        for r in rows:
            a,model,sc,contrast=r['pair'],r['method'],r['scope'],r['contrast'];eta=float(r['fraction'])
            assert a in v['selected'] and eta in p['weight']
            key=(a,model,sc,contrast)
            assert (key,eta) not in entries
            ref=archived[key];entries[key,eta]=r
            if eta==0:
                maxerr=max(maxerr,abs(float(r['min_db'])-ref),abs(float(r['max_db'])-ref))
                replay+=1
            assert float(r['ratio_error_bound'])<=p['checks']['ratio_bound_tol'] and float(r['min_denominator'])>0.
            series.append({**r,'pure_archive_db':ref,'positive_height':labels[a]['height_um']>0,**src[a]})
        assert replay*len(p['weight'])==len(rows) and maxerr<1.e-6
        q={i:t for i,t in v.items() if i not in ('selected','code','plan','extrema')}
        quality.append(dict(id=k,**q,pairs=len(v['selected']),contrast_replays=replay,
            max_pure_contrast_error_db=maxerr,elapsed_s=m['elapsed'],input_sha=m['inputs']['input.json'],evidence=path))
        science.append(dict(id=k,status='PARTIALLY_VALIDATED',evidence=path,
            reason='同位姿局部标量三模相干输入。纯基模复算、参考、极值回代和跨模型同向量核对通过。非整板替换授权。'))
    table(Z/'quality.csv',quality);table(Z/'extrema.csv',series)
    comp=[]
    for key,eta in sorted(entries):
        pair,method,sc,contrast=key
        if method!=M[0]:continue
        a,b=contrast.split('-');g=labels[pair]
        def fetch(m):return entries[(pair,m,sc,contrast),eta]
        H,U=map(fetch,M);assert H['both_local']==U['both_local']
        ref={m:archived[pair,m,sc,contrast] for m in M}
        outcomes=[];candidates={}
        for m in M:
            t=fetch(m);other=M[1] if m==M[0] else M[0]
            for tag in ('min','max'):
                x=np.asarray([math.sqrt(1-eta)]+[complex(float(t[tag+'_'+i+'_real']),float(t[tag+'_'+i+'_imag'])) for i in ('X','Y')])
                assert abs(np.vdot(x,x)-1)<1.e-8
                primary=float(t[tag+'_db']);second=delta(mat,labels,pair,other,sc,a,b,x)
                assert float(fetch(other)['min_db'])-1e-7<=second<=float(fetch(other)['max_db'])+1e-7
                outcomes.append((min(primary,second),max(primary,second)))
                candidates[m[0]+'_'+tag+'_in_'+other[0]+'_db']=second
        pure_sign=classify(ref[M[0]]) if classify(ref[M[0]])==classify(ref[M[1]]) else 0
        lo=min(x[1] for x in outcomes);hi=max(x[0] for x in outcomes)
        left=min(float(t['min_db']) for t in (H,U));right=max(float(t['max_db']) for t in (H,U))
        comp.append(dict(pair=pair,contrast=contrast,scope=sc,eta=eta,both_local=H['both_local']=='True',
            positive_height=g['height_um']>0,angle_deg=g['angle_deg'],height_um=g['height_um'],R_mm=g['R_mm'],
            F_run_mm=g['F_run_mm'],F_ratio=g['F_ratio'],h_pure_db=ref[M[0]],s_pure_db=ref[M[1]],pure_sign=pure_sign,
            h_min_db=float(H['min_db']),h_max_db=float(H['max_db']),s_min_db=float(U['min_db']),s_max_db=float(U['max_db']),
            **candidates,best_shared_low_worst_db=lo,best_shared_high_worst_db=hi,
            first_lower_witness=lo< -EPS,second_lower_witness=hi>EPS,
            first_always_lower=right< -EPS,second_always_lower=left>EPS,
            both_signs_witnessed=lo< -EPS and hi>EPS,
            opposite_to_pure=(pure_sign==1 and lo< -EPS) or (pure_sign==-1 and hi>EPS),**src[pair]))
    table(Z/'decisions.csv',comp)
    stats=[]
    for contrast in sorted({r['contrast'] for r in comp}):
        for sc in SC:
            for eta in p['weight']:
                ref=[r for r in comp if r['contrast']==contrast and r['scope']==sc and r['eta']==eta]
                for local in [False,True]:
                    for unique in [False,True]:
                        q=[r for r in ref if (not local or r['both_local']) and (not unique or r['positive_height'])]
                        if not q:continue
                        stats.append(dict(contrast=contrast,scope=sc,eta=eta,local_only=local,positive_height_only=unique,pairs=len(q),
                            pure_first_lower=sum(r['pure_sign']==-1 for r in q),pure_second_lower=sum(r['pure_sign']==1 for r in q),
                            **{k:sum(r[k] for r in q) for k in ('first_lower_witness','second_lower_witness','first_always_lower',
                               'second_always_lower','both_signs_witnessed','opposite_to_pure')}))
    table(Z/'summary.csv',stats)
    mirrors=[]
    for r in comp:
        if r['positive_height']:continue
        if r['contrast']!='F-E':continue
        q=[v for v in comp if v['contrast']==r['contrast'] and v['scope']==r['scope'] and v['eta']==r['eta'] and
           v['height_um']==-r['height_um'] and all(v[x]==r[x] for x in ('angle_deg','R_mm','F_run_mm','F_ratio'))]
        if not q:continue
        assert len(q)==1
        u=q[0]
        vals={x+'_gap':abs(r[x]-u[x]) for x in ('h_pure_db','h_min_db','h_max_db','s_pure_db','s_min_db','s_max_db')}
        # Mirroring changes the sign of one input coefficient. The extrema over the full sphere stay fixed.
        phase=np.diag([1.,1.,-1.])
        defect=max(float(np.max(abs(mat['s'+r['pair']+arm+'_'+method]-phase@mat['s'+u['pair']+arm+'_'+method]@phase))) for method in M for arm in ('E','F'))
        mirrors.append(dict(positive=u['pair'],negative=r['pair'],scope=r['scope'],eta=r['eta'],**vals,operator_mirror_gap=defect))
    table(Z/'mirror.csv',mirrors)
    return mat,labels,src,science
def projected(mat,labels,src,stations):
    import numpy as np
    q=[];totals=[]
    if not stations:return
    X=np.array([[r['fund_normalized'],complex(r['X_real'],r['X_imag']),complex(r['Y_real'],r['Y_imag'])] for r in stations]+[[1.,0.,0.]],dtype=complex).T
    assert np.max(abs(np.linalg.norm(X,axis=0)-1))<1.e-8
    for k in sorted(src):
        g=labels[k]
        if not g['dual_local']:continue
        for sc in SC:
            sl=slice(0,1 if sc=='fund' else 3)
            values={}
            for method in M:
                def one(tag):
                    z=g['arms'][tag];T,U=mat[z['name']+'_'+method]
                    return -20*np.log10(np.linalg.norm(T[sl]@X,axis=0)/np.linalg.norm(U[sl]@X,axis=0))+.005*z['length_mm']
                values[method]=one('F')-one('E')
            h,s=map(values.get,M);prefix=dict(pair=k,scope=sc,positive_height=g['height_um']>0,
                  pure_h_db=float(h[-1]),pure_s_db=float(s[-1]),**src[k])
            qpair=[]
            for i,r in enumerate(stations):
                pure_e=min(h[-1],s[-1])>EPS;pure_f=max(h[-1],s[-1])< -EPS
                e=min(h[i],s[i])>EPS;f=max(h[i],s[i])< -EPS
                qpair.append(dict(**prefix,**{x:r[x] for x in ['board','route_id','version','tier','segment','z_um',
                    'geometry_sha256','monitor_sha256','eta','x_fraction','y_fraction','phase_X_deg','phase_Y_deg','projection_screen','finest_per_geometry']},
                    h_F_minus_E_db=float(h[i]),s_F_minus_E_db=float(s[i]),method_gap_db=float(abs(h[i]-s[i])),
                    E_lower=bool(e),F_lower=bool(f),opposite_to_pure=bool((e and pure_f) or (f and pure_e))))
            q.extend(qpair)
            for unique in [False,True]:
                sub=[r for r in qpair if r['projection_screen'] and (not unique or r['finest_per_geometry'])]
                if not sub:continue
                totals.append(dict(**prefix,finest_per_geometry=unique,measured_states=len(sub),
                       E_lower=sum(r['E_lower'] for r in sub),F_lower=sum(r['F_lower'] for r in sub),
                       opposite_to_pure=sum(r['opposite_to_pure'] for r in sub),min_h_db=min(r['h_F_minus_E_db'] for r in sub),
                       max_h_db=max(r['h_F_minus_E_db'] for r in sub),min_s_db=min(r['s_F_minus_E_db'] for r in sub),
                       max_s_db=max(r['s_F_minus_E_db'] for r in sub)))
    table(HZ/'projected.csv',q);table(HZ/'projected_summary.csv',totals)
def update(native,done):
    jobs={k:v for k,v in done.items() if k.startswith('bfit_pose_batch')}
    if not jobs:return
    sources=[Path(__file__),P/'pose_history.py',P/'pose_operator.py',P/'pose_extrema.py',Z/'plan.json',Z/'native/protocol.json']
    measured=[{k:r[k] for k in ('version','native_path','geometry_sha256','monitor_sha256','measurement_status')}
              for r in readq(B/'continuous_observations.csv') if r['scope']=='fund' and r['installed']=='True']
    mode=dict(sources={f.name:sha(f) for f in sources},observations=measured,jobs={k:v[1]['outputs'] for k,v in jobs.items()})
    idx=Z/'processed.json';science=B/'modal_pose.science.csv'
    if idx.is_file() and load(idx)==mode and science.exists() and (HZ/'projected_summary.csv').is_file():return
    mat,labels,src,sci=analyze(jobs);stations=actual_states()
    projected(mat,labels,src,stations)
    table(science,sci);save(idx,mode)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
