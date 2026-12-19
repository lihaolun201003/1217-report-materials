"""Empirical pre-bend modal states from closed native through-route monitors only."""
from aggregate import *
import hashlib,json,cmath
Z=B/'modal_pose'
HZ=Z/'history'
def origin(a):
    if a['version']=='2026':
        d=R/a['native_path'];f=d/'case.json';cfg=load(f)
        assert sha(d/'design.ind')==cfg['design_sha256']
    else:
        assert a['version']=='2020.03'
        d=S/a['native_path'];f=d.parent/'input.json';cfg=load(f)
        assert sha(d/'design.ind')==load(d/'execution.json')['design_sha256']
    return d,f,cfg
def extract(a,profiles):
    from verify_migration import readmon
    import numpy as np
    d,f,cfg=origin(a)
    p=d/'out.mon';assert sha(p)==a['monitor_sha256']
    assert all(sha(d/k)==v for k,v in profiles.items())
    h=readmon(p);assert h.shape[1]==8 and h[0,0]==0
    dz=float(cfg['settings']['dz'])
    seq=cfg['sequence'];lead=cfg['settings'].get('lead',100.)
    assert lead==100 and abs(float(a['length_mm'])*1000-sum(v[0] for v in seq))<.001
    result=[];had_bend=False;straight=0;edge=lead
    for i,(L,x,y) in enumerate(seq):
        bent=math.hypot(x,y)>1e-14
        if bent and straight>=101 and had_bend:
            target=math.floor(edge-100)
            k=int(np.searchsorted(h[:,0],target-1e-8))
            if k>0 and abs(h[k-1,0]-target)<abs(h[k,0]-target):k-=1
            z,p0,pw,px,py,arg0,argx,argy=map(float,h[k])
            assert abs(z-target)<=dz/2+1e-6 and edge-straight<=z<edge
            pg=p0+px+py
            assert min(p0,pw,pg)>0 and min(px,py)>=0
            phx=(argx-arg0+180)%360-180;phy=(argy-arg0+180)%360-180
            X=math.sqrt(px/pg)*cmath.exp(1j*math.radians(phx))
            Y=math.sqrt(py/pg)*cmath.exp(1j*math.radians(phy))
            F=math.sqrt(p0/pg);eta=(px+py)/pg
            metric=lambda sign:math.sqrt(max(0,1-abs(F*math.sqrt(.99)-sign*.1j*Y)**2))
            raw={k:a[k] for k in ('board','route_id','tier','version','geometry_sha256','native_path','monitor_sha256','measurement_status')}
            result.append(dict(**raw,input_sha=sha(f),deck_sha=sha(d/'design.ind'),segment=i,
                **{'basis'+str(ik)+'_sha':profiles['basis'+str(ik)+'.dat'] for ik in range(3)},
                next_kx_per_um=x,next_ky_per_um=y,prior_straight_um=straight,edge_um=edge,request_um=target,z_um=z,
                lead_um=edge-z,lead_delta_um=(edge-z)-100,monitor_row_zero_based=k,
                fund=p0,window=pw,oddX=px,oddY=py,guided=pg,omitted_ratio=(pw-pg)/pw,
                projection_screen=abs(pw-pg)/pw<=.0005,
                eta=eta,x_fraction=px/pg,y_fraction=py/pg,Y_within_odd=py/(px+py) if px+py>0 else None,
                fund_normalized=F,X_real=X.real,X_imag=X.imag,Y_real=Y.real,Y_imag=Y.imag,
                phase_X_deg=phx if px/pg>=1e-6 else None,phase_Y_deg=phy if py/pg>=1e-6 else None,
                distance_minus=metric(-1),distance_plus=metric(+1)))
        if bent:had_bend=True;straight=0
        else:straight+=L
        edge+=L
    return result
def actual_states():
    cache=HZ/'cache';cache.mkdir(parents=True,exist_ok=True)
    profiles=load(Z/'native/protocol.json')['profiles']
    src=readq(B/'continuous_observations.csv')
    eligible=[a for a in src if a['scope']=='fund' and a['installed']=='True']
    out=[];files=[]
    for a in eligible:
        k=hashlib.sha256(json.dumps([sha(Path(__file__)),a['version'],a['native_path'],a['monitor_sha256'],profiles],sort_keys=True).encode()).hexdigest()
        c=cache/(k+'.json')
        if not c.exists():save(c,extract(a,profiles))
        q=load(c)
        for r in q:
            assert r['monitor_sha256']==a['monitor_sha256']
            r['measurement_status']=a['measurement_status']
        out.extend(q)
        files.append(dict(**{w:a[w] for w in ['board','route_id','tier','version','geometry_sha256','native_path','monitor_sha256']},
             eligible_stations=len(q),cache=c.relative_to(R).as_posix(),cache_sha=sha(c)))
    # Tier preference for descriptive summaries only. Keep every state for sensitivity checks.
    keeper={}
    for r in out:
        k=(r['geometry_sha256'],r['segment'])
        old=keeper.get(k)
        rank=lambda z:(GRID.index(z['tier']),z['version']=='2026')
        if old is None or rank(r)>rank(old):keeper[k]=r
    for r in out:r['finest_per_geometry']=keeper[(r['geometry_sha256'],r['segment'])] is r
    table(HZ/'routes.csv',files);table(HZ/'stations.csv',out)
    summary=[];nearest=[]
    for label,subset in [('all',out),('finest_per_geometry',list(keeper.values()))]:
        for clean in [False,True]:
            q=[r for r in subset if not clean or r['projection_screen']]
            if not q:continue
            tags=dict(cohort=label,omission_screen=clean,route_observations=len(set((r['version'],r['native_path']) for r in q)),
                      unique_geometries=len(set(r['geometry_sha256'] for r in q)),stations=len(q))
            for m in ['eta','x_fraction','y_fraction']:
                vec=sorted(r[m] for r in q)
                import statistics
                for t in [.001,.005,.01,.02,.05]:
                    summary.append(dict(**tags,metric=m,min=vec[0],median=statistics.median(vec),max=vec[-1],
                        threshold=t,at_least=sum(x>=t for x in vec),within_empirical_range=vec[0]<=t<=vec[-1]))
            for trial in ['minus','plus']:
                best=min(q,key=lambda r:r['distance_'+trial])
                nearest.append(dict(**tags,trial=trial,distance=best['distance_'+trial],**best))
    table(HZ/'range.csv',summary);table(HZ/'nearest.csv',nearest)
    return out
if __name__=='__main__':
    print(len(actual_states()))
