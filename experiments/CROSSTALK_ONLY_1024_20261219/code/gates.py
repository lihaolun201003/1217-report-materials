"""Evidence-led acceptance. Values and source masks enter, never publisher asserts.
No inference from absence, no lower limit substitution and no floor subtraction."""
from paths_xt import *
import math
from dataclasses import dataclass,asdict
def num(x):
    try:return float(x) if np.isfinite(float(x)) else None
    except (TypeError,ValueError):return None
def le(x,v):return num(x) is not None and abs(float(x))<=v
def ge(x,v):return num(x) is not None and float(x)>=v
def good(x):return isinstance(x,(bool,np.bool_)) and bool(x)
def problems(tests):return '|'.join(k for k,passed in tests.items() if not good(passed))
def directional(r):
    """Three full cuts, pulse delivery and flux vs QR are assessed before grid comparison."""
    primary=dict(measured=num(r.get('center_db')) is not None,three_planes=r.get('n_planes')==3,launch=good(r.get('launch_ok')),
         reference=le(r.get('delivery_err_db'),.005),clearance=ge(r.get('clearance_min'),1e-12),
         matched_blank=ge(r.get('min_margin_db'),10),plane=le(r.get('span_db'),1),projection=le(r.get('max_fit_db'),1))
    adjacent=dict(**primary,prior_plane=good(r.get('coarse_local')),grid=le(r.get('mesh_max_db'),1))
    controls=dict(aperture=le(r.get('aperture_change_db'),1),late=le(r.get('late_max_db'),1),
         PML=le(r.get('pml_max_db'),1),origin=le(r.get('origin_max_db'),1),
         precision=le(r.get('precision_max_db'),1),reciprocal=le(r.get('reciprocity_max_db'),1),
         calibrated=good(r.get('calibrated')),incident=le(r.get('input_max_db'),.005),
         fit_absolute=good(r.get('absolute_projection_evidence')),energy=good(r.get('energy_closed')))
    full={**adjacent,**controls}
    return dict(plane_pass=not problems(primary),grid_pass=not problems(adjacent),
        qualified=not problems(full),reasons=problems(full),local_reasons=problems(primary),
        absolute_xt_db=r.get('center_db') if not problems(full) else None)
def certify_port(record):
    """Check an independent, complete end-to-end evidence record. A measurement
    at a section or at the other guide's input cannot qualify. No scaling to nominal."""
    r=record
    tests=dict(intended=r.get('terminals')=='IN_TO_OUT',whole=good(r.get('all_interactions')),
       direct=good(r.get('direction_verified')),calibration=good(r.get('calibration_pass')),
       excitation=good(r.get('launch_valid')),flux_closure=good(r.get('flux_closed')),
       input=ge(r.get('pin'),1e-30),output=ge(r.get('pout'),1e-300),floor=ge(r.get('min_margin_db'),10.),
       planes=ge(r.get('n_planes'),3) and le(r.get('plane_db'),1.),grid=le(r.get('grid_db'),1.),
       receiver=good(r.get('receiver_verified')),boundary=le(r.get('boundary_db'),1.),
       reference=le(r.get('reference_db'),.005),fit=le(r.get('fit_db'),1.),
       matched=good(r.get('matched_blank')),source_id=good(r.get('identity_verified')),
       model_ready=good(r.get('model_validated')) if r.get('layer')=='model' else good(r.get('native_log')))
    if r.get('solver')=='FullWAVE':
        tests.update(time=le(r.get('time_db'),1.),numerics=good(r.get('precision_pass')),
                     origin=le(r.get('coordinate_db'),1.),reciprocity=le(r.get('reciprocity_db'),1.))
    if r.get('solver')=='BeamPROP':tests.update(phase=good(r.get('phase_history_verified')),angular=good(r.get('angular_range_verified')))
    fail=problems(tests)
    return ((r['pout']/r['pin']) if not fail else None,fail)
def accept_pairs(data,board,layer,n=1024):
    P=np.full((n,n),np.nan)
    for r in data:
        if r.get('board')!=board or r.get('layer')!=layer:continue
        p,f=certify_port(r)
        if f:continue
        i=int(r['source'])-1;j=int(r['receiver'])-1
        require(0<=i<n and 0<=j<n and i!=j,'absolute key')
        require(np.isnan(P[i,j]) and np.isfinite(p) and p>0,'duplicate or invalid absolute pair')
        P[i,j]=p
    return P,np.isfinite(P)
def stats(P,mask,whole=False):
    """Columns are destinations. Never synthesize a destination with no covered source.
    Empty or incomplete full-board evidence has no reportable full-board metric."""
    n=len(P)
    require(P.shape==mask.shape==(n,n) and mask.dtype==bool and not np.diag(mask).any(),'matrix mask')
    ok=P[mask]
    require(np.all(np.isfinite(ok)) and np.all(ok>=0),'masked power')
    count=mask.sum(axis=0);valid=count>0;full=count==n-1
    z=dict(covered_pairs=int(mask.sum()),covered_receivers=int(valid.sum()),complete_receivers=int(full.sum()),
           complete=bool(full.all()))
    cols=['max_pair_db','source','receiver','max_rx_db','max_rx_id','leader','leader_share','mean_db','p95_db','p99_db',
          'mean_pair_db','p95_pair_db','p99_pair_db','aligned_peak_db','n_ge_m60','n_ge_m50','n_ge_m40','n_ge_m30']
    rx=np.full(n,np.nan);align=rx.copy()
    if (whole and not z['complete']) or not valid.any():
        z.update(dict.fromkeys(cols));return z,rx,align,count
    rx[valid]=np.sum(P,axis=0,where=mask)[valid]
    sq=np.sqrt(P,where=mask,out=np.zeros_like(P))
    align[valid]=np.square(np.sum(sq,axis=0)[valid])
    i,j=np.unravel_index(np.where(mask,P,-1.).argmax(),P.shape)
    best=int(np.nanargmax(rx));lead=int(np.where(mask[:,best],P[:,best],-1).argmax())
    sub=rx[valid]
    q95,q99=np.quantile(sub,[.95,.99],method='linear')
    p95,p99=np.quantile(ok,[.95,.99],method='linear')
    z.update(max_pair_db=db(P[i,j]),source=int(i+1),receiver=int(j+1),max_rx_db=db(rx[best]),max_rx_id=best+1,
             leader=lead+1,leader_share=P[lead,best]/rx[best] if rx[best]>0 else None,mean_db=db(sub.mean()),p95_db=db(q95),p99_db=db(q99),
             mean_pair_db=db(ok.mean()),p95_pair_db=db(p95),p99_pair_db=db(p99),aligned_peak_db=db(np.nanmax(align)))
    z.update({f'n_ge_m{q}':int((sub>=10**(-q/10)).sum()) for q in (60,50,40,30)})
    require(abs(np.sum(ok)-np.sum(sub))<=2e-11*np.sum(ok)+1e-290,'source-receiver balance')
    return z,rx,align,count
def tests():
    # Synthetic fixtures stay out of the database. Check both directions of each gate.
    v=dict(n_planes=3,launch_ok=True,delivery_err_db=.005,clearance_min=1,min_margin_db=10,span_db=1.,max_fit_db=1.,
        coarse_local=True,mesh_max_db=1.,aperture_change_db=1,late_max_db=1,pml_max_db=1,origin_max_db=1,precision_max_db=1,
        reciprocity_max_db=1,calibrated=True,input_max_db=.005,absolute_projection_evidence=True,energy_closed=True,center_db=-47.)
    require(directional(v)['absolute_xt_db']==-47.,'conditional unlock')
    for name,bad in [('center_db',None),('min_margin_db',9.99999),('span_db',1.0001),('launch_ok',False),('pml_max_db',None),('calibrated',False),('precision_max_db',float('nan'))]:
        require(not directional(dict(v,**{name:bad}))['qualified'],name)
    rec=dict(board='test',layer='native',terminals='IN_TO_OUT',all_interactions=True,direction_verified=True,calibration_pass=True,
            launch_valid=True,flux_closed=True,pin=1,pout=.01,min_margin_db=10,n_planes=3,plane_db=0,grid_db=0,receiver_verified=True,
            boundary_db=.3,reference_db=.004,fit_db=.09,matched_blank=True,identity_verified=True,native_log=True,source=2,receiver=1,solver='fixture')
    A,M=accept_pairs([rec],'test','native',3)
    require(M.sum()==1 and A[1,0]==.01,'positive')
    require(not accept_pairs([dict(rec,terminals='IN_TO_IN')],'test','native',3)[1].any(),'wrong port')
    u,r,_,_=stats(A,M);require(u['max_rx_id']==1 and np.isnan(r[1:]).all() and u['mean_db']==-20,'missing')
    require(stats(A,M,True)[0]['max_pair_db'] is None,'incomplete')
    P=np.array([[np.nan,.001,.001],[.01,np.nan,.002],[.01,.001,np.nan]])
    v,x,_,_=stats(P,np.isfinite(P),True)
    require(np.allclose(x,[.02,.002,.003]) and v['max_rx_id']==1 and abs(v['mean_db']-db(.025/3))<1e-9,'complete synthetic')
if __name__=='__main__':tests();print('evidence gates passed')
