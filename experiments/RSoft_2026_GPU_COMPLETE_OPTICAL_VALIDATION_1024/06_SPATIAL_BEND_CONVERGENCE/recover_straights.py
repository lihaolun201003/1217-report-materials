"""Recover denominators of frozen full-route predictors without refitting or propagating another device."""
from aggregate import *
import csv,gzip
D=V/'07_loss_model_fitting/propagator/full_route';Y=D/'variable_reference';T=B/'reference_audit'
def files():
    paths=[D/'model.json',D/'declaration.json',D/'locked_routes.csv',D/'path_predictions.csv.gz',Y/'model.json',Y/'lock.json',
           Y/'coherent_paths.csv.gz',Y/'predictions.csv',B/'frozen_route_budgets.csv',B/'locked_predictions_52.csv',
           WH/'whole/matched/predictions.csv',*[(S/'spectral/geometry'/(tag+'.json')) for tag in ('LIB','Z2177','Z2188')]]
    return {str(f):sha(f) for f in paths}
def submit():
    from prepare_migration import queue
    from prepare_kbar import frozen
    T.mkdir(exist_ok=True)
    assert load(D/'model.json')['sha']==sha(D/'path_predictions.csv.gz')
    assert load(Y/'model.json')['sha256']==sha(Y/'coherent_paths.csv.gz')
    frozen(T/'input.json',dict(files=files(),program=sha(Path(__file__)),tiers=['M','F','U'],
         goal='Split model minus native into raw through-route and matched ruler terms; recover each reference for both previously fixed predictors.',
         tolerance=1.e-8,limits='A reference difference is an observed correction term, not a bound on common bias.'))
    q=dict(id='bfit_ruler_recovery',lane='num',threads=1,priority=14.12,ram=420,timeout=1200,
         cwd=T.relative_to(R).as_posix(),cmd=['python','-B','../../06_SPATIAL_BEND_CONVERGENCE/recover_straights.py','run'],
         expects=['predictions.csv','sequences.csv','proof.json','direct.csv','calibration.csv'],deps=[])
    queue(B/'82_recover_straights.queue.jsonl',[q])
def compressed(path):
    with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
        return {x['seq_key']:x for x in csv.DictReader(f)}
def run():
    d=Path.cwd();assert d==T
    q=load(d/'input.json')
    assert q['program']==sha(Path(__file__)) and files()==q['files']
    for w in [load(D/'model.json')['model'],load(Y/'lock.json')['frozen_inputs']]:
        assert all(sha(V/p)==h for p,h in w.items())
    sys.path.insert(0,str(V/'scripts'))
    import numpy as np
    import sem
    from common import uid
    from sem_routes import recipe_sha
    from modal_proxy import compiled,calibrate
    from dynamic_comparator import K
    sem.CACHE=d/'scratch'
    tags=q['tiers'];cfg=load(Y/'model.json')
    cal=calibrate(tags);assert cal==cfg['calibration']
    engine,phase=compiled(cal,cfg['method']);engine.cache=False
    assert engine.work.is_relative_to(d)
    assert cfg['method']=='s24w' and all(x['level']=='s24w' for x in read(D/'locked_routes.csv'))
    budget=[r for r in read(B/'frozen_route_budgets.csv') if r['scope']=='fund']
    byhash={};needed={r['route_hash'] for r in budget}
    for tag in ('LIB','Z2177','Z2188'):
        z=load(S/'spectral/geometry'/(tag+'.json'));assert z['identity']==recipe_sha(tag)
        for u in z['entries']:
            h=u['route_hash']
            if h not in needed:continue
            assert uid(u['sequence'])==u['seq_key']
            if h in byhash:assert u['sequence']==byhash[h]['sequence']
            byhash[h]=u
    assert set(byhash)==needed
    tabledata=[];lengths={}
    for z in budget:
        e=byhash[z['route_hash']];s=e['seq_key']
        L=sum(u[0] for u in e['sequence'])
        assert abs(L-float(z['length_mm'])*1000)<.001
        if s in lengths:assert abs(lengths[s]-L)<1.e-8
        lengths[s]=L
        tabledata.append(dict(board=z['board'],route_id=z['route_id'],geometry_sha=z['route_hash'],seq_key=s,length_um=L))
    table(d/'sequences.csv',tabledata)
    frozen=compressed(D/'path_predictions.csv.gz');var=compressed(Y/'coherent_paths.csv.gz')
    assert len(frozen)==14782 and set(lengths)<=frozen.keys() and set(lengths)<=var.keys()
    seqs=sorted(lengths);z=np.asarray([lengths[k]+2*engine.c.lead for k in seqs])
    key,(a,b)=engine.transform(0.,0.);eigen,modes,inverse=engine.get(key)
    origin=engine.start;incident=abs(engine.modes@origin)**2
    assert abs(incident[0]-1)<1.e-8
    eta=incident[1:].sum()/incident.sum()
    coeff=inverse@origin[a];outgoing=engine.modes@modes[b,:]
    projector=outgoing*coeff[None,:]
    records=[];direct=[];calibration=[];replay=[];proof=[]
    # Batched diagonal straight propagation. A sparse subset also takes the full field path.
    verify=set(np.linspace(0,len(z)-1,19).astype(int))
    for t in tags:
        delta=2*np.pi/cal[t]['beat_um'];corr=float((K-.1*delta)/(K-eta*delta))
        w=phase[t](eigen)
        calibration.append(dict(grid=t,**cal[t],straight_incident_fraction=eta,correction=corr,K=K))
        for method,history in [('fixed',frozen),('variable',var)]:
            beta=w.copy()
            if method=='variable':beta.real*=corr
            assert beta.imag.min()>-2.e-12
            y=np.hstack([projector@np.exp(1j*beta[:,None]*z[None,i:i+256]) for i in range(0,len(z),256)])
            power=abs(y)**2
            for i in sorted(verify):
                field=(modes@(np.exp(1j*beta*z[i])*coeff))[b]
                v=engine.modes@field
                err=float(np.linalg.norm(y[:,i]-v));proof.append(err)
                assert err<q['tolerance']
                direct.append(dict(seq_key=seqs[i],method=method,tier=t,distance_um=z[i],max_vector_error=err,
                            reference_fund=abs(v[0])**2,reference_guided=float(np.linalg.norm(v)**2),window=np.linalg.norm(field)**2))
            for i,s in enumerate(seqs):
                r=history[s];ref0=float(power[0,i]);refg=float(power[:,i].sum())
                assert .997<ref0<=refg<=1.+1.e-8
                tableerr=abs(ref0-float(r[t+'_ref_fund'])) if method=='fixed' else None
                if tableerr is not None:replay.append(tableerr)
                records.append(dict(seq_key=s,model=method,grid=t,total_z_um=z[i],
                            fund_db=float(r[t+'_fund_db']),guided_db=float(r[t+'_guided_db']),
                            input_fund=float(incident[0]),input_guided=float(incident.sum()),ref_fund=ref0,ref_guided=refg,
                            fixed_archived_reference_error=tableerr))
    assert max(replay)<q['tolerance']
    check={(r['seq_key'],r['model'],r['grid']):r for r in records};errs=[]
    for r in read(B/'locked_predictions_52.csv'):
        v=check[r['seq_sha256'],r['model'],r['grid']]
        errs.extend(abs(v[sc+'_db']-float(r[sc+'_db'])) for sc in SC)
    for r in read(WH/'whole/matched/predictions.csv'):
        v=check[r['seq_key'],'variable',r['grid']]
        errs.extend(abs(v[sc+'_db']-float(r[sc+'_db'])) for sc in SC)
    assert max(errs)<q['tolerance']
    table(d/'direct.csv',direct);table(d/'calibration.csv',calibration);table(d/'predictions.csv',records)
    save(d/'proof.json',dict(program=q['program'],input_sha=sha(d/'input.json'),count=len(records),
          route_geometry_rows=len(tabledata),sequences=len(seqs),measurement='Recovered numerical straight only. Frozen device predictions conserved.',
          max_fixed_ruler_gap=max(replay),fixed_controls=len(replay),max_direct_gap=max(proof),direct_controls=len(proof),
          locked_prediction_controls=len(errs),max_prediction_change_db=max(errs),kernel=engine.events))
if __name__=='__main__':
    if 'run' in sys.argv:run()
    else:submit()
