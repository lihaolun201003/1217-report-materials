"""Audit native launch phase, controls, grid changes and straight-reference error contributions."""
from aggregate import *
from pose_modal_post import Z,audited,classify
from datetime import datetime
import hashlib
N=Z/'native'
def db(x,y=1):return -10*math.log10(float(x)/float(y))
def model_bank(done,p):
    import numpy as np
    result={};science=[];sources={}
    for n in [24,28,32]:
        k='bfit_pose_batch00' if n==28 else 'bfit_efm_refine_v2_'+str(n)
        if k not in done:continue
        d,m=done[k];conf=audited(k,d,m)
        if n==28:
            assert p['matrix']==m['outputs']['operators.npz']==conf['operator_sha']
            q=read(N/'predictions.csv')
        else:
            assert sha(P/'pose_refine_v2.py')==conf['code'] and conf['operator_sha']==m['outputs']['operators.npz']
            assert conf['protocol']==sha(N/'protocol.json')
            assert max(conf['max_linear_error'],conf['max_straight_defect'])<1.e-8
            q=read(d/'predictions.csv')
            science.append(dict(id=k,status='PARTIALLY_VALIDATED',evidence=(d/'predictions.csv').relative_to(R).as_posix(),
                                reason='两对同位姿局部器件，含相同复入射向量的直导对照。24/28/32 级间差单列。'))
        assert len(q)==20
        with np.load(d/'operators.npz',allow_pickle=False) as f:bank=dict(f)
        for a in q:
            pair,method,sc,t=a['pair'],a['method'],a['scope'],a['launch']
            x=np.asarray([complex(*v) for v in p['launch'][t]['vector']])
            assert a['input_sha']==p['launch'][t]['incident_sha256'] and int(method[1:3])==n
            sl=slice(0,1 if sc=='fund' else 3)
            row=dict(pair=pair,scope=sc,model=method[0],dim=n,launch=t,delta_db=float(a['F_minus_E_total_db']),
                     input_sha=a['input_sha'],matrix_sha=conf['operator_sha'])
            for arm in 'EF':
                T,U=bank['s'+pair+arm+'_'+method]
                initial=np.linalg.norm(x[sl])**2
                raw=db(np.linalg.norm(T[sl]@x)**2,initial);straight=db(np.linalg.norm(U[sl]@x)**2,initial)
                row.update({arm+'_raw_db':raw,arm+'_straight_db':straight,arm+'_total_db':float(a[arm+'_total_db'])})
            assert abs(row['delta_db']-row['F_total_db']+row['E_total_db'])<1.e-9
            row['delta_raw_db']=row['F_raw_db']-row['E_raw_db']
            row['delta_straight_db']=row['F_straight_db']-row['E_straight_db']
            row['delta_propagation_db']=row['delta_db']-row['delta_raw_db']+row['delta_straight_db']
            result[pair,t,sc,method[0],n]=row
    grid=[]
    for (pair,t,sc,mod,n),r in result.items():
        if n!=28:continue
        a,b=[result.get((pair,t,sc,mod,x)) for x in (24,32)]
        q=dict(pair=pair,scope=sc,launch=t,model=mod,level28_db=r['delta_db'])
        for dim,v in ((24,a),(32,b)):
            if v:q.update({'level'+str(dim)+'_db':v['delta_db'],'difference_'+str(dim)+'_minus_28_db':v['delta_db']-r['delta_db']})
        if a and b:
            delta=max(abs(v['delta_db']-r['delta_db']) for v in (a,b))
            q.update(max_adjacent_change_db=delta,sign_consistent=all(classify(v['delta_db'])==classify(r['delta_db']) for v in (a,b)),adjacent_screen=delta<=EPS)
        grid.append(q)
    table(N/'model_readings.csv',list(result.values()));table(N/'model_grid.csv',grid)
    if science:table(B/'efmix_refine.science.csv',science)
    return result
def validate(index,p):
    alljobs={};labels=load(Z/'plan.json')['labels']
    assert len(index)==24
    for t in p['launch'].values():assert sha(R/t['source'])==t['incident_sha256']
    for r in index:
        k,tag=r['id'],r['launch'];d=R/r['directory'];case=load(d/'case.json')
        assert k==case['id'] and r['protocol_sha']==sha(N/'protocol.json')==case['details']['protocol_sha']
        assert r['deck_sha']==sha(d/'design.ind')==case['design_sha256']
        assert r['input_sha']==sha(d/'incident.dat')==p['launch'][tag]['incident_sha256']
        raw=(d/'design.ind').read_bytes()
        assert raw.count(b'launch_file = incident.dat')==1
        assert r['unmodified_deck_sha']==hashlib.sha256(raw.replace(b'launch_file = incident.dat',b'launch_file = basis0.dat')).hexdigest()
        assert case['basis_sha256']==p['profiles']
        a,b,t=r['pair'],r['family'],r['grid']
        if b=='A':continue
        assert case['sequence']==labels[a]['arms'][b]['sequence']
        alljobs[k]=(a,b,t,tag,r['reference'],r['deck_sha'],r['input_sha'])
        pure=r['pure_job'];d2=B/'jobs'/pure[4:];v=load(d2/'case.json')
        assert v['id']==pure and v['settings']==case['settings'] and v['sequence']==case['sequence']
        assert v['design_sha256']==sha(d2/'design.ind')==r['unmodified_deck_sha']
        alljobs[pure]=(a,b,t,'pure',v['reference'],v['design_sha256'],p['launch']['pure']['incident_sha256'])
    assert len(alljobs)==30
    return alljobs
def inspect(jobs,obs,p):
    from verify_migration import readmon
    import numpy as np
    states=[];records={}
    for k,(pair,arm,grid,launch,ref,deck,input_hash) in jobs.items():
        if k not in obs or ref not in obs:continue
        a,b=obs[k],obs[ref];d=R/a['path'];rd=R/b['path']
        assert a['reference']==b['id']==ref and a['ref_path']==b['path']
        assert a['tier']==b['tier']==grid and a['input_sha256']==deck
        assert a['reference_sha256']==b['monitor_sha256']==sha(rd/'out.mon')
        assert a['monitor_sha256']==sha(d/'out.mon')
        case=load(d/'case.json');ruler=load(rd/'case.json')
        assert case['basis_sha256']==ruler['basis_sha256']==p['profiles']
        if launch!='pure':
            assert input_hash==a['incident_sha256']==b['incident_sha256']==sha(rd/'incident.dat')
            assert datetime.fromisoformat(p['created_utc']).timestamp()<float(a['begin_epoch'])
        else:assert input_hash==sha(d/'basis0.dat')==sha(rd/'basis0.dat')
        x=readmon(d/'out.mon');y=readmon(rd/'out.mon');n=int(a['ref_row'])
        assert n==len(x)-1 and np.array_equal(x[:,0],y[:n+1,0])
        assert np.max(abs(x[0,1:5]-y[0,1:5]))<1.e-6
        first=100.+sum0(case['sequence']);o=[]
        for target in (0.,100.,first):
            i=np.argmin(abs(x[:,0]-target));r=x[i]
            ph=(r[7]-r[5]+180)%360-180 if r[4]>1.e-7 else None
            phase_ref=(y[i,7]-y[i,5]+180)%360-180 if y[i,4]>1.e-7 else None
            o.append(dict(id=k,pair=pair,family=arm,grid=grid,launch=launch,request_um=target,z_um=r[0],first_bend_um=first,
                         p0=r[1],px=r[3],py=r[4],phase_Y_deg=ph,ref_py=y[i,4],ref_phase_Y_deg=phase_ref,
                         corresponding_ref_row=int(i),monitor_sha=a['monitor_sha256'],ruler_sha=b['monitor_sha256'],source_sha=input_hash))
        states.extend(o)
        for sc in SC:
            raw=db(a['end_'+sc],a['input_'+sc]);straight=db(a['ref_'+sc],b['input_'+sc])
            shift=db(a['input_'+sc],b['input_'+sc])
            excess=float(a[sc+'_db']);loss=float(a['propagation_db'])
            assert abs(raw-straight+shift-excess)<1.e-8
            assert abs(loss-float(a['length_mm'])*.005)<1.e-9
            q=dict(id=k,pair=pair,arm=arm,grid=grid,launch=launch,scope=sc,reference=ref,
                raw_db=raw,straight_db=straight,launch_difference_db=shift,excess_db=excess,
                propagation_db=loss,total_db=excess+loss,status=a['status'],ruler_status=b['status'],
                end_z_um=float(a['z_end_um']),ruler_row=n,lead_phase_Y_deg=o[1]['phase_Y_deg'],first_bend_phase_Y_deg=o[2]['phase_Y_deg'],
                incident_power_error=a.get('mixed_power_error'),incident_phase_error=a.get('mixed_phase_error_deg'),
                readout_range_db=float(a['monitor_shift_'+sc+'_db']),projection_error_db=abs(float(a['normalized_shape_'+sc+'_db'])),
                monitor_sha=a['monitor_sha256'],field_sha=a['field_sha256'],ruler_sha=b['monitor_sha256'],
                source_sha=input_hash,deck_sha=deck,protocol_sha=sha(N/'protocol.json'),evidence=a['evidence_path'])
            records[pair,grid,launch,sc,arm]=q
    if states:table(N/'launch_planes.csv',states)
    if records:table(N/'readings.csv',list(records.values()))
    return records
def sum0(seq):
    z=0.
    for L,x,y in seq:
        if abs(x)+abs(y)>1.e-14:return z
        z+=L
    raise ValueError('missing bend')
def pairall(data,models,p):
    out={};errors=[];mesh=[]
    pairs=sorted({(pair,t,tag,sc) for pair,t,tag,sc,arm in data})
    for pair,grid,t,sc in pairs:
        a,b=[data.get((pair,grid,t,sc,tag)) for tag in ('E','F')]
        if not a or not b:continue
        assert a['reference']==b['reference'] and a['source_sha']==b['source_sha']
        keys=('raw_db','straight_db','launch_difference_db','excess_db','propagation_db','total_db')
        q=dict(pair=pair,grid=grid,launch=t,scope=sc,E_task=a['id'],F_task=b['id'],ruler=a['reference'],
               E_total_db=a['total_db'],F_total_db=b['total_db'],**{'delta_'+k:b[k]-a[k] for k in keys},
               passes_readout=all(x[y]=='PARTIALLY_VALIDATED' for x in [a,b] for y in ['status','ruler_status']),
               readout_stress_db=sum(x['readout_range_db']+x['projection_error_db'] for x in (a,b)),
               source_sha=a['source_sha'],protocol_sha=a['protocol_sha'])
        value=q['delta_total_db'];q['rank_sign']=classify(value)
        q['survives_readout']=q['passes_readout'] and abs(value)>EPS+q['readout_stress_db']
        for m in ('h','s'):
            for n in (24,28,32):
                pred=models.get((pair,t,sc,m,n))
                if not pred:continue
                assert pred['input_sha']==a['source_sha']
                err=pred['delta_db']-value
                raw=pred['delta_raw_db']-q['delta_raw_db'];ruler=q['delta_straight_db']-pred['delta_straight_db']
                norm=-q['delta_launch_difference_db'];meter=pred['delta_propagation_db']-q['delta_propagation_db']
                assert max(abs(meter),abs(err-raw-ruler-norm-meter))<1.e-8
                errors.append(dict(pair=pair,grid=grid,launch=t,scope=sc,model=m,dim=n,model_delta_db=pred['delta_db'],
                    native_delta_db=value,model_minus_native_db=err,raw_contribution_db=raw,ruler_contribution_db=ruler,
                    normalization_db=norm,propagation_error_db=meter,reference_adjusted_residual_db=err-ruler,
                    reference_can_close_tolerance=abs(err)>EPS and abs(err-ruler)<=EPS,
                    within_005=abs(err)<=EPS,same_decision=classify(pred['delta_db'])==classify(value),
                    E_task=a['id'],F_task=b['id'],matrix_sha=pred['matrix_sha']))
                if n==28:
                    q[m+'_predicted_db']=pred['delta_db'];q[m+'_error_db']=err;q[m+'_ruler_error_db']=ruler
        q['both_sign_confirmed']=all(classify(q[m+'_predicted_db'])==classify(value)!=0 for m in ('h','s'))
        q['both_numeric_within_005']=all(abs(q[m+'_error_db'])<=p['model_to_native_difference_db'] for m in ('h','s'))
        out[pair,grid,t,sc]=q
    for (pair,grid,t,sc),q in out.items():
        pure=out.get((pair,grid,'pure',sc))
        if t!='pure' and pure:
            q.update(pure_delta_db=pure['delta_total_db'],delta_minus_pure_db=q['delta_total_db']-pure['delta_total_db'],
                     direct_reversal=bool(pure['rank_sign']*q['rank_sign']==-1 and all(v['passes_readout'] for v in [q,pure])),
                     survives_readout_reversal=bool(pure['rank_sign']*q['rank_sign']==-1 and all(v['survives_readout'] for v in [q,pure])))
        if grid!='M':continue
        z=dict(pair=pair,launch=t,scope=sc,M_db=q['delta_total_db'])
        r,u=[out.get((pair,g,t,sc)) for g in 'FU']
        if r:z.update(F_db=r['delta_total_db'],F_minus_M_db=r['delta_total_db']-q['delta_total_db'])
        if u:z.update(U_db=u['delta_total_db'])
        if r and u:
            z.update(U_minus_F_db=u['delta_total_db']-r['delta_total_db'])
            z['passes_readout']=all(x['passes_readout'] for x in [q,r,u])
            z['adjacent_screen']=z['passes_readout'] and max(abs(z['F_minus_M_db']),abs(z['U_minus_F_db']))<=EPS
            z['same_decision']=q['rank_sign']==r['rank_sign']==u['rank_sign']!=0
        mesh.append(z)
    if out:table(N/'matches.csv',list(out.values()))
    if errors:table(N/'error_components.csv',errors)
    if mesh:table(N/'grid_controls.csv',mesh)
def update(native,done):
    p=load(N/'protocol.json')
    assert sha(B/'prepare_efmix.py')==p['source'] and sha(Z/'plan.json')==p['parent']
    assert sha(N/'predictions.csv')==p['predictions_sha'] and sha(V/'scripts/postbeam.py')==p['projection']
    assert sha(B/'prepare_phase118.py')==p['coherent_sum']
    jobs=validate(read(N/'native_jobs.csv'),p)
    ids=set(jobs)|{z[4] for z in jobs.values()};obs={a['id']:a for a in native if a['id'] in ids}
    stamp=dict(code=sha(Path(__file__)),protocol=sha(N/'protocol.json'),jobs=sha(N/'native_jobs.csv'),
               observations={k:[v['monitor_sha256'],v['status'],sha(R/v['evidence_path'])] for k,v in obs.items()},
               grids={k:v[1]['outputs'] for k,v in done.items() if k.startswith('bfit_efm_refine_v2_') or k=='bfit_pose_batch00'})
    f=N/'processed.json'
    if f.is_file() and load(f)==stamp and (N/'model_grid.csv').exists():return
    models=model_bank(done,p);data=inspect(jobs,obs,p)
    pairall(data,models,p);save(f,stamp)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
