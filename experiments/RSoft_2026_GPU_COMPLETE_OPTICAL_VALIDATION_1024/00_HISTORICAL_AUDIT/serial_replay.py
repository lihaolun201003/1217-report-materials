"""Replay the extra serial proximity channels listed by the frozen drivers.
All signals are measured native scalar projections. Absolute receiver calibration is unavailable.
"""
from audit_common import *
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
import numpy as np
MOD=S/'10_crosstalk_validation/modal'
FEM=MOD/'femsim'
def mon(sub,h):
    root=RAW/sub;trace=root/'out.mon';ex=jread(root/'execution.json')
    assert ex['success']and ex['outputs']['out.mon']==h==sha(trace)
    assert sha(root/'design.ind')==ex['design_sha256']
    assert sha(root/'out.fld')==ex['outputs']['out.fld']
    a=np.loadtxt(trace,skiprows=5,ndmin=2)
    assert a.shape[1]==11 and np.all(np.diff(a[:,0])>0)and np.isfinite(a).all()
    return a,ex
def compare_pair(file,rows0):
    report=[]
    for t in rows0:
        hist=file=='xt_history'
        if hist:
            tags=['active','control'];paths=[t[u]for u in tags];hs=[t[u+'_mon_sha']for u in tags]
        else:
            tags=['on','off'];paths=[t[u+'_path']for u in tags];hs=[t[u+'_monitor_sha']for u in tags]
        (p,dp),(b,db)=[mon(x,h) for x,h in zip(paths,hs)]
        assert np.array_equal(p[:,0],b[:,0]);z=p[:,0];q=dp['data']
        if hist:
            anchor=b[0,[1,3,4]].sum();den=(anchor,anchor)
            positions=[('output',z[-1])];source=t['rid'];victim=t['neighbour'];role=t['role']
        else:
            assert all(d['outputs']['out.fld']==t[tag+'_field_sha']for d,tag in zip((dp,db),tags))
            den=(p[0,1],b[0,1]);source=t['source'];victim=t['victim'];role='true_facet'
            positions=[('common',q['peel_um']),*q.get('extra_stations',[]),('output',z[-1])]
        signals=[m[:,8:11].sum(axis=1)/i for m,i in zip((p,b),den)]
        live,blank=signals
        for station,s in positions:
            if not hist and t['location']!=station:continue
            i=np.searchsorted(z,s)
            use=z>z[-1]-25. if hist else (z>=s-25)&(z<=z[i])
            floor=max(np.max(blank[use]),np.ptp(live[use]))
            score=10*math.log10(live[i]/floor)if floor>0 and live[i]>0 else None
            legacy=asbool(t['conditionally_clear'if hist else'local_contrast_pass'])
            passed=score is not None and (score>=10 if hist else score>10)
            assert passed==legacy and abs(float(t['margin_db'])-score)<1.e-9
            for u,name in ((live,'active_norm'if hist else'active_power'),(blank,'control_norm'if hist else'blank_power')):
                assert abs(u[i]-float(t[name]))<1.e-14
            # An additional plane-variation term never lowers the historical floor.
            strict=max(floor,np.ptp(blank[use]))
            margin=10*math.log10(live[i]/strict)if strict>0 and live[i]>0 else None
            report.append(dict(queue=file,board=t.get('board','Z1778'),source=source,victim=victim,launch=role,tier=t['tier'],station=station,
                target_z_um=s,sampled_z_um=z[i],tail_samples=int(np.sum(use)),live_input_denominator=den[0],blank_input_denominator=den[1],
                normalized_signal=live[i],normalized_blank=blank[i],power_floor=floor,raw_margin_db=score,strict_margin_db=margin,
                legacy_pass=legacy,strict_margin_pass=margin is not None and margin>=10,old_full_pair_valid=t.get('full_pair_valid'),
                conditional_signal_db=10*math.log10(live[i]) if passed else None,
                status='PARTIALLY_VALIDATED' if passed else 'UNRESOLVED',absolute_receiver_xt_db=None,
                live_path=paths[0],blank_path=paths[1],live_sha256=hs[0],blank_sha256=hs[1],max_replay_margin_error_db=abs(float(t['margin_db'])-score)))
    return report
def fem_fields():
    ledger={r['case']:r for r in rows(S/'native_simulation_ledger.csv')if r['series']=='fem_sites'}
    inventory={r['case']:r for r in rows(FEM/'evidence/inventory.csv')}
    cases={r['case']:r for r in rows(FEM/'sections/conditional.csv')if r['case'].startswith('site_')}
    assert set(ledger)==set(cases)=={f'site_{n}_{t}'for n in (323,367)for t in ('C','M','W')}
    results=[]
    for k,entry in ledger.items():
        path=RAW/entry['attempt_dir'];ex=jread(path/'execution.json');meta=ex['data']
        ref=inventory[k];expected=cases[k]
        assert entry['attempt_dir']==ref['source_dir']
        assert ex['success']and ex['rc']==0 and sha(path/'design.ind')==ref['deck_sha256']==entry['design_sha256']
        assert sha(path/'out.nef')==ref['nef_sha256']==expected['nef_sha']
        neff=np.loadtxt(path/'out.nef')
        assert neff.shape==(12,3)and np.max(abs(neff[:,2]))<1.e-8
        local=[]
        for no,idx,imag in neff:
            parts={};hashes={}
            for comp in ('ex','ey','hx','hy','sz','ez','hz'):
                f=path/f'out_{comp}.m{int(no):02d}'
                h=sha(f);hashes[comp]=h
                assert ex['outputs'][f.name]==h
                if comp in ('ez','hz'):continue
                with f.open(encoding='ascii')as src:
                    next(src);next(src)
                    horiz=next(src).split();vertical=next(src).split()
                    nx=int(horiz[0]);ny=int(vertical[0]);assert (nx,ny)==(int(ref['nx']),int(ref['ny']))
                    assert abs(float(horiz[5])-idx)<1.e-8 and 'REAL_3D'in horiz[4]
                    vec=np.loadtxt(src).ravel()
                    assert vec.size==nx*ny and np.isfinite(vec).all()
                    parts[comp]=vec
            axial=parts['ex']*parts['hy']-parts['ey']*parts['hx']
            native=parts['sz']
            assert np.sum(axial)>0.
            err=np.linalg.norm(native-axial)/np.linalg.norm(native)
            power=abs(1.-native.sum()/axial.sum())
            assert max(err,power)<1e-4
            local.append(dict(case=k,board=expected['board'],source=expected['source'],victim=expected['victim'],tier=k.split('_')[-1],
                  n=int(no),neff=idx,imag_neff=imag,dx_um=meta['dx'],dy_um=meta['dy'],grid_um=meta['grid'],pad_um=meta['pad'],grid_nx=nx,grid_ny=ny,
                  sz_relative_l2=err,integrated_sz_relative_error=power,raw_axial_sum=axial.sum(),native_sz_sum=native.sum(),
                  pilot_unresolvable_fundamental=expected['unresolvable_fundamental'],status='PARTIALLY_VALIDATED',absolute_receiver_xt_db=None,
                  field_hashes=hashes,source_directory=entry['attempt_dir'],note='RSoft stored field convention Ex Hy minus Ey Hx. This comparison is dimensionless and does not set an absolute input scale.'))
        # The published four-mode transfer check concerns the higher-order subspace.
        results.extend(local)
    return results
def main():
    panels=[]
    for q,p,n in [('xt_history',MOD/'upstream_control.csv',11),('xt_1778',MOD/'port_1778/continuous_checks.csv',16),('xt_turnpair',MOD/'bent_neighbour/continuous_checks.csv',8)]:
        a=cread(p);assert len(a)==n
        panels.extend(compare_pair(q,a))
    assert len(panels)==35
    cwrite('source/serial_pair_observations_35.csv',panels)
    fields=fem_fields();assert len(fields)==72
    cwrite('source/serial_fem_flux_72.csv',fields)
    allgroups=defaultdict(list)
    for r in panels:
        if r['queue']!='xt_history':allgroups[r['queue'],r['station']].append(r)
    stability=[]
    for (q,station),lines in allgroups.items():
        d={r['tier']:r for r in lines}
        assert set(d)=={'C','M','W','F'}
        changes={u+'_'+v+'_db':10*math.log10(d[v]['normalized_signal']/d[u]['normalized_signal'])for u,v in [('C','M'),('M','W'),('M','F')]}
        complete=all(z['strict_margin_pass']for z in lines)
        passes=complete and max(map(abs,changes.values()))<=1.
        stability.append(dict(queue=q,station=station,all_above_10dB=complete,**changes,
                 status='PARTIALLY_VALIDATED'if passes else 'UNCONVERGED'if complete else'UNRESOLVED',
                 station_note='Local scalar receiving projection with full stored path through this cross-section only.'))
    cwrite('source/serial_station_changes.csv',stability)
    stats=dict(utc=utc(),native_sets_read=Counter(t['queue']for t in panels),status=Counter(t['status']for t in panels),
       local_margin_gate=Counter(t['queue']for t in panels if t['legacy_pass']),
       strict_margin_gate=Counter(t['queue']for t in panels if t['strict_margin_pass']),
       margin_max_error_db=max(t['max_replay_margin_error_db']for t in panels),receiver_station_gates=Counter(t['status']for t in stability),
       fem_sites=len(set(t['case']for t in fields)),fem_modes=len(fields),fem_components_hashed=7*len(fields),
       max_fem_flux_l2=max(t['sz_relative_l2']for t in fields),max_integrated_sz_relative_error=max(t['integrated_sz_relative_error']for t in fields),
       absolute_xt_qualified=0)
    jwrite('SERIAL_REPLAY.json',stats);print(stats)
if __name__=='__main__':main()
