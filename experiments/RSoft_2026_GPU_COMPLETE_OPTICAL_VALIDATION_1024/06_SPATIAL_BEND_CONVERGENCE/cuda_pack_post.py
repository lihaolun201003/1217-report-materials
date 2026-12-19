"""Validate immutable split-step pair receipts and compare with matched 2026 and legacy readouts."""
from aggregate import *
from cuda_pack import D,verify,STEPS,FILES
from cuda_post import T,components,summarize,db
import numpy as np
def update(done):
    jobs={k:v for k,v in done.items() if k.startswith('bfit_cuda_pack_')}
    if not jobs:return
    state=D/'processed.json'
    mark=dict(jobs={k:m['outputs'] for k,(d,m) in jobs.items()},program=sha(Path(__file__)),
          kernel=sha(P/'cuda_bpm.py'),producer=sha(P/'cuda_pack.py'),summarize=sha(P/'cuda_post.py'),
          native=sha(T/'observations.csv'),protocol=sha(D/'protocol.json'))
    if state.is_file() and load(state)==mark and (D/'readings.csv').is_file():return
    refs=defaultdict(list)
    for q in read(T/'observations.csv'):
        if q['model']=='fixed' and q['grid']=='M':refs[q['geometry_sha'],q['seq_key'],q['scope']].append(q)
    ledger={(q['id'],q['arm']):q for q in read(D/'index.csv')}
    summary=[];sections=[];slopes=[];timing=[];science=[];cmp=[];arms=[]
    for k,(d,m) in sorted(jobs.items()):
        stamp=dict(id=k,task=m['outputs']['receipt.json'],source=mark['program'],kernel=mark['kernel'],summary=mark['summarize'])
        cache=D/'checked'/(k+'.json')
        if cache.is_file() and load(cache)['stamp']==stamp:
            item=load(cache);s=item['summary'];local=item['sections'];fits=item['slopes'];times=item['timing'];perarm=item['arms']
        else:
            f,z=verify(d,m)
            s=[];local=[];fits=[];perarm=[]
            for side,a in zip(STEPS,f['arms']):
                p=side+'_';arm=z['arms'][side];q=arm['definition'];row=ledger[k,side]
                assert row['label']==arm['label']==a['label']
                assert row['physical_key']==a['identity']==q['identity']
                assert a['native_case']==row['native_case']==sha(R/q['source']['native_dir']/'case.json')
                assert a['geometry']==row['geometry'] and a['sequence']==row['sequence']
                assert sha(R/q['source']['native_dir']/'design.ind')==q['source']['design_sha']
                assert a==load(d/(p+'arm.json'))
                dev=load(d/(p+'device.json'));result=load(d/(p+'answer.json'))
                assert dev['dtype']=='complex128' and dev['graph'] and not dev['tf32']
                assert dev['source']==mark['kernel'] and dev['definition']==sha(V/'scripts/field.py')
                assert dev['mode_sha']==a['mode_digest'] and dev['case']==a['label'] and dev['n']==192
                assert dev['dx']==.25 and dev['ds']==1. and dev['fractional_endpoints']
                identity=dict(id=k,arm=side,board=row['board'],route_id=row['route_id'],grid='M',cohort=row['cohort'],
                     geometry=a['geometry'],sequence=a['sequence'],native_id='bpm_whole_'+row['native_label'])
                path=d/(p+'trajectory.npz')
                with np.load(path,allow_pickle=False) as v:
                    assert v['field'].dtype==v['reference_field'].dtype==np.complex128
                    assert np.array_equal(v['sequence'],np.asarray(q['seq']))
                    assert abs(v['s_um'][-1]-a['end_z_um'])<1e-6
                    samples,trend,u=summarize(result,v['trace'],v['reference'],v['gauge_to_native'],q['seq'],identity)
                local.extend(samples);fits.extend(trend)
                for sc in SC:
                    loss=result[sc+'_db'];raw=db(result['sample'][sc]);ref=db(result['reference'][sc])
                    assert abs(loss-raw+ref)<1e-10
                    s.append(dict(**identity,scope=sc,excess_db=loss,propagation_db=result['propagation_db'],
                       total_db=loss+result['propagation_db'],device_raw_db=raw,ruler_db=ref,nominal_um=a['end_z_um'],
                       spatial_basis_overlap=a['minimum_overlap'],readout_screen=u['range_'+sc+'_db']<=EPS,
                       evidence=path.relative_to(R).as_posix(),trajectory_sha=sha(path),**u))
                perarm.append(dict(**identity,samples=a['samples'],paired_steps=a['paired_steps'],setup_s=a['setup_s'],
                      compute_s=a['compute_s'],event_s=a['event_s'],arm_s=a['clock_seconds'],basis_hits=a['setup_hits'],
                      max_growth=dev['max_sampled_gain'],projected_minus_window=dev['max_observed_guide_minus_window'],
                      kernel=dev['source'],source=dev['definition'],mode_digest=dev['mode_sha']))
            proc=m['elapsed'];event=sum(a['event_s'] for a in f['arms']);steps=sum(a['paired_steps'] for a in f['arms'])
            times=dict(id=k,A=f['arms'][0]['label'],B=f['arms'][1]['label'],process_s=proc,compute_s=event,
                overhead_s=proc-event,A_setup_s=f['arms'][0]['setup_s'],B_setup_s=f['arms'][1]['setup_s'],
                total_steps=steps,paired_steps_per_process_s=.5*steps/proc,paired_steps_per_event_s=.5*steps/event,
                host_rss_mib=m['max_rss_mib'],peak_pool_mib=f['peak_pool_mib'],peak_live_mib=f['peak_live_mib'],
                cached_basis_hits=f['basis_hits_added'],precision=f['actual_dtype'],device=dev['card'],cuda=dev['cuda_version'],
                pytorch=dev['torch'],start_epoch=m['start'],end_epoch=m['end'],receipt_sha=m['outputs']['receipt.json'])
            save(cache,dict(stamp=stamp,summary=s,sections=local,slopes=fits,timing=times,arms=perarm))
        for a in s:
            for r in refs.get((a['geometry'],a['sequence'],a['scope']),[]):
                cmp.append(dict(id=k,arm=a['arm'],board=a['board'],route_id=a['route_id'],scope=a['scope'],
                     native_release=r['version'],native_monitor=r['monitor_sha'],native_id=a['native_id'],
                     cuda_excess_db=a['excess_db'],native_excess_db=r['native_excess_db'],
                     z_rounding_um=a['nominal_um']-float(r['native_z_um']),cuda_readout=a['readout_screen'],native_readout=r['metering_ok'],
                     **components(a['excess_db']-float(r['native_excess_db']),a['device_raw_db']-float(r['raw_db']),
                       float(r['straight_db'])-a['ruler_db'],-float(r['normalization_db']))))
        summary.extend(s);sections.extend(local);slopes.extend(fits);timing.append(times);arms.extend(perarm)
        science.append(dict(id=k,status='PARTIALLY_VALIDATED' if all(q['readout_screen'] for q in s) else 'UNCONVERGED',
                           evidence=(d/'receipt.json').relative_to(R).as_posix(),
                           reason='独立标量复双精度传播及匹配直导，每个进程两条独立路线。逐臂出口是否稳定与绝对网格收敛分开。'))
    for tag,data in [('readings',summary),('timing',timing),('arms',arms),('sections',sections),('slopes',slopes),('native_comparison',cmp)]:
        if data:table(D/(tag+'.csv'),data)
    table(B/'cuda_pack.science.csv',science);save(state,mark)
if __name__=='__main__':
    from reduce import done
    update(done())
