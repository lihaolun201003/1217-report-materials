"""Independent per-channel audit of paired O2 and O0 process pressures.
The noise threshold is a reporting scale only. Recalculation does not certify fabrication tolerance.
"""
from aggregate import *
import csv,gzip,json,statistics
SCENARIOS={
 'width_minus':('core_side_um',6.75),'width_plus':('core_side_um',7.25),
 'contrast_minus':('core_index',1.506175),'contrast_plus':('core_index',1.506825),
 'lambda_minus':('wavelength_um',1.29),'lambda_plus':('wavelength_um',1.33),
 'pitch_minus':('board_height_scale',.98),'pitch_plus':('board_height_scale',1.02),
 'xy_minus':('in_plane_scale',.999),'xy_plus':('in_plane_scale',1.001)}
ROOT=P/'fabrication_pairs'
def budget():
    f=B/'frozen_route_budgets.csv'
    assert sha(f)==load(B/'source_locks.json')['budgets_sha256']
    return {(r['board'],r['scope'],int(r['route_id'])):r for r in read(f) if r['board'] in ('Z1778','O2')}
def submit():
    from prepare_migration import queue
    tasks=[]
    schedule=read(P/'process_schedule.csv')
    source={r['scenario']:r for r in schedule if r['board']=='O2'}
    old={r['scenario']:r for r in schedule if r['board']=='O0'}
    assert set(source)==set(old)==set(SCENARIOS)
    for tag in sorted({r['task'] for r in source.values()}):
        chosen=[k for k in SCENARIOS if source[k]['task']==tag]
        bases={r['task']:r['cwd'] for r in [source[chosen[0]],old[chosen[0]]]}
        d=ROOT/tag;d.mkdir(parents=True,exist_ok=True)
        plan=dict(id='bfit_pair_'+tag,scenarios=chosen,inputs=bases,
            geometry_budget_sha256=sha(B/'frozen_route_budgets.csv'),historical_worker=sha(V/'scripts/process_stress.py'))
        f=d/'input.json'
        if f.exists():assert load(f)==plan
        else:save(f,plan)
        tasks.append(dict(id=plan['id'],lane='post',cmd=['python','-B','../../process_pairs.py','--measure'],
           cwd=d.relative_to(R).as_posix(),expects=['paired.csv.gz','contrasts.csv','verified.json'],threads=1,ram=180,
           priority=7.1,deps=sorted(bases),group='process_pair_readback',limit=1,timeout=1800))
    assert len(tasks)==8
    queue(P/'63_process_pairs.queue.jsonl',tasks)
def run():
    import numpy as np
    work=Path.cwd().resolve();assert work.is_relative_to(ROOT)
    plan=load(work/'input.json');scenarios=plan['scenarios']
    assert plan['geometry_budget_sha256']==sha(B/'frozen_route_budgets.csv')
    assert plan['historical_worker']==sha(V/'scripts/process_stress.py')
    nom=budget();stats={};data={};provenance={};n=0
    for task,folder in plan['inputs'].items():
        d=R/folder
        rec=load(d/'verified.json');solver=load(d/'task.json')
        assert solver['state']=='COMPLETED' and task==solver['id']==rec['task']
        assert rec['routes_sha']==sha(d/'routes.csv.gz')==solver['outputs']['routes.csv.gz']
        assert rec['summary_sha']==sha(d/'summary.csv')==solver['outputs']['summary.csv']
        provenance[task]=rec['routes_sha']
        for q in read(d/'summary.csv'):
            if q['board'] in ('O0','Z1778','O2') and q['scenario'] in scenarios:stats[q['board'],q['scenario'],q['scope']]=q
        with gzip.open(d/'routes.csv.gz','rt',encoding='utf-8-sig',newline='') as f:
            rows=csv.DictReader(f)
            for q in rows:
                board=q['board'];scenario=q['scenario'];sc=q['scope']
                if board not in ('O0','Z1778','O2') or scenario not in scenarios:continue
                i=int(q['route_id']);key=(board,scenario,sc,i)
                base=nom['Z1778' if board=='O0' else board,sc,i]
                assert base['route_hash']==q['route_hash'] and abs(val(base,'total_db')-val(q,'nominal_v3_db'))<1e-10
                delta=sum(val(q,'change_'+term+'_db') for term in ('propagation','planar','vertical','spatial'))
                assert abs(delta-val(q,'change_M_db'))<1e-10
                assert abs(delta-val(q,'trial_M_db')+val(q,'control_M_db'))<1e-10
                assert abs(val(base,'total_db')+delta-val(q,'v3_plus_delta_db'))<1e-10
                assert key not in data
                data[key]=q;n+=1
    assert len(data)==len(scenarios)*3*2*1024
    out=[];echo_error=0.;summary_error=0.
    archive=work/'paired.csv.gz'
    with gzip.open(archive,'wt',encoding='utf-8-sig',newline='',compresslevel=4) as fp:
        writer=None
        for scenario in scenarios:
            for sc in SC:
                def series(board,k):return np.array([val(data[board,scenario,sc,i],k) for i in range(1,1025)])
                def fixed(board,k):
                    guide='Z1778' if board=='O0' else board
                    return np.array([val(nom[guide,sc,i],k) for i in range(1,1025)])
                a,b=[series(tag,'v3_plus_delta_db') for tag in ('O0','O2')]
                echo_error=max(echo_error,float(max(abs(a-series('Z1778','v3_plus_delta_db')))))
                a0,b0=[fixed(tag,'total_db') for tag in ('O0','O2')]
                d=b-a
                origin=stats['O2',scenario,sc]
                field,value=SCENARIOS[scenario]
                row=dict(scenario=scenario,variable=field,setting=value,scope=sc,N=1024,paired_old_output=origin['previously_reported'],
                    metric='v3 nominal + paired scalar M process delta',origin=plan['id'],eligible_as_native=False)
                for tag,s,w in [('O0',a,a0),('O2',b,b0)]:
                    vmax=int(s.argmax())+1;oldmax=int(w.argmax())+1
                    ref=stats[tag,scenario,sc];bw='Z1778' if tag=='O0' else tag
                    for key,v in [('mean',s.mean()),('p95',np.percentile(s,95)),('max',s.max())]:
                        summary_error=max(summary_error,float(abs(val(ref,'v3_plus_delta_'+key+'_db')-v)))
                    row.update({tag+'_mean_db':s.mean(),tag+'_p95_db':np.percentile(s,95),tag+'_maximum_db':s.max(),
                      tag+'_worst_route':vmax,tag+'_worst_route_nominal':oldmax,tag+'_nominal_max_db':w.max(),
                      tag+'_worst_nominal_unconverged_count':nom[bw,sc,vmax]['n_unconverged'],
                      tag+'_worst_trial_M_route':int(series(tag,'trial_M_db').argmax()+1),
                      tag+'_below_15mm_routes':ref['n_routes_below_15mm'],tag+'_min_radius_mm':ref['min_radius_mm']})
                row.update(mean_contrast_db=d.mean(),p95_contrast_db=np.percentile(b,95)-np.percentile(a,95),max_contrast_db=b.max()-a.max(),
                  baseline_mean_contrast_db=(b0-a0).mean(),baseline_max_contrast_db=b0.max()-a0.max(),
                  peak_ranking_reversed=bool((b.max()-a.max())*(b0.max()-a0.max())<0),
                  peak_gap_over005=bool(abs(b.max()-a.max())>EPS),
                  trial_M_max_contrast_db=series('O2','trial_M_db').max()-series('O0','trial_M_db').max(),
                  O2_minus_O0_at610_db=d[609],worst_paired_change_db=d.max(),worst_paired_change_route=int(d.argmax()+1),
                  largest_paired_improvement_db=d.min(),largest_paired_improvement_route=int(d.argmin()+1),
                  n_lower_over005=int(np.sum(d<-EPS)),n_within005=int(np.sum(abs(d)<=EPS)),n_higher_over005=int(np.sum(d>EPS)),
                  paired_p95_of_change_db=np.percentile(d,95),checked_identical_O0_Z1778=bool(np.max(abs(a-series('Z1778','v3_plus_delta_db')))<1.e-10))
                assert row['n_lower_over005']+row['n_within005']+row['n_higher_over005']==1024
                # A stress perturbation of the original, non-probabilistic per-route envelope.
                # This is not an error bound after a geometry/material change.
                shifts={t:series(t,'change_M_db') for t in ('O0','O2')}
                row.update(stress_shifted_opposing_lo_db=max(fixed('O2','lo_db')+shifts['O2'])-max(fixed('O0','hi_db')+shifts['O0']),
                  stress_shifted_opposing_hi_db=max(fixed('O2','hi_db')+shifts['O2'])-max(fixed('O0','lo_db')+shifts['O0']))
                out.append(row)
                for i in range(1,1025):
                    rec=dict(scenario=scenario,scope=sc,route_id=i,O0_scenario_db=a[i-1],O2_scenario_db=b[i-1],O2_minus_O0_db=d[i-1],
                      nominal_O2_minus_O0_db=b0[i-1]-a0[i-1],process_change_of_contrast_db=shifts['O2'][i-1]-shifts['O0'][i-1])
                    for tag in ('O0','O2'):
                        x=data[tag,scenario,sc,i]
                        for k in ('route_hash','below_15mm','min_radius_mm','change_propagation_db','change_planar_db','change_vertical_db','change_spatial_db','nominal_v3_db','control_M_db','trial_M_db'):
                            rec[tag+'_'+k]=x[k]
                    if writer is None:
                        writer=csv.DictWriter(fp,fieldnames=list(rec));writer.writeheader()
                    writer.writerow(rec)
    assert echo_error<1.e-10 and summary_error<1.e-8,(echo_error,summary_error)
    table(work/'contrasts.csv',out)
    save(work/'verified.json',dict(id=plan['id'],source_files=provenance,inputs=sha(work/'input.json'),N=n,
        n_pairs=len(scenarios)*2*1024,summary_max_abs_error=summary_error,O0_Z1778_max_abs_error=echo_error,
        pairs_sha256=sha(archive),summary_sha256=sha(work/'contrasts.csv')))
def aggregate(done):
    values=[];proof=[];claims=[]
    for k,(d,m) in done.items():
        if not k.startswith('bfit_pair_fab_'):continue
        v=load(d/'verified.json')
        assert v['id']==k and v['inputs']==m['inputs']['input.json'] and v['pairs_sha256']==m['outputs']['paired.csv.gz']
        assert v['summary_sha256']==sha(d/'contrasts.csv')==m['outputs']['contrasts.csv']
        for r in read(d/'contrasts.csv'):values.append(dict(**r,proof=(d/'verified.json').relative_to(R).as_posix(),
             route_detail=(d/'paired.csv.gz').relative_to(R).as_posix()))
        proof.append(dict(job=k,n=v['n_pairs'],max_abs_error=v['summary_max_abs_error'],alias_error=v['O0_Z1778_max_abs_error'],
            input_files=json.dumps(v['source_files']),comparison_sha256=v['pairs_sha256']))
        claims.append(dict(id=k,status='PARTIALLY_VALIDATED',reason='逐路核对 O2 与 O0 局部标量工艺变化的工程情景，未推断制造公差。',evidence=(d/'verified.json').relative_to(R).as_posix()))
    assert len(values)==len({(q['scenario'],q['scope']) for q in values})
    table(P/'O2_process_contrast.csv',sorted(values,key=lambda q:(q['scope'],list(SCENARIOS).index(q['scenario']))))
    table(P/'O2_process_verification.csv',proof)
    table(P/'fabrication_pairs.science.csv',claims)
if __name__=='__main__':
    if '--submit' in sys.argv:submit()
    elif '--measure' in sys.argv:run()
    else:
        from reduce import done
        aggregate(done())
