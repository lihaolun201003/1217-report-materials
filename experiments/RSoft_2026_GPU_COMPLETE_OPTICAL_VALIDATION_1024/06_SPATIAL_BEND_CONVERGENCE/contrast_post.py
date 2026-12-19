"""Cancellation of unchanged isolated route losses, with every changed arm kept separately."""
from aggregate import *
from ruler_post import T
import gzip,csv,hashlib,statistics,itertools,sqlite3
D=B/'contrast_O1_O2';A=V/'11_loss_aware_milp'
EXPERIMENTS=('BeamPROP_M','CUDA_M')
MODELS=('v3','s24w','s28w','h24w','h28w','dynamic_M','dynamic_F','dynamic_U','fixed_M','fixed_F','fixed_U')
def total_transmission(x):return 10**(-x/10)
def verify(meta,plan,mapping):
    assert sha(D/'mapping.csv')==meta['mapping'] and sha(D/'plan.csv')==meta['plan']
    assert len(mapping)==1024 and len(plan)==24 and len({v['deck'] for v in plan.values()})==24
    for i,q in mapping.items():
        common=i not in meta['changed']
        assert flag(q['common'])==common
        assert all((q['O1_'+tag]==q['O2_'+tag])==common for tag in ('geometry','sequence','task','deck'))
        assert abs(float(q['O2_um'])-float(q['O1_um'])-float(q['dlength_um']))<1.e-8
        if common:
            assert not float(q['dlength_um'])
            continue
        for board in ('O1','O2'):
            arm=plan[board,i]
            assert arm['geometry']==q[board+'_geometry'] and arm['sequence']==q[board+'_sequence']
            assert arm['deck']==q[board+'_deck'] and arm['task_id']==q[board+'_task']
            assert arm['ruler']==meta['reference']
    assert abs(math.fsum(float(q['dlength_um'])*.000005 for q in mapping.values())/1024-meta['mean_propagation_delta_db'])<1.e-15
def differences(mapping,plan,meta):
    out=[];profile=[]
    for i in meta['changed']:
        d={};m={}
        for b in ('O1','O2'):
            a=plan[b,i];f=R/a['cwd']
            assert sha(f/'case.json')==a['case_sha'] and sha(f/'design.ind')==a['deck']
            m[b]=load(f/'case.json');d[b]=m[b]['sequence']
        assert m['O1']['basis_sha256']==m['O2']['basis_sha256'] and m['O1']['cmd']==m['O2']['cmd']
        assert all(m[b]['reference']==meta['reference'] for b in d)
        x,y=d['O2'],d['O1']
        same_n=len(x)==len(y);flat=i in meta['changed_unchanged_length']
        same_k=same_n and all(math.dist(v[1:],w[1:])<1.e-12 for v,w in zip(x,y))
        shift=[];bend=[];kx=[];ky=[]
        for ix,(v,w) in enumerate(itertools.zip_longest(x,y)):
            gap=v[0]-w[0] if v and w else None
            isstraight=bool(v and w and max(abs(k) for k in v[1:]+w[1:])<1.e-12)
            if gap is not None:
                (shift if isstraight else bend).append(abs(gap))
                kx.append(abs(v[1]-w[1]));ky.append(abs(v[2]-w[2]))
            out.append(dict(route_id=i,segment=ix,aligned_curvatures=same_k,both_straight=isstraight,
                    length_O2_um=v[0] if v else None,length_O1_um=w[0] if w else None,dlength_um=gap,
                    kx_O2=v[1] if v else None,kx_O1=w[1] if w else None,ky_O2=v[2] if v else None,ky_O1=w[2] if w else None))
        if flat:
            assert same_k and max(bend,default=0)<1.e-7 and abs(float(mapping[i]['dlength_um']))<1.e-7
        profile.append(dict(route_id=i,equal_length_straight_shift=flat,n_O2=len(x),n_O1=len(y),
              curvature_sequence_identical=same_k,max_abs_straight_shift_um=max(shift,default=None) if same_k else None,
              max_abs_arc_shift_um=max(bend,default=None) if same_k else None,
              max_component_abs_curvature_change=max(kx+ky,default=0.) if same_n else None,
              total_delta_length_um=mapping[i]['dlength_um'],propagation_delta_db=float(mapping[i]['dlength_um'])*.000005))
    table(D/'segments.csv',out);table(D/'changes.csv',profile)
def historical(mapping,plan,meta):
    prior=A/'continuous_per_route.csv.gz';f=D/'archive_check.json'
    source=dict(program=sha(Path(__file__)),prior_sha256=load(T/'conditions/replay.json')['source']['archive_sha'],
             plan=meta['plan'],mapping=meta['mapping'],curves=sha(A/'history_contrasts.csv'),
             predictions=load(T/'conditions/replay.json')['source']['prediction_sha'])
    if f.exists() and load(f)['source']==source and (D/'legacy_arms.csv').exists():return read(D/'legacy_arms.csv')
    assert sha(prior)==source['prior_sha256'] and sha(T/'predictions.csv')==source['predictions']
    differences(mapping,plan,meta)
    data={}
    with gzip.open(prior,'rt',encoding='utf-8-sig') as inp:
        for q in csv.DictReader(inp):
            b=q['board'];model=q['model']
            if b not in ('O1','O2') or model not in MODELS:continue
            i=int(q['route_id']);sc=q['scope'];k=b,i,sc,model
            assert k not in data and q['route_hash']==mapping[i][b+'_geometry']
            data[k]=float(q['model_db'])
    assert len(data)==32768
    pred={(q['seq_key'],q['grid']):q for q in read(T/'predictions.csv') if q['model']=='fixed'}
    for b,i,sc,g in itertools.product(('O1','O2'),mapping,SC,('M','F','U')):
        u=pred[mapping[i][b+'_sequence'],g]
        data[b,i,sc,'fixed_'+g]=float(u[sc+'_db'])+float(mapping[i][b+'_um'])*.000005
    previous={(r['model'],r['scope']):float(r['mean_difference_db']) for r in read(A/'history_contrasts.csv') if r['left']=='O2' and r['right']=='O1'}
    check=[];out=[]
    for model,sc in itertools.product(MODELS,SC):
        def contrast(i):return data['O2',i,sc,model]-data['O1',i,sc,model]
        delta=math.fsum(contrast(i) for i in mapping)/1024
        part=math.fsum(contrast(i) for i in meta['changed'])/1024
        unchanged=max(abs(contrast(i)) for i in mapping if i not in meta['changed'])
        assert abs(delta-part)<1.e-12 and unchanged<1.e-12
        arch=previous.get((model,sc))
        if not model.startswith('fixed'):assert arch is not None and abs(delta-arch)<1.e-12
        check.append(dict(model=model,scope=sc,full_mean_db=delta,changed_only_over_1024_db=part,
                original_mean_db=arch,max_shared_abs_db=unchanged,mean_identity_error_db=abs(delta-part)))
        for (b,i),a in plan.items():
            loss=data[b,i,sc,model]
            out.append(dict(board=b,route_id=i,scope=sc,method=model,geometry=a['geometry'],sequence=a['sequence'],
                total_db=loss,propagation_db=a['propagation_db'],excess_db=loss-float(a['propagation_db']),source='frozen_model'))
    table(D/'archive_identity.csv',check);table(D/'legacy_arms.csv',out)
    save(f,dict(source=source,n_total=len(data),model_scope_comparisons=len(check),
        max_shared_deviation_db=max(r['max_shared_abs_db'] for r in check),
        max_identity_gap_db=max(r['mean_identity_error_db'] for r in check)))
    return read(D/'legacy_arms.csv')
def load_data(n,meta,plan,states):
    raw={x['id']:x for x in n};lookup={q['geometry']:(k,q) for k,q in plan.items()}
    measured={};out=[]
    for z in read(T/'observations.csv'):
        if z['version']!='2026' or z['model']!='fixed' or z['grid']!='M':continue
        key=lookup.get(z['geometry_sha'])
        if not key:continue
        (b,i),q=key;sc=z['scope'];x=raw[q['task_id']]
        assert x['monitor_sha256']==z['monitor_sha'] and z['ruler_sha']==x['reference_sha256']==raw[meta['reference']]['monitor_sha256']
        assert z['seq_key']==q['sequence'] and x['input_sha256']==q['deck'] and x['reference']==meta['reference']
        assert states[q['task_id']]=='COMPLETED'
        assert abs(float(z['native_excess_db'])-val(x,sc+'_db'))<1.e-9
        assert abs(float(q['length_um'])-1000.*float(x['length_mm']))<1.e-6
        good=flag(z['metering_ok']);k=('BeamPROP_M',b,i,sc)
        assert k not in measured and good==comparable(x,sc)
        rawcorr=float(z['raw_db'])+float(z['normalization_db'])
        measured[k]=dict(excess_db=float(z['native_excess_db']),raw_input_adjusted_db=rawcorr,
             straight_db=float(z['straight_db']),readout_db=qual(x,sc),accepted=good,
             z_um=float(z['native_z_um']),monitor=z['monitor_sha'],ruler=z['ruler_sha'],
             source=x['evidence_path'],source_id=q['task_id'])
    for fname in ['cuda','cuda_pack']:
        for z in readq(B/fname/'readings.csv'):
            k=lookup.get(z['geometry'])
            if not k or z['grid']!='M':continue
            (b,i),q=k;sc=z['scope'];task=('CUDA_M',b,i,sc)
            assert task not in measured and z['sequence']==q['sequence']
            measured[task]=dict(excess_db=float(z['excess_db']),raw_input_adjusted_db=float(z['device_raw_db']),
                straight_db=float(z['ruler_db']),readout_db=float(z['range_'+sc+'_db']),accepted=flag(z['readout_screen']),
                z_um=float(z['nominal_um']),monitor=z['trajectory_sha'],ruler=z['trajectory_sha'],source=z['evidence'],source_id=z['id'])
    for ((b,i),q),sc,method in itertools.product(plan.items(),SC,EXPERIMENTS):
        row=dict(board=b,route_id=i,scope=sc,method=method,geometry=q['geometry'],sequence=q['sequence'],
           reference=q['ruler'] if method=='BeamPROP_M' else 'paired_equal_arclength',
           propagation_db=float(q['propagation_db']),excess_db=None,total_db=None,source=None)
        k=(method,b,i,sc)
        if k in measured:
            h=measured[k];row.update(h)
            assert abs(h['raw_input_adjusted_db']-h['straight_db']-h['excess_db'])<1.e-8
            row.update(total_db=row['propagation_db']+h['excess_db'],z_minus_nominal_um=h['z_um']-float(q['length_um'])-200.)
        out.append(row)
    return out
def pair_rows(arms,meta):
    by={(r['method'],r['board'],int(r['route_id']),r['scope']):r for r in arms}
    assert len(by)==len(arms)
    out=[]
    for method,sc,i in itertools.product(MODELS+EXPERIMENTS,SC,meta['changed']):
        v=by[method,'O2',i,sc];w=by[method,'O1',i,sc]
        flag_raw=method in EXPERIMENTS
        a=dict(method=method,scope=sc,route_id=i,straight_redistribution=i in meta['changed_unchanged_length'],
               paired=v['total_db'] is not None and w['total_db'] is not None,
               arms=int(v['total_db'] is not None)+int(w['total_db'] is not None),measured=flag_raw,
               total_O2_db=v['total_db'],total_O1_db=w['total_db'],
               propagation_delta_db=float(v['propagation_db'])-float(w['propagation_db']),
               source_O2=v['source'],source_O1=w['source'])
        if a['paired']:
            delta=float(v['total_db'])-float(w['total_db']);excess=float(v['excess_db'])-float(w['excess_db'])
            assert abs(excess+a['propagation_delta_db']-delta)<1.e-12
            a.update(delta_db=delta,excess_delta_db=excess,board_mean_contribution_db=delta/1024,
                   transmission_delta=total_transmission(float(v['total_db']))-total_transmission(float(w['total_db'])))
            if flag_raw:
                gap=v['readout_db']+w['readout_db']
                a.update(raw_delta_db=v['raw_input_adjusted_db']-w['raw_input_adjusted_db'],
                    ruler_delta_db=v['straight_db']-w['straight_db'],metering_sum_db=gap,
                    both_arms_pass=v['accepted'] and w['accepted'],sign_outside_metering=abs(delta)>gap)
                assert abs(a['raw_delta_db']-a['ruler_delta_db']-excess)<1.e-8
            if method=='v3' and a['straight_redistribution']:assert abs(delta)<1.e-10
        out.append(a)
    return out
def metrics(pairs,meta):
    summary=[];comparisons=[]
    by={(r['method'],r['scope'],r['route_id']):r for r in pairs}
    for method,sc in itertools.product(MODELS+EXPERIMENTS,SC):
        raw=method in EXPERIMENTS
        items=[by[method,sc,i] for i in meta['changed']]
        ready=[q for q in items if q['paired']];passed=[q for q in ready if q.get('both_arms_pass')]
        x=dict(method=method,scope=sc,evidence='native_2026' if method=='BeamPROP_M' else 'independent_cuda' if method=='CUDA_M' else 'historical_model',
           ready_pairs=len(ready),received_arms=sum(q['arms'] for q in items),accepted_pairs=len(passed) if raw else None,
           missing_pairs=' '.join(str(v['route_id']) for v in items if not v['paired']),denominator=1024,
           common_geometry_count=1012,propagation_delta_db=meta['mean_propagation_delta_db'],
           complete_changed_pairs=len(ready)==12,all_metering_ok=len(passed)==12 if raw else None,
           status='MODEL_ONLY' if not raw else 'PENDING' if len(ready)<12 else 'PARTIALLY_VALIDATED' if len(passed)==12 else 'UNCONVERGED')
        if len(ready)==12:
            changes=[q['delta_db'] for q in ready];net=math.fsum(changes);magnitude=math.fsum(map(abs,changes))
            mean=net/1024
            same=math.fsum(q['delta_db'] for q in ready if q['straight_redistribution'])
            x.update(mean_delta_db=mean,mean_excess_delta_db=mean-meta['mean_propagation_delta_db'],changed_only_mean_db=net/12,
                 mean_linear_transmission_delta=math.fsum(v['transmission_delta'] for v in ready)/1024,
                 straight_redistribution_contribution_db=same/1024,remaining_contribution_db=(net-same)/1024,
                 n_increase=sum(v>1.e-10 for v in changes),n_decrease=sum(v< -1.e-10 for v in changes),
                 cancellation_fraction=1-abs(net)/magnitude if magnitude>0 else 0,
                 positive_contribution_db=math.fsum(max(t,0.) for t in changes)/1024,
                 negative_contribution_db=math.fsum(min(t,0.) for t in changes)/1024,
                 uniform_arm_shift_to_tie_db=abs(net)/24,scope_stress_005_db=24*EPS/1024,
                 at_005_min_db=mean-24*EPS/1024,at_005_max_db=mean+24*EPS/1024,
                 influential_if_omitted=' '.join(str(v['route_id']) for v in ready if (net-v['delta_db'])*net<=0),
                 largest_positive_route=max(ready,key=lambda v:v['delta_db'])['route_id'],
                 largest_negative_route=min(ready,key=lambda v:v['delta_db'])['route_id'])
            if raw:
                x.update(readout_variation_aggregate_db=math.fsum(z['metering_sum_db'] for z in ready)/1024,
                      mean_ruler_delta_db=math.fsum(v['ruler_delta_db'] for v in ready)/1024)
        summary.append(x)
        if method=='BeamPROP_M':continue
        for q in ready:
            v=by['BeamPROP_M',sc,q['route_id']]
            if not v['paired']:continue
            gap=q['delta_db']-v['delta_db']
            comparisons.append(dict(method=method,scope=sc,route_id=q['route_id'],native_delta_db=v['delta_db'],
                   model_delta_db=q['delta_db'],model_minus_native_db=gap,native_metering=v['both_arms_pass'],
                   independent_metering=q.get('both_arms_pass'),delta_within_005=abs(gap)<=EPS,
                   ruler_term_db=v['ruler_delta_db']-q['ruler_delta_db'] if method=='CUDA_M' else None))
    return summary,comparisons
def update(n):
    if not (D/'protocol.json').exists() or not (T/'conditions/replay.json').exists():return
    meta=load(D/'protocol.json');mapping={int(q['route_id']):q for q in read(D/'mapping.csv')}
    plan={(q['board'],int(q['route_id'])):q for q in read(D/'plan.csv')}
    verify(meta,plan,mapping)
    with sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').as_uri()+'?mode=ro',uri=True,timeout=10) as db:
        states=dict(db.execute("select id,state from jobs where id glob 'bpm_whole_*' or id glob 'bfit_cuda_*'"))
    pairs={(q['board'],int(q['route_id'])):q['id'] for q in readq(B/'cuda_pack/index.csv')}
    status=[]
    for (b,i),v in plan.items():
        cuda=pairs.get((b,i),'bfit_cuda_route_'+b+'_'+str(i)+'_M')
        status.append(dict(board=b,route_id=i,native_id=v['task_id'],cuda_id=cuda,
            native_state=states.get(v['task_id'],'UNREGISTERED'),cuda_state=states.get(cuda,'STAGED')))
    table(D/'states.csv',status)
    key=dict(script=sha(Path(__file__)),protocol=sha(D/'protocol.json'),observations=sha(T/'observations.csv'),
             independent={d:sha(B/d/'readings.csv') for d in ['cuda','cuda_pack'] if (B/d/'readings.csv').is_file()})
    file=D/'processed.json'
    if file.exists() and load(file)['source']==key and (D/'summary.csv').exists():return
    old=historical(mapping,plan,meta);arms=load_data(n,meta,plan,states)
    coupled=pair_rows(old+arms,meta);summary,comparisons=metrics(coupled,meta)
    table(D/'measured_arms.csv',arms);table(D/'pairs.csv',coupled);table(D/'summary.csv',summary)
    if comparisons:table(D/'comparison.csv',comparisons)
    save(file,dict(source=key,paired_records=len(coupled),changed=len(meta['changed']),common=meta['unchanged'],
          assumptions=['Add signed O2 minus O1 arm differences and divide by 1024. Arithmetic mean dB and linear transmission differences are separate observables.',
          'All 12 changed pairs must have measurements before a mean is reported. Inspect all_metering_ok before using it.',
          'No estimate of absolute board maxima, inter-guide coupling or grid convergence follows from this cancellation.',
          'A uniform residual between minus and plus 0.005 dB is a stress assumption for each changed arm. It is not a confidence interval.']))
if __name__=='__main__':update(native())
