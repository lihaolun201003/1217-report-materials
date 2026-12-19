"""Immutable, low-cost data snapshots and scheduled publication rendering.
Only fulfilled measurement conditions release a figure. All editions are retained.
"""
from aggregate import *
from prepare_migration import queue
from record import atomic
import shutil,json
def emit(root,tag,name,rows,style):
    q=root/('67_draw_'+tag+'.queue.jsonl')
    if q.is_file():return
    d=root/'figure_runs'/tag
    d.mkdir(exist_ok=True,parents=True)
    table(d/'source.csv',rows)
    save(d/'input.json',dict(tag=tag,base=name,style=style,table_sha256=sha(d/'source.csv'),
         source_records=len(rows),folder=root.name))
    expects=[name+'.'+k for k in ('pdf','svg','png')]+[name+'_preview.png',name+'_data.csv','verified.json']
    file='fig_propagation.py' if style in ('receiver','vector') else 'fig_research.py'
    if style in ('reference','model610'):file='fig_kbar.py'
    if style=='terminal':file='fig_suffix_v2.py'
    if style=='aperture':file='fig_aperture.py'
    if style=='modal_pose':file='fig_pose.py'
    if style=='prefix_phase':file='fig_prefix.py'
    if style=='straight_wrap':file='fig_drift.py'
    if style=='straight_wrap_v2':file='fig_drift_v2.py'
    if style=='incident_phase':file='fig_efmix.py'
    script=os.path.relpath(P/file,d)
    spec=dict(id='bfit_draw_'+tag,lane='post',cmd=['python','-B',script],cwd=d.relative_to(R).as_posix(),
       priority=13.092,threads=1,ram=475 if style=='native610' else 315,group='bfit_draw',limit=1,timeout=2400,expects=expects,deps=[])
    queue(q,[spec])
def publish(done):
    latest={};editions={P:[],B:[]}
    for key,(d,m) in done.items():
        if not key.startswith('bfit_draw_'):continue
        a=load(d/'input.json');out=load(d/'verified.json')
        assert sha(d/'verified.json')==m['outputs']['verified.json']
        assert sha(d/'input.json')==m['inputs']['input.json']==out['plan']
        assert a['table_sha256']==out['source_sha256'] and a['source_records']==out['rows']
        root=R/a['folder']
        assert root in (P,B)
        label=(root,a['base'])
        current=latest.get(label)
        if not current or a['source_records']>current[0]['source_records']:latest[label]=(a,d,m)
        editions[root].append(dict(id=key,figure=a['base'],edition=a['tag'],records=a['source_records'],
             source_sha=a['table_sha256'],path=d.relative_to(R).as_posix(),finished_epoch=m['end']))
    for (root,base),(a,d,m) in latest.items():
        location=root/'figures'
        location.mkdir(exist_ok=True)
        f=location/(base+'_publication.json')
        if f.exists() and load(f)['edition']==a['tag']:continue
        for name,h in m['outputs'].items():
            if not name.startswith(base):continue
            assert sha(d/name)==h
            atomic(location/name,lambda tmp:shutil.copyfile(d/name,tmp))
        save(f,dict(edition=a['tag'],records=a['source_records'],inputs=a['table_sha256'],registry=d.relative_to(R).as_posix(),
            hashes={k:v for k,v in m['outputs'].items() if k.startswith(base)}))
    for root,inventory in editions.items():
        if inventory:table(root/'figures'/'editions.csv',inventory)
def update(done):
    publish(done)
    straight=B/'cuda_step/straight'
    if not (B/'67_draw_wrap34.queue.jsonl').is_file() and (straight/'processed.json').exists():
        results=load(straight/'processed.json')
        if results['rows']==34 and results['checks']==8:
            sheets={p.relative_to(R).as_posix():sha(p) for p in straight.glob('*/fields.npz')}
            data=[dict(a,archive_sha=sheets[a['fields']]) for a in read(straight/'readings.csv')]
            assert len(data)==34
            emit(B,'wrap34','Fig_P6_reference_step',data,'straight_wrap')
    if (B/'figure_runs/wrap34/verified.json').exists() and not (B/'67_draw_wrap34b.queue.jsonl').is_file():
        data=[dict(r,part='step') for r in read(B/'figure_runs/wrap34/source.csv')]
        data.extend(dict(r,part='replay') for r in read(straight/'replay.csv'))
        if len(data)==36:emit(B,'wrap34b','Fig_P6_reference_step',data,'straight_wrap_v2')
    ef=readq(B/'native_equal_pose.csv')
    stage=[q for q in ef if q['grid']=='M' and q['pair'] in ['9b520a1faf1f','a73f055f7914']]
    if len(stage)==4:emit(B,'pilotEF','Fig_P6_EF_early',stage,'pilot')
    pose=[q for q in ef if q['grid']=='M']
    threshold=max((n for n in (4,10,25,50,75,93) if len(pose)>=2*n),default=None)
    if threshold:emit(B,'Mpose'+str(threshold),'Fig_P6_EF_population',pose,'population')
    routes=[q for q in readq(B/'direct_610.csv') if q['tier']=='M' and q['board'] in ('O0','O1','O2')]
    if len(routes)==3:emit(B,'direct610M','Fig_P6_610_continuous',routes,'native610')
    modal=B/'modal_pose'
    phase=modal/'native/phase'
    if (phase/'manifest.json').exists() and not (B/'67_draw_incidentY1M.queue.jsonl').is_file():
        manifest=load(phase/'manifest.json')
        data=[dict(r,part='measurement') for r in read(modal/'native/matches.csv') if r['grid']=='M']
        if len(data)==10 and all(flag(r['passes_readout']) for r in data):
            for src,part in [('curves','curve'),('intervals','interval')]:
                assert sha(phase/(src+'.csv'))==manifest['outputs'][src+'.csv']
                data.extend(dict(r,part=part) for r in read(phase/(src+'.csv')))
            emit(B,'incidentY1M','Fig_P6_incident_phase',data,'incident_phase')
    if len(readq(modal/'quality.csv'))==12 and not (B/'67_draw_modalPose93.queue.jsonl').is_file():
        panel=[dict(part='population',**v) for v in readq(modal/'summary.csv') if flag(v['local_only']) and
               flag(v['positive_height_only']) and (v['contrast']=='F-E' or float(v['eta'])==.01)]
        for pair in ('ed6a9b71b240','80703a2e93ce'):
            panel.append(dict(part='operator',pair=pair,matrix=(modal/'batch00/operators.npz').relative_to(R).as_posix(),
                matrix_sha=sha(modal/'batch00/operators.npz'),protocol=(modal/'plan.json').relative_to(R).as_posix(),protocol_sha=sha(modal/'plan.json')))
        panel.extend(dict(part='native_test',**v) for v in read(modal/'native/predictions.csv') if
                   v['launch']!='pure' and v['scope']=='fund' and v['method']=='h28w')
        if len(panel)==27:emit(B,'modalPose93','Fig_P6_modal_pose',panel,'modal_pose')
    ports=[]
    for source,tag in [('stages','stages'),('receiver_curves','curves'),('receiver_thresholds','thresholds'),('attribution','attribution')]:
        ports.extend(dict(table=tag,**q) for q in readq(B/f'direct_610_{source}.csv') if q['tier']=='M')
    if len(ports)==330:emit(B,'receiver610M','Fig_P6_610_receiver',ports,'receiver')
    vector=[dict(table='vector',**q) for q in readq(P/'vector_transport.csv') if q['axis'].endswith('oddY')]
    scalar=[dict(table='scalar',**q) for q in readq(P/'vector_scalar_phase.csv') if q['profile']=='ref_7w' and q['source_rid']=='421' and q['axis']=='Ey_oddY' and q['tier']=='F' and q['scalar_source'] in ('BeamPROP_2026','FFT_legacy')]
    if len(scalar)==2 and len(vector) in (24,48,64):
        emit(P,'beamvector'+str(len(vector)//8),'Fig_P5_vector_beat',vector+scalar,'vector')
    optical=[dict(table='anchor',**v) for v in readq(P/'kbar/anchored_comparison.csv')
             if v['source']=='BeamPROP_2020.03' or v['route_id']=='421']
    optical.extend(dict(table='rotation',**v) for v in readq(P/'kbar/rotation_check.csv'))
    optical.extend(dict(table='sem',**v) for v in readq(P/'kbar/sem_factorial.csv')
                   if v['name'] in ('118','209','421') and v['scope']=='fund')
    if len(optical)==24:emit(P,'kbar32','Fig_P5_kbar',optical,'reference')
    contrast=[q for q in readq(B/'direct_610_model_sensitivity.csv') if q['contrast']=='O2-O0']
    if len(contrast) in (38,40,42):emit(B,'model610_'+str(len(contrast)),'Fig_P6_610_models',contrast,'model610')
    if (B/'terminal_models/quality.csv').exists():
        terms=[]
        for group,fname in [('actual','historical_errors'),('phase','conditional'),('ranges','phase_ranges_610')]:
            for q in readq(B/'terminal_models'/(fname+'.csv')):
                if q['dim']!='32' or q['method']!='root':continue
                if group=='phase' and not (q['scope']=='fund' and q['history'] in ('MM','UU')):continue
                terms.append(dict(**q,table=group))
        if len(terms)==29:emit(B,'terminal32_v2','Fig_P6_terminal_fields',terms,'terminal')
    windows=B/'terminal_models/apertures'
    if (windows/'shapes.csv').exists():
        shapes={q['history']:q for q in read(windows/'shapes.csv') if q['n_basis']=='32' and q['case'].startswith('prior_')}
        aperture=[dict(v,**{field:shapes[v['history']][field] for field in
             ('field_array','array_sha','field_sha','complex_fidelity','phase_alignment_deg','outside_modes_share')})
             for v in read(windows/'historical.csv') if v['n_basis']=='32']
        if len(aperture)==7:emit(B,'aperture32','Fig_P6_aperture',aperture,'aperture')
    predictions=[q for q in readq(B/'matched_prediction_observations.csv') if flag(q['after_both_locks'])]
    newest=max((n for n in (7,10,14,18,21) if len(predictions)>=2*n),default=None)
    if newest:emit(B,'locked'+str(newest),'Fig_P6_frozen_predictors',predictions,'locked')
    pr=[q for q in readq(P/'O2_process_contrast.csv') if q['scope']=='fund']
    if len(pr) in (7,8,10):emit(P,'pressure'+str(len(pr)),'Fig_P5_process_sensitivity',pr,'pressure')
    if not (P/'67_draw_prefixF6.queue.jsonl').is_file():
        prefix=[dict(v,part='conditions') for v in readq(P/'kbar/prefix_summary.csv')]
        if len(prefix)==18:
            for rid in ('209','421'):
                ref=P/'phase'/rid/'phase_response.csv'
                fingerprint=sha(ref)
                assert fingerprint==load(ref.with_name('results.json'))['response_sha256']
                prefix.extend(dict(q,part='phase',route_id=rid,source_sha=fingerprint) for q in read(ref))
            if len(prefix)==740:emit(P,'prefixF6','Fig_P5_phase_correction',prefix,'prefix_phase')
if __name__=='__main__':
    from reduce import done
    update(done())
