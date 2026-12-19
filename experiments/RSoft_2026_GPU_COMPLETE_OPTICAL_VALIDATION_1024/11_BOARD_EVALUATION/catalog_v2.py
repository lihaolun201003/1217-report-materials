"""Publish a frozen board catalogue in each run. Atomically advance the stable copy only after hash checks."""
from board_base import *
from collections import Counter,defaultdict
from functools import lru_cache
@lru_cache(maxsize=None)
def task(d):return jread(JOB/d/'task.json')
def ready(d):
    return (JOB/d/'task.json').exists() and task(d).get('state')=='COMPLETED'
def publish(release,structure,extensions):
    rows=[];files=[Path(__file__),HERE/'board_base.py'];seen=set()
    def add(s,kind,board,d,name,unit,scope,tier,note,status='PARTIALLY_VALIDATED'):
        record=task(d);p=JOB/d/name
        assert record['state']=='COMPLETED' and record['rc']==0 and p.is_file(),p
        path=p.relative_to(NEW).as_posix()
        h=sha(p)
        if name in record['outputs']:assert record['outputs'][name]==h,p
        assert path not in seen and len(h)==64
        seen.add(path)
        rows.append(dict(section=s,kind=kind,board=board,path=path,sha256=h,units=unit,scope=scope,tier=tier,
           status=status,absolute_valid=False,notes=note))
    summary=jread(JOB/release/'checks.json')
    overlay=summary['loss_snapshot']
    assert summary['boards']==11 and summary['all_directed']==11523072
    for d,names in [('loss_v3b',['board_identity.csv','component_usage.csv','component_map.csv.gz','v3_recomputed.csv']),
                    (overlay,['candidate_gate.csv','usage.csv','v4_budget.csv','v4_per_route.csv.gz'])]:
        for n in names:add('loss',n.split('.')[0],'all',d,n,'dB, mm, count','complete routes','engineering_additive',
               'Reconstructed additive budgets. Only qualified replacements enter. Scope and basis are separate.')
    for name in ('continuous_board.csv','continuous_routes.csv.gz','model_deltas.csv','model_sensitivity.csv'):
        add('real_structure',name.split('.')[0],'all','continuous',name,'dB, mm','complete isolated routes','continuous_scalar_history',
            'Isolated propagation and explicit crossing surcharge remain separate. Comparison with additive losses.')
    for d,n,m in [('targets','directed_14.csv','analytic nearest or straight'),('targets','routes_analytic.json','analytic primitives'),
                 ('targets','contact_spans.csv','candidate intervals'),('sections','events.csv','co-propagating compatible'),
                 ('sections','outside_domain.csv','out-of-scope or counter'),('sections','profiles.json','signed histories')]:
        add('real_geometry',n.split('.')[0],'priority' if d=='targets' else 'all',d,n,'mm, um, deg',m,'reconstructed_geometry',
             'Index by board and both route hashes. Check axial reference for every event.','COMPLETED')
    for h in (24,28,32):
        for n,u in [('incident.csv','relative power, rad, complex amplitude'),('states.npz','complex amplitude, um, rad/um'),
                    ('operators.csv','operator metadata, hashes'),('qualification.json','residuals, counts')]:
            add('mode_conversion',n.split('.')[0]+'_'+str(h),'priority' if h==32 else 'all',f'states{h}',n,u,
              'prefix and receiver suffix','scalar_transported_fields',
              'Local 0, X-odd, Y-odd ordered modes. h and s are scalar model variants. 100 um auxiliary leads.')
    for n in ('mode_transfer.npz','real_structure_corrections.csv','priority_corrections.csv','corrections_by_board.csv','checks.json'):
        add('real_structure',n.split('.')[0],'priority' if n.startswith('priority') else 'all',structure,n,
            'complex transfer' if n.endswith('npz') else 'dB, fraction, um, mm','IN-to-OUT single matching straight',
            'signed_sem_plus_scalar_history','True leads and tails compared with reset injection. No empirical offset or complete pair claim.')
    for d,fields,tier,scope in [('sem_kernel',['events.csv','pairs.csv','operators.npz','sensitivity_by_pair.csv'],'signed_scalar_sem','co-propagating only'),
          ('transfer28',['events.csv','pairs.csv','port_components.npz'],'green_scalar','co-propagating only'),
          ('counter_sem',['wrong_terminal.csv','operators.npz','longitudinal_controls.csv'],'signed_scalar_sem','IN to IN only'),
          ('reverse',['port_transfer.npz','reverse_predictions.csv'],'reverse_scalar_history','IN to IN only'),
          ('cluster_evolve',['couplings.csv','cluster_summary.csv','per_neighbour.csv','operators.npz'],'multiguide_theory','straight clusters'),
          ('angle_audit',['summary.csv','conditional_pairs.csv','per_site_sensitivity.csv'],'first_order_theory','skew closest regions')]:
        prior=d in ('reverse','counter_sem','angle_audit')
        for n in fields:
            add('interguide',d+'_'+n.split('.')[0],'O2' if d in ('reverse','counter_sem') else 'priority' if prior else 'all',
                d,n,'complex amplitude, um' if n.endswith('.npz') else 'dB, um, mm',scope,tier,
                'No unmeasured pair is zero. Counter direction maps towards the input. Skew results are diagnostic only.',
                'UNCONVERGED' if d=='angle_audit' else 'PARTIALLY_VALIDATED')
    for tag in BOARDS:
        add('directed_matrix','directed',tag,'matrix_'+tag,tag+'_directed.npz','linear power, um, bool, count',
          '1024x1024 row source, column receiver','separate_scopes',
          'Physical native entries are NaN. Separate partial local, theory, stress and validity arrays.','UNRESOLVED')
        add('real_geometry','classes',tag,'class_'+tag,'classes.npz','flags, um, deg','contact witness classification',
          'reconstructed_geometry','One deterministic nearest witness per directed pair. See layer and simultaneous-neighbour tables.','COMPLETED')
        if ready('sem_press_'+tag):
            add('stress','sem_stress',tag,'sem_press_'+tag,'stress.npz','linear power, bool, um','1024x1024 stress','sem_radial_stress',
               '100 um clamped tail. Lower and upper describe quadrature only. No physical bound.')
    for n in ('BOARD_COMPARISON.csv','BOARD_DELTAS.csv','CROSSTALK_COVERAGE.csv','PRIORITY_14.csv','TRADEOFF.csv','CO_STATISTICS.csv',
        'LOCAL_NATIVE.csv','LAYER_GROUPS.csv','PARALLEL_CLUSTERS.csv','SIMULTANEOUS.csv','ODD_THRESHOLDS.csv','RECEIVERS.csv.gz','PRESSURE.csv'):
        add('boards',n.split('.')[0],'all',release,n,'dB, count, linear power, fraction','board-level comparison',
          'separate_scopes','Loss and crosstalk evidence are separate. No absolute 1024-channel crosstalk established.',
          'UNRESOLVED' if n=='LOCAL_NATIVE.csv' else 'PARTIALLY_VALIDATED')
    if ready('sem_press_compare'):
        for n in ('SEM_PRESSURE.csv','all_receivers.csv','all_scenarios.csv','ranking_changes.csv'):
            add('stress',n.split('.')[0],'all','sem_press_compare',n,'dB, count, fraction','all boards','sem_radial_stress',
              'Separate Green and SEM radial conventions. No absolute physical ranking.')
    if ready('witness_geometry'):
        for n in ('geometry.csv','profile329.csv','profile406.csv','pair329.json','pair406.json'):
            add('real_geometry','pair_window_'+n.split('.')[0],'O2','witness_geometry',n,'um, deg, metric',
                '329 to 185 and 406 to 201','reconstructed_geometry',
                'Two projected contacts per witness, contiguous active interval. Source and receiver stationing independent.','COMPLETED')
    for d in sorted(p.name for n in (312,530) for p in JOB.glob(f'mix{n}_*_summary') if ready(p.name)):
        q=jread(JOB/d/'checks.json')
        tag=d.removeprefix('mix').removesuffix('_summary')
        src='530 to 666, actual entry then 6 mm' if tag.startswith('530') else '312 to 324, actual entry then 5.75 mm'
        for n in ('summary.csv','probes.csv','seams.csv','traces.npz'):
            add('real_structure',d+'_'+n.split('.')[0],'Z1778',d,n,'relative power, dB, um, complex field',
              src,'native_local_mixed_launch',
              'Paired active and blank, unmodified raw complex prefix. Nominal port not reached.',q['local_status'])
        det='projection'+tag
        if ready(det):
            for n in ('powers.csv','projections.csv'):
                add('mode_conversion',det+'_'+n.split('.')[0],'Z1778',det,n,'relative power, dB, um',
                    src,'native_local_matched_projection','Independent file check of launch normalization, monitor tilt and receiving basis.')
    for d in sorted(p.name for p in JOB.glob('ctrl*_post') if ready(p.name)):
        for n in ('decomposition.csv','input_normalization.csv','closure.csv','phase_interference.csv','Y_control.csv','control_fields.npz'):
            add('mode_conversion',d+'_'+n.split('.')[0],'Z1778',d,n,'complex amplitude, fraction, um, dB, deg',
                'native component controls at isolated source cutoff','native_local_mixed_decomposition',
                'Derived odd/Y signals are linear combinations. Residual contains radiation, truncation and basis errors.','UNRESOLVED')
    for d in sorted(p.name for p in JOB.glob('wit*_summary') if ready(p.name)):
        data,=cread(JOB/d/'pair.csv')
        src=data['source']+' to '+data['receiver']+' '+data['ray']
        for n in ('pair.csv','endpoints.csv','readout.csv','witnesses.csv','profiles.npz'):
            add('real_structure',d+'_'+n.split('.')[0],'O2',d,n,'relative power, dB, um, deg, complex field',
                src,'native_local_mixed_launch','Local paired native continuation only. Opposing physical direction reaches other input.',
                data['conditional_status'])
    for d in extensions:
        cfg=jread(JOB/d/'catalog_items.json')
        if d.startswith('near'):
            select=[v for v in cread(JOB/d/'sources.csv') if v['path'].endswith('/complex_states.npz')]
            assert select
            for v in select:
                p=PROJ/v['path'].removeprefix('PROJ/')
                rel=p.relative_to(JOB);dd=rel.parts[0]
                name=rel.relative_to(dd).as_posix()
                tag=dd.split('_')[-1] if len(rel.parts)==2 else p.parent.name
                assert tag in BOARDS
                add('mode_conversion','near_history_'+dd.split('_')[0],tag,dd,name,'um, complex amplitude, fraction',
                    'actual 100 um near samples at deterministic station per directed pair','scalar_transported_fields',
                    'Read launch and own_tail[receiver_tail_row0]. Reaction of other guides and full vector polarization excluded.')
                assert rows[-1]['sha256']==v['sha256']
        for r in cfg:
            add(r['section'],r['kind'],r['board'],d,r['name'],r['units'],r['scope'],r['tier'],r['notes'],r['status'])
    rows.sort(key=lambda r:(r['section'],r['kind'],r['board'],r['path']))
    cwrite('board_catalog.csv',rows);hash_csv=sha('board_catalog.csv')
    cwrite('sources.csv',manifest(files))
    info=dict(rows=len(rows),sections=dict(Counter(r['section'] for r in rows)),sha256=hash_csv,
              base_release=release,overlay=overlay,structure=structure,extensions=extensions,
              absolute_definition='absolute physical endpoint transfer. False for all local and engineering products.')
    jwrite('checks.json',info)
    cwrite(HERE/'board_catalog.csv',rows)
    assert sha(HERE/'board_catalog.csv')==hash_csv
    print(json.dumps(info,ensure_ascii=False))
if __name__=='__main__':publish(sys.argv[1],sys.argv[2],sys.argv[3:])
