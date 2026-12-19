"""Rebuild the original queue membership without importing historical runners or writing old state.
Separate deck, execution and scientific identities. Recreate the three unusual protocols by byte checks.
The manifests are *inputs only*, never process launch instructions for an old solver.
"""
from audit_common import *
Q=RAW/'queues'
E=S/'evidence'
NORMAL={'beam_mode','extremes','oriented','matched_history'}
Y=S/'05_numerical_convergence/symmetry'
EDGES=S/'06_physical_mechanism/escape/edges'
BASIS=EX/'RSoft_OPTICAL_VALIDATION_PHASE3/00_baseline_audit/reference_fields'
basis={f'basis{i}.dat':sha(BASIS/f'basis{i}.dat') for i in range(3)}
N=cread(S/'native_simulation_ledger.csv')
ledger={r['attempt_dir']:r for r in N}
solver,={r['solver_sha256'] for r in N if r['series']=='beam_mode'}
plan=cread(E/'frozen_jobs.csv')
stops=cread(E/'stopped_queues.csv')
assert len(N)==len(ledger)==2583 and len(plan)==1577 and len(stops)==32
assert len({r['job_key'] for r in plan})==1577
def source(label):
    return {'lab':Y/'vertical_protocol.json','exit_control':EDGES/'protocol.json'}.get(label,Q/label/'plan.json')
def setting(design):
    s={}
    for k,v in re.findall(r'(?m)^([a-zA-Z0-9_]+) = (.*)$',design):
        try:v=float(v)
        except ValueError:pass
        s[k]=v
    return s
def unusual(label):
    if label=='lab':
        for t in jread(source(label))['spec']['trials']:
            name=f"VerticalNegative_{abs(t['height_um'])}_{t['shape']}"
            src=Y/(name+'.ind')
            body=src.read_bytes().decode('ascii')
            assert t['design_sha256']==sha(body.encode()) and t['positive_sha256']==sha(S/f"02_native_rsoft_models/lab/{abs(t['height_um'])}_{t['shape']}.ind")
            yield dict(name=name,tier='parity',kind='mirrored_'+t['shape'],ref=t['shape']=='straight',design=body,settings=t,
                       args=['monitor_step_size=1'],threads=1,expected=['out.mon','out.fld'])
    if label=='exit_control':
        # Source is common, wavefront for each route deliberately differs.
        original=(EDGES/'Z1778_741_F_ftbc.ind').read_bytes().decode('ascii')
        for t in jread(source(label))['spec']['jobs']:
            spec=t['spec']
            width={'ftbc':None,'pml25':2.5,'pml75':7.5,'pml100':10.0}[spec['mode']]
            body=original if not width else original.replace('bc_type = BC_FTBC',f'bc_type = BC_PML\npml_width_x = {width}\npml_width_y = {width}')
            assert t['design_sha256']==sha(body.encode())
            parent=RAW/spec['parent']
            assert sha(parent/'out.fld')==spec['parent_field'] and sha(parent/'out.mon')==spec['original_monitor']
            yield dict(name=t['label'],tier='edges',kind='field_handoff',ref=False,design=body,settings=spec,
                       args=['monitor_step_size=0.5'],threads=1,expected=['out.mon','out.fld'],
                       aux={'incident.fld':spec['parent']+'/out.fld'})
    if label=='exposure_checks':
        for i,t,on,h in jread(source(label)):
            # Extract each receiver, including inactive geometry, from the source's own M deck.
            ending='live' if on else 'blank'
            r,=[s for s in N if s['series']==label and s['case']==f'bpm_test_{i}_M_{ending}']
            parent=RAW/r['attempt_dir'];body=(parent/'design.ind').read_bytes().decode('ascii')
            meta=jread(parent/'execution.json')['data']
            g=meta['geometry']
            assert g['source']==i and meta['active']==on
            step,dz,pad={'C':(.35,1.,24.5),'M':(.25,1.,24.),'F':(.25,.5,24.),'pad':(.25,1.,30.)}[t]
            overrides={'grid_size':step,'grid_size_y':step,'step_size':dz}
            for j,tag in enumerate(['','_y']):
                x=[0.]+[p[j] for p in g['points']]
                overrides['boundary_min'+tag]=math.floor((min(x)-pad)/step)*step
                overrides['boundary_max'+tag]=math.ceil((max(x)+pad)/step)*step
            for k,v in overrides.items():
                body,n=re.subn('^'+k+r' = .+$',k+' = '+str(v),body,flags=re.MULTILINE)
                assert n==1
            assert h==sha(body.encode()),(i,t,on,h,sha(body.encode()))
            aux={'incident.dat':f'extended_modes/{t}/incident.dat'}
            for kind in ['index','bpm']:
                z=g['L']/2
                params=['index_profile=1',f'domain_min={z}',f'domain_max={z}','slice_display_mode=DISPLAY_CONTOURMAPXY'] if kind=='index' else [f'monitor_step_size={dz}']
                yield dict(name=f'{kind}_test_{i}_{t}_{ending}',tier=t,kind=kind,ref=False,design=body,settings=dict(geometry=g,h=step,dz=dz,pad=pad,active=on),args=params,threads=1,
                           expected=['out.ipf'] if kind=='index' else ['out.mon','out.fld'],aux=aux)
def keyforspec(label,a):
    h=sha(a['design'].encode())
    if label in {'exit_control','exposure_checks','lab'}:return uid([label,a['name'],h]),label,h
    group={'whole_extremes':'extremes','oriented':'oriented','matched_history':'matched_history'}.get(label,'beam_mode')
    key=uid(dict(design_sha256=h,solver_sha256=solver,args=a['args'],threads=a['threads'],basis=list(basis.values())))
    return uid('/'.join([group,a['name'],a['tier'],key[:16]])),group,h
def join():
    audit=jread(E/'dispatch_audit.json')
    for k,h in audit['sha256'].items():assert sha(E/k)==h
    assert jread(Q/'scope_freeze.json')==jread(E/'scope_freeze.json')
    M={};positions=defaultdict(list);exports=defaultdict(list);summary=[]
    for s in stops:
        label=s['queue'];path=source(label)
        assert sha(Q/label/'stop')==s['stop_sha256'] and sha(Q/label/'pause')==s['pause_sha256']
        if s['plan_sha256']:assert sha(path)==s['plan_sha256']
        state=(jread(Q/label/'checkpoint.json') if (Q/label/'checkpoint.json').is_file() else {})
        computed=[]
        if s['listed_leaf_jobs']:
            jobs=unusual(label) if label in {'exit_control','exposure_checks','lab'} else jread(path)
            for idx,a in enumerate(jobs):
                k,group,h=keyforspec(label,a)
                if k in M:assert all(a[prm]==M[k][prm] for prm in ['design','threads','args','ref','name','tier','settings'])
                M[k]=a
                positions[k].append([label,idx])
                exports[k].append(group)
                computed.append(k)
            assert len(set(computed))==int(s['listed_leaf_jobs'])
            assert len([r for r in plan if label in json.loads(r['queue_refs']) and r['state']=='cancelled_unstarted'])==int(s['cancelled_unstarted'])
        summary.append(dict(queue=label,queue_type=s['type'],plan_path=str(path) if path.is_file() else None,
               plan_sha256=s['plan_sha256'],pause_stop_hash_match=True,explicit_leaves=len(computed),cancelled_leaves=s['cancelled_unstarted'],
               checkpoint_total=state.get('total'),checkpoint_completed=state.get('completed'),checkpoint_active=state.get('active'),checkpoint_utc=state.get('utc'),
               audit_basis='leaf mapping' if computed else 'additional plan' if path.is_file() else 'serial or conditional protocol'))
    assert set(M)=={r['job_key'] for r in plan}
    cwrite('stopped_queues_rechecked.csv',summary)
    for r in plan:
        k=r['job_key'];a=M[k]
        assert json.loads(r['queue_refs'])==[z[0] for z in positions[k]]
        assert set(exports[k])=={r['series']} and a['name']==r['name'] and a['tier']==r['tier'] and sha(a['design'].encode())==r['design_sha256']
        for p in json.loads(r['attempts']):
            assert p in ledger and ledger[p]['design_sha256']==r['design_sha256']
    return M,positions
def match_ref(a,r,M):
    if a['ref']:return None
    tier=r['tier']
    remap={'matchM':'historyM','matchF':'historyF','extremeM':'historyM','extremeF':'historyF'}
    target=remap.get(tier,tier)
    s=a['settings']
    normalize=lambda s:{k:v for k,v in s.items() if k!='length_um'}
    def ok(b):
        if b['tier']!=target or not b['ref']:return False
        if tier=='repeat' and b['name']!='A_'+a['name']:return False
        return b['settings']['length_um']+1e-6>=s['length_um'] and normalize(b['settings'])==normalize(s) and b['args']==a['args']
    candidates=sorted((b['settings']['length_um'],k) for k,b in M.items() if ok(b))
    assert candidates,(r['name'],tier,s)
    return candidates[0][1]
def compute():
    M,positions=join()
    recorded=defaultdict(list)
    for x in N:recorded[x['design_sha256']].append(x)
    bykey={r['job_key']:r for r in plan}
    byname={(r['series'],r['name'],r['tier']):r['job_key'] for r in plan}
    assert len(byname)==len(plan)
    accepted={r['case'].casefold():r for f in ['all_pairs_join.csv','supplement_pairs_join.csv'] for r in rows(E/'audit'/f)}
    assert len(accepted)==629
    pos={int(r['height_um']):r for r in rows(S/'03_real_geometry_simulations/vertical_laboratory.csv')}
    outputs,source,links,links_only=[],[],[],[]
    executions=defaultdict(list)
    canonical={}
    for line,r in enumerate(plan,2):
        name=r['name'];t=r['tier'];g=r['series'];k=r['job_key'];h=r['design_sha256'];a=M[k]
        aux={nm:sha(RAW/path) for nm,path in a.get('aux',{}).items()}
        old_id=uid(dict(design_sha256=h,solver_sha256=solver,args=a['args'],threads=a['threads'],basis=list(basis.values()),auxiliary=aux))
        same=[];design_matches=recorded[h];matches=[]
        for x in design_matches:
            if x['solver_sha256']!=solver:continue
            info=jread(RAW/x['attempt_dir']/'execution.json')
            cmd=['-hide','design.ind','prefix=out','wait=0',f"num_threads={a['threads']}",*a['args']]
            if info['args']==cmd and info.get('basis_sha256',{})==basis and info.get('auxiliary_sha256',{})==aux:
                same.append(x['attempt_dir'])
                if x['attempt_dir'].casefold() in accepted:matches.append(x['attempt_dir'])
        assert all(p in same for p in json.loads(r['attempts'])),(name,t,same,json.loads(r['attempts']))
        cfg=setting(a['design'])
        assert abs(cfg['free_space_wavelength']-1.31)<1e-9 and cfg['width']==cfg['height']==7 and cfg['delta']==.0065 and cfg['background_index']==1.5
        assert cfg['launch_type']=='LAUNCH_FILE'
        deps=[];check=[];extra=[];replay='preserve_evidence'
        key_action='observed historical process, inspect measured quantities separately'
        target='P5'
        if g in NORMAL:
            ref=match_ref(a,r,M)
            if ref:
                deps.append([ref,'same configuration straight, align actual native z rows'])
            if a['kind'] in {'full_route','paired_history','paired_site','whole_extreme','whole_adaptive','controlled_sweep','controlled_adaptive','sweep_check'} or t in {'sweep','adaptive','sweepF','route','routeF','extremeU','historyM','historyF'}:target='P6'
            if t=='repeat' and not a['ref']:check.append([byname['beam_mode',name,'M'],'independent repeat of M'])
            if name.startswith(('LZ2177_','LZ2188_')):
                twin=name.replace('LZ2177_','LZ2188_') if name.startswith('LZ2177_') else name.replace('LZ2188_','LZ2177_')
                if (g,twin,t) in byname:check.append([byname[g,twin,t],'same route, opposite layout'])
            if re.fullmatch(r's[0-9a-f]{12}[EF]',name):
                twin=name[:-1]+('E' if name[-1]=='F' else 'F')
                if (g,twin,t) in byname:check.append([byname[g,twin,t],'same endpoints E/F'])
        elif g=='exit_control':
            s=a['settings']
            deps.append([byname['beam_mode',s['id'],'F'],'verified parent complex field, preserve phase'])
            deps.append([byname['beam_mode','A','F'],'straight reference beyond parent by 6 mm'])
            extra.append(s['parent']+'/out.fld')
        elif g=='lab':
            height=abs(a['settings']['height_um'])
            extra.extend([pos[height]['folder'],pos[height]['ref_folder']])
            if not a['ref'] and (g,f'VerticalNegative_{height}_straight',t) in byname:
                deps.append([byname[g,f'VerticalNegative_{height}_straight',t],'mirrored window straight'])
        elif g=='exposure_checks':
            target='P3'
            if name.startswith('bpm_'):
                deps.append([byname[g,name.replace('bpm_','index_'),t],'verify n_core and receiver profile before BPM'])
                twin=name[:-4]+'blank' if name.endswith('live') else name[:-5]+'live'
                check.append([byname[g,twin,t],'matched active/blank floor'])
            extra.extend(a['aux'].values())
        else:raise KeyError(g)
        if r['state']=='cancelled_unstarted':
            replay='new_run_required';key_action='unique planned input, matched migration controls remain required'
            if t=='repeat':
                replay='retain_repeat';key_action='planned repeat or equal-length ruler tests reproducibility'
            if name in ['p2','p5','p15'] and t=='isolated':
                assert len(matches)==1 and matches[0].split('/')[1].lower()==name
                replay='casefold_recovered';key_action='Windows path case alias, exact inputs and primary pair found'
            if t=='law151' and a['ref']:
                twin=byname['beam_mode','A','law149']
                assert h==bykey[twin]['design_sha256'] and a['args']==M[twin]['args'] and a['threads']==M[twin]['threads']
                replay='share_reference';key_action='identical straight input to law149, shared only under one solver and basis'
                canonical[k]=twin
            if g=='exit_control':key_action='same deck can use distinct incident fields: retain parent-specific trial'
            if g=='exposure_checks':key_action='index and BPM have distinct arguments and outputs: retain both'
        for dep,reason in deps:
            assert dep in bykey
            links.append(dict(job_key=k,required_key=dep,relation=reason,legacy_state=bykey[dep]['state']))
        for dep,reason in check:links_only.append(dict(job_key=k,comparison_key=dep,relation=reason))
        executions[old_id].append(k)
        chosen=canonical.get(k,k)
        source.append(dict(frozen_line=line,job_key=k,series=g,design_sha256=h,design=a['design'],settings=a['settings'],args=a['args'],
                           basis_sha256=basis,threads=a['threads'],auxiliary_under_history_raw=a.get('aux',{}),auxiliary_sha256=aux,expected=a['expected'],
                           tier=t,name=name,kind=a['kind'],reference=a['ref'],epoch='historical specification only',state=r['state']))
        outputs.append(dict(frozen_line=line,job_key=k,series=g,name=name,tier=t,kind=a['kind'],is_reference=a['ref'],priority_group=target,
            plan_locations_zero_based=positions[k],legacy_state=r['state'],legacy_attempts=r['attempts'],disposition=replay,canonical_plan_key=chosen,reason=key_action,
            old_execution_identity=old_id,design_sha256=h,auxiliary_sha256=aux,design_match_count=len(design_matches),exact_inputs_ledger=same,exact_primary_or_late_pair=matches,
            reduction_dependencies=[v for v,_ in deps],comparison_keys=[v for v,_ in check],other_evidence_under_raw=extra,
            dx_um=cfg['grid_size'],dy_um=cfg['grid_size_y'],dz_um=cfg['step_size'],x_min_um=cfg['boundary_min'],x_max_um=cfg['boundary_max'],
            y_min_um=cfg['boundary_min_y'],y_max_um=cfg['boundary_max_y'],bc=cfg['bc_type'],launch=cfg['launch_file'],vector=cfg['vector'],
            polarization=cfg.get('polarization'),pade_num=cfg['pade_order'],pade_den=cfg['pade_order_denominator'],
            old_args=a['args'],expected=a['expected'],length_um=a['settings'].get('length_um'),source_sha256_verified=True))
    # A dependency is a required input to scientific reduction. It need not delay independent execution.
    graph={r['job_key']:r['reduction_dependencies'] for r in outputs}
    def visit(k,active):
        assert k not in active,k
        for v in graph[k]:visit(v,active|{k})
    for k in graph:visit(k,set())
    subset=[r for r in outputs if r['legacy_state']=='cancelled_unstarted']
    assert len(subset)==947 and len({r['job_key'] for r in subset})==947
    cwrite('frozen_1577_audit.csv',outputs)
    cwrite('frozen_947_audit.csv',subset)
    cwrite('frozen_dependencies.csv',links)
    cwrite('frozen_comparisons.csv',links_only)
    cwrite('frozen_duplicate_inputs.csv',[dict(execution_id=k,job_keys=v,identifiers=[[bykey[j]['series'],bykey[j]['name'],bykey[j]['tier']] for j in v]) for k,v in executions.items() if len(v)>1])
    with (D/'legacy_specs_1577.jsonl.gz').open('wb') as out,gzip.GzipFile(fileobj=out,mode='wb',filename='',mtime=0) as compressed,io.TextIOWrapper(compressed,encoding='utf-8',newline='\n') as f:
        for r in source:f.write(json.dumps(r,ensure_ascii=False,separators=(',',':'))+'\n')
    inflight=cread(E/'inflight_at_stop.csv')
    inflight_explicit={p:r['job_key'] for r in plan if r['state']=='in_flight_before_stop' for p in json.loads(r['attempts'])}
    delivery=[]
    for t in inflight:
        p=t['attempt_dir'];row=ledger[p]
        assert row['start_utc']<stops[0]['stop_utc']<=row['end_utc'] and row['rc']=='0'
        delivery.append(dict(**t,explicit_key=inflight_explicit.get(p,''),series=row['series'],case=row['case'],native_monitor=row['monitor_sha256'],paired_in_release=p.casefold() in accepted))
    cwrite('inflight_15_reconciled.csv',delivery)
    assert len(inflight)==15 and sum(bool(t['explicit_key']) for t in delivery)==14
    assert not [x for x in N if x['start_utc']>=stops[0]['stop_utc']]
    summary=dict(stopped_queues=len(stops),plan_references=sum(len(x) for x in positions.values()),unique_original_plan_targets=len(M),states=Counter(r['state'] for r in plan),
                 cancelled_queue_references=sum(len(positions[r['job_key']])for r in subset),cancelled_by_series=Counter(r['series'] for r in subset),cancelled_by_tier=Counter(r['tier'] for r in subset),
                 cancelled_disposition=Counter(r['disposition'] for r in subset),unique_design_hashes_all=len({r['design_sha256']for r in plan}),
                 unique_execution_ids_all=len(executions),unique_execution_ids_cancelled=len({r['old_execution_identity']for r in subset}),
                 independently_required_legacy_specs=sum(r['disposition'] in ('retain_repeat','new_run_required') for r in subset),
                 dependency_edges=len(links),comparison_edges=len(links_only),all_acyclic=True,inflight_ended=len(inflight),serial_inflight=[r['attempt_dir'] for r in delivery if not r['explicit_key']],
                 primary_and_supplemental_pairs=len(accepted),basis=str(BASIS),basis_sha256=basis,legacy_solver_sha256=solver,
                 source_frozen_sha256=sha(E/'frozen_jobs.csv'),compressed_inputs_sha256=sha(D/'legacy_specs_1577.jsonl.gz'),
                 scope='The historical source identities are not 2026 cache identities. "Exact" concerns recorded deck, arguments, threads, solver binary, basis and external field files only.')
    jwrite('FREEZE_AUDIT.json',summary)
    print(json.dumps(summary,indent=2))
if __name__=='__main__':compute()

