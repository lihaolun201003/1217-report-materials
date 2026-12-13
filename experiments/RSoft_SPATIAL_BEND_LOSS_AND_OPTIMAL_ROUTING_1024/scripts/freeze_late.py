"""Read pre-stop attempts only. Preserve the frozen paired tables, v3 and the MILPs.
No scheduler, solver or analysis model is run. Pair only with exactly matching
controls, and record the comparator grid and exact monitor row used.
"""
from postbeam import *
from spatial import routes,derive,BOARDS
from recipes import read_recipes
from collections import Counter,defaultdict
from functools import lru_cache
import gzip
OUT=NR/'supplement'
MILP=ROOT/'11_loss_aware_milp'
FOLDER=ROOT/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
GATE=ROOT/'09_board_evaluation/optical_gate.json'
E=ROOT/'evidence'
def compress(path,buf):
    with path.open('wb') as f,gzip.GzipFile(fileobj=f,filename='',mode='wb',mtime=0) as g:g.write(buf)
@lru_cache(None)
def case(group,device,tier):
    hits=list((S/group/device/tier).glob('*/success.json'))
    if not hits:return None
    assert len(hits)==1
    a,d,r=valid_success(hits[0])
    assert a['tier']==tier and a['name']==device
    assert r['start_utc']<=jread(E/'dispatch_audit.json')['freeze_utc']
    return a,d,r
def reduce_extras(final):
    stored=cread(NR/'beam_pairs.csv')
    present={r['path'] for r in stored}
    planned={r['attempt_dir'] for r in cread(E/'inflight_at_stop.csv') if r['attempt_dir'].split('/')[0] in ('beam_mode','extremes','matched_history')}
    cases=[(*k.split('/')[:3],k) for k in sorted(planned)]
    for tag,id,t in [('extremes','LZ1778_118','extremeM'),('beam_mode','V50','Z')]:
        rec=case(tag,id,t)
        assert rec
        cases.append((tag,id,t,rec[1].relative_to(S).as_posix()))
    rows=[];control={};queue=[]
    gate=jread(GATE)
    for group,x,tier,key in cases:
        c=case(group,x,tier)
        slot=dict(group=group,id=x,tier=tier,path=key,in_flight_at_stop=key in planned)
        queue.append(slot)
        if c is None:
            slot['state']='no_complete_success'
            if final:assert (S/key/'execution.json').exists()
            continue
        a,d,r=c
        assert d==S/key
        slot.update(finished=r['end_utc'],after_optical_gate=r['end_utc']>gate['utc'])
        if a['ref']:slot['state']='reference';continue
        if key in present:slot['state']='already_in_pairs';continue
        label={'extremeU':'extremeU','extremeM':'historyM','matchF':'historyF'}.get(tier,tier)
        options=[]
        settings=lambda a:{k:v for k,v in a['settings'].items() if k!='length_um'}
        L=a['settings']['length_um'];cfg=settings(a)
        for name in ['A','A_long','A_priority','A_seed','A_catalogue']:
            ref=case('extremes' if label=='extremeU' else 'beam_mode',name,label)
            if ref and settings(ref[0])==cfg and ref[0]['settings']['length_um']>=L-1.e-6:
                options.append(ref)
        if not options:
            slot['state']='reference_unavailable'
            continue
        aa,p,m=min(options,key=lambda item:item[0]['settings']['length_um'])
        assert aa['ref'] and not a['ref'] and r['solver_sha256']==m['solver_sha256'] and r['basis_sha256']==m['basis_sha256']
        lead=cfg.get('lead',100.)
        obs=compare(d,p,lead,L,cfg['dz'])
        assert obs['input_fund']>.99 and abs(obs['z_error_um'])<=cfg['dz']+.01
        assert r['outputs']['out.mon']==sha(d/'out.mon')
        assert m['outputs']['out.mon']==sha(p/'out.mon')
        refpath=p.relative_to(S).as_posix()
        k=len(control)
        if refpath not in control:
            control[refpath]=dict(name=aa['name'],tier=label,index=k,ref_path=refpath,
                 length_um=aa['settings']['length_um'],design=m['design_sha256'],monitor=m['outputs']['out.mon'])
        slot['state']='paired_supplement'
        z=dict(id=x,tier=tier,kind=a['kind'],lead_um=lead,length_um=L-2*lead,propagation_db=(L-2*lead)*.000005,
           dx_um=cfg['dx'],dz_um=cfg['dz'],pad_um=cfg['pad'],**obs,path=key,ref_path=refpath,
           monitor_sha256=r['outputs']['out.mon'],field_sha256=r['outputs'][field_name(d)],
           design_sha256=r['design_sha256'],reference_sha256=m['outputs']['out.mon'],start_utc=r['start_utc'],done_utc=r['end_utc'])
        rows.append(z)
        # Preserve the actual rows used, without local paths or machine logs.
        refdata=read_monitor(p);data=read_monitor(d)
        b=refdata[obs['ref_row']]
        assert data[-1,0]==b[0] and b[1]==obs['ref_fund']
        proof=OUT/'rows';proof.mkdir(parents=True,exist_ok=True)
        file=proof/(x+'_'+tier+'.npz')
        np.savez_compressed(file,entrance=data[0],exit=data[-1],straight=b,reference_entrance=refdata[0])
        z.update(snapshot_sha256=sha(file))
        read_monitor.cache_clear()
    cwrite(OUT/'monitor_pairs.csv',rows);cwrite(OUT/'references.csv',control.values());cwrite(OUT/'reconciliation.csv',queue)
    print(Counter(r['state'] for r in queue))
    return rows
def reconcile(rows,final=False):
    frozen=cread(NR/'beam_pairs.csv')
    index={(r['id'],r['scope']):r for r in cread(ROOT/'numerical_convergence.csv')}
    materials={v['id']:v for v in cread(FOLDER/'library.csv')}
    ports={(v['board'],int(v['route_id']),v['scope']):v for v in cread(ROOT/'per_route_loss.csv')}
    old={(r['id'],r['tier']):r for r in frozen}
    ref={v['id']:v for v in cread(ROOT/'04_parameter_sweep/installed_sites/site_feasibility.csv')}
    worlds=[];series=[];locations=[];tests=[]
    for r in rows:
        x=r['id'];tier=r['tier'];a=jread((S/r['path']).parent/'input.json')
        if x.startswith('LZ'):
            from history_report import route_bundle
            tag,xid=x[1:].split('_');i=int(xid)
            q=routes(BOARDS[tag])[i-1]
            assert uid(derive(q['parts'])['sequence'])==uid(a['sequence'])
            f,node=route_bundle(a,r,tag,i,q)
            locations.extend(node)
            for sc in ('fund','guided'):
                b=ports[tag,i,sc]
                assert b['route_hash']==uid(q) and abs(r['propagation_db']-float(b['propagation_db']))<1.e-8
                value=r[sc+'_db']+r['propagation_db']
                worlds.append(dict(board=tag,route_id=i,tier=tier,scope=sc,route_hash=uid(q),length_mm=r['length_um']*.001,
                   native_with_propagation_db=value,v3_db=b['total_db'],BP_minus_sum_db=value-float(b['total_db']),
                   inside_local_pressure=float(b['lo_db'])<=value<=float(b['hi_db']),monitor_sha256=r['monitor_sha256'],
                   excerpt=f.relative_to(ROOT).as_posix(),excerpt_sha256=sha(f),opposite_pair_available=False if tag=='Z2188' else None))
        elif x in materials:
            b=materials[x]
            for sc in ('fund','guided'):
                row=index[x,sc];y=r[sc+'_db'];v=float(b[sc+'_db'])
                series.append(dict(id=x,scope=sc,kind=b['kind'],late_grid=tier,late_db=y,frame_grid=row['adopted_tier'],
                   frame_db=row['value_db'],difference_frame_db=y-float(row['value_db']),
                   v3_tier=b['tier'],v3_db=v,difference_v3_db=y-v,inside_pressure=float(b[sc+'_lo_db'])<=y<=float(b[sc+'_hi_db']),
                   same_representation=x!='V50'))
        elif x in ref:
            site=ref[x];source=old[site['source_id'],tier]
            for sc in ('fund','guided'):
                y=r[sc+'_db'];v=float(source[sc+'_db'])
                tests.append(dict(id=x,route=site['route_id'],scope=sc,original=site['source_id'],kind='local_site',
                    tier=tier,trial_db=y,installed_db=v,trial_minus_installed_db=y-v,clearance_pass=site['clearance_pass'],
                    nearest_route=site['nearest_route'],upper_um=site['upper_um']))
        else:raise KeyError(x)
    cwrite(OUT/'whole_routes.csv',worlds);cwrite(OUT/'whole_stations.csv',locations)
    cwrite(OUT/'late_grids.csv',series)
    cwrite(OUT/'local_site.csv',tests)
    for r in worlds:
        if r['scope']=='fund':print(r['board'],r['route_id'],r['tier'],r['native_with_propagation_db'],r['BP_minus_sum_db'])
    for r in series:
        if r['scope']=='fund':print(r['id'],r['late_grid'],r['late_db'],r['difference_v3_db'],r['inside_pressure'])
    assess(series)
    jwrite(OUT/'scope.json',dict(gate_sha=sha(GATE),release=jread(GATE)['release'],complete_inventory=final,
             late_pairs=len(rows),route_pairs=len(worlds)//2,frozen_pairs=len(frozen),new_cost_release=False,
             policy='Retrospective comparisons only. No update to the release, training, splits, route choices or proofs.'))
def assess(series):
    mods={(r['id'],r['scope']):r['difference_v3_db'] for r in series if r['same_representation']}
    lib=list(read_recipes(['LIB']));out=[]
    rows=cread(MILP/'all_statistics.csv')
    paths=defaultdict(list)
    with gzip.open(MILP/'selection_map.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            g=lib[int(r['index'])]
            assert g['route_hash']==r['route_hash']
            paths[r['board']].append(g)
    for a in rows:
        t=a['board'];sc=a['scope']
        changes=[sum(mods[key,sc] for _,key in v['special'] if (key,sc) in mods) for v in paths[t]]
        assert len(changes)==1024
        out.append(dict(board=t,scope=sc,late_same_grid_family_entries=len(mods)//2,
             affected_routes=sum(v!=0 for v in changes),nominal_mean_db=a['mean_db'],delta_mean_db=mean(changes),
             diagnostic_mean_db=float(a['mean_db'])+mean(changes),largest_abs_single_route_db=max(map(abs,changes))))
    cwrite(OUT/'board_sensitivity.csv',out)
if __name__=='__main__':
    final='--final' in sys.argv
    reconcile(reduce_extras(final),final)
