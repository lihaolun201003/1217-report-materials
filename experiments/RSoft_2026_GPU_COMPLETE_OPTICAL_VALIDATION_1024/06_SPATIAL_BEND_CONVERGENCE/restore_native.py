"""One-to-one continuation map for frozen P5/6 jobs and version-specific controls.
No invocation, no use of any historical stop or writer. Run after P0 and bpm_plan.py.
"""
from bpm_plan import *
import gzip
AUD=R/'00_HISTORICAL_AUDIT'
GROUPS={'beam_mode','matched_history','extremes','oriented','lab'}
def old():
    with gzip.open(AUD/'legacy_specs_1577.jsonl.gz','rt',encoding='utf-8-sig') as f:
        original={q['job_key']:q for q in map(json.loads,f) if q['series'] in GROUPS}
    pending=[q for q in cread(AUD/'frozen_947_audit.csv') if q['series'] in GROUPS]
    assert len(pending)==930
    return original,pending
@lru_cache(maxsize=10)
def plan(name):return jread(S/'queues'/name/'plan.json')
def seq_for(r,q):
    name,i=json.loads(r['plan_locations_zero_based'])[0]
    x=plan(name)[i]
    assert digest(x['design'])==r['design_sha256']==q['design_sha256']
    assert tuple(q['args'])==tuple(x['args']) and tuple(q['expected'])==tuple(x['expected'])
    return x['sequence']
def norm_deck(text):
    pre,rest=text.split('segment 1\n',1)
    def line(s):
        w=s.strip().split('=')
        if len(w)==2:
            try:w[1]=' '+repr(float(w[1]))
            except ValueError:pass
        return '='.join(w)
    return sorted(line(x) for x in pre.splitlines() if x.strip()),[line(x) for x in rest.splitlines() if x.strip()]
def parity_cfg(a,text):
    length=max(float(v) for v in re.findall(r'end.z\s*=\s*([\d.]+)',text))
    get=lambda s:float(re.search(r'(?m)^'+s+r' = (.*)$',text)[1])
    cfg=dict(dx=get('grid_size'),dz=get('step_size'),pad=abs(get('boundary_min_y')),
         length_um=length,x_min=get('boundary_min'),x_max=get('boundary_max'),y_min=get('boundary_min_y'),y_max=get('boundary_max_y'))
    return dict(a,**cfg)
def normalize_label(q):
    t=q['tier'];n=q['name'];kind=q['kind'];ref=q['reference']
    if q['series']=='lab':return P,'vertical',n,'LAB'
    if (n.startswith('LZ') or n.startswith('LE139')) and kind in ['full_route','paired_history','whole_adaptive','whole_extreme']:
        t='U' if t.endswith('U') else ('F' if t.endswith('F') else 'M')
        return B,'whole',n[1:],t
    if t in ('sweep','adaptive','sweepF'):
        return B,('sweep' if n.startswith('s') else 'other'),n,'F' if t=='sweepF' else 'M'
    if t in ('isolated',):return P,'native_planar',n,'M'
    if kind=='paired_site':return B,'other',n,'F'
    if kind in ['site_control','peak','controlled_D','controlled_adaptive','controlled_sweep','sweep_check']:return B,'other',n,t
    if t=='repeat':return P,'replicate',n,t
    if kind in ['axis_exchange','axis_reflection','symmetry']:return P,'axis',n,t
    return P,'device',n,t
def assignment(q,r,db,focus):
    name=q['name'];t=q['tier'];L=float(q['settings'].get('length_um',0));k=q['kind']
    if q['series']=='lab':return dict(shape='20_parity',priority=(28 if q['reference'] else 30)+abs(int(q['settings']['height_um']))/1000)
    if q['reference']:
        pri={'pml5':27,'pml75':27,'pmlWide':27,'semiXU':28,'semiYU':28,'repeat':28,'adaptive':24,'sweepF':29,
             'route':34,'law149':36,'law151':36,'tight':36,'lead50':36}
        return dict(shape='10_references',priority=pri[t])
    if k in ['full_route','paired_history','whole_adaptive','whole_extreme']:
        i=int(name.split('_')[-1]);board=name.split('_')[0][1:]
        if board.startswith('E'):p=54
        elif board=='Z1778':p=30 if i==610 else 38
        elif i in (637,897,139,697,873):p=26 if not t.endswith('F') else 32
        else:p=35
        return dict(shape='25_matched',priority=p+i/10000)
    if t in ('sweep','adaptive'):
        a=round(L/1000)
        return dict(shape='21_equal_pose',priority=(25 if t=='sweep' else 27)+a/10)
    if t=='sweepF':return dict(shape='31_equal_pose_fine',priority=34+L/10000)
    if k in ('axis_exchange','axis_reflection','polarization_fine','symmetry','repeat'):
        return dict(shape='22_axes',priority=19.1 if name=='my_V450' and t=='M' else 29+L/10000)
    if name in db and t in list('CFUXZ'):
        if name in focus:
            pri=21 if name in (h209,h421) else 33
            return dict(shape='11_focus',priority=pri+L/100000)
        # Interleave C, F and U to obtain completed chains, not just a single-grid census.
        if name in db and t in 'CFU':
            return dict(shape='30_catalogue',priority=38+L/3500+'CFU'.index(t)/10.)
        return dict(shape='32_refine',priority=60+L/7000)
    if t in ['pml5','pml75','pmlWide','ftbc']:return dict(shape='23_edge',priority=35+L/20000)
    if t=='isolated':return dict(shape='36_planar',priority=61+L/10000)
    return dict(shape='34_misc',priority=50+L/10000)
def archive_enabled(root,stem,specs):
    specs=sorted(specs,key=lambda s:(s['priority'],s['id']))
    archive_panel(root,stem,specs)
def new_ref_jobs():
    refs=[];ids={}
    for t,L,p in [('C',75346,24),('U',75346,24),('X',75346,23),('Z',63382,23),('semiX',35248,24),('semiY',35248,24),
                 ('ftbc',35248,30),('wide',35248,32),('R',35800,22),('F26',35800,23),('Zstep',35800,25),
                 ('adi22',35800,31),('dz025',35800,31),('shift',35800,32),('ports',35800,33)]:
        seq=[[L-2*CC[t].get('lead',100),0,0]]
        refs.append(normal_case(P,'ruler','common',t,seq,p,as_ref=True))
        ids[t]=refs[-1]['id']
    refs.append(normal_case(B,'ruler','route','U',[[211025,0,0]],29,as_ref=True))
    ids['routeU']=refs[-1]['id']
    return refs,ids
def pick_ref(t,name,group,L,ids,refs,shape=None):
    if group=='replicate':return refs[('A_'+name,'repeat')]
    if group=='vertical':
        h=abs(shape['height_um'])
        return 'bpm_vertical_V'+str(h)+'_minus_A_LAB' if h in (300,400) else 'bpm_vertical_V'+str(h)+'_plus_A_LAB'
    if t in 'MF' and len(t)==1:
        if L<=(18200 if t=='M' else 36200):return 'bpm_ruler_local_'+t
        return 'bpm_ruler_route_'+t
    if t=='U' and L>75346:return ids['routeU']
    if t in ids:return ids[t]
    return refs[('A',t)]
def plus_lab(h,ref=True):
    label='straight' if ref else 'bend'
    text=(LAB/f'{h}_{label}.ind').read_text(encoding='ascii')
    cfg=parity_cfg(dict(height_um=h,shape=label),text)
    return dict(settings=cfg,design=text,args=['monitor_step_size=1'],expected=['out.mon','out.fld'])
def add_pos_controls(sets):
    for h in (150,250,300,400,700):
        for ref in (True,False):
            q=plus_lab(h,ref)
            name=f'V{h}_plus_'+('A' if ref else 'D')
            spec=normal_case(P,'vertical',name,'LAB',[],27.8+h/1000 if ref else 36+h/1000,as_ref=ref,
                refid=None if ref else f'bpm_vertical_V{h}_plus_A_LAB',details=dict(study='matched positive vertical in 2026'),
                raw=q,ram=130 if ref else (340 if h>=700 else 220))
            sets[P,'20_parity'].append(spec)
def route_details(name,seq,cache):
    tag,i=name.split('_');i=int(i)
    if tag=='E139':return dict(board=tag,route_id=i,installed=False,reason='historical counterfactual, conflicts with route 99')
    if tag not in cache:
        f=sp.BOARDS[tag];cache[tag]=(f,sha(f),sp.routes(f))
    f,d,rows=cache[tag]
    check,details=from_geom(tag,i,rows[i-1],f,d)
    assert uid(check)==uid(seq),(tag,i)
    return details
def prepare():
    original,pending=old()
    settings={x['job_key']:x for x in pending}
    db=jread(G/'centerlines.json')
    focus={r['id'] for r in cread(V/'numerical_convergence.csv') if r['priority']=='True' and r['status']!='converged_tested_grids'}|{h209,h421}
    early=[]
    for root,st in [(P,'01_hot'),(B,'01_hot'),(B,'02_routes')]:
        for s in (root/(st+'.queue.jsonl')).read_text(encoding='utf-8').splitlines():
            x=json.loads(s);case=jread(R/x['cwd']/'case.json')
            early.append((x,case))
    preliminary={k:(s,q) for s,q in early for k in [q['design_sha256']] if not q['ref']}
    sets=defaultdict(list)
    refs,ids=new_ref_jobs()
    for s in refs:sets[(P if s['cwd'].startswith(P.name) else B),'10_migration_refs'].append(s)
    add_pos_controls(sets)
    refmap={};old_map={};expanded=[]
    cache={}
    sw={**jread(SW/'initial.json'),**jread(SW/'adaptive.json')}
    auditset=[]
    seen={}
    for r in sorted(pending,key=lambda u:(int(u['is_reference']!='True'),int(u['frozen_line']))):
        q=original[r['job_key']]
        assert digest(q['design'])==q['design_sha256']==r['design_sha256']
        assert BH==q['basis_sha256'] and not q['auxiliary_under_history_raw']
        stem=r['job_key'];load=r['disposition'];ref=q['reference'];n=q['name'];t=q['tier']
        item=dict(frozen_line=int(r['frozen_line']),legacy_key=stem,legacy_name=n,legacy_tier=t,
              legacy_series=q['series'],legacy_kind=q['kind'],is_reference=ref,original_design_sha256=q['design_sha256'])
        def record(status,task='',evidence='',alias=None):
            old_map[stem]=task
            if ref:refmap[n,t]=task
            expanded.append(dict(**item,decision=status,task_id=task,previous_output=evidence,alias=alias))
        if load=='casefold_recovered':
            hits=json.loads(r['exact_primary_or_late_pair']);assert len(hits)==1
            assert sha(S/hits[0]/'design.ind')==q['design_sha256']
            record('REUSED_2020_EXACT_CASE_ALIAS',evidence=hits[0]);continue
        if load=='share_reference':
            other=old_map[r['canonical_plan_key']]
            record('IDENTICAL_REFERENCE',other,alias=r['canonical_plan_key']);continue
        if t!='repeat' and not ref and q['design_sha256'] in preliminary:
            spc,md=preliminary[q['design_sha256']]
            assert spc['cmd'][6:]==q['args'] and spc['expects']==q['expected']
            record('IDENTICAL_2026_DECK_ALREADY_QUEUED',spc['id']);continue
        if n=='V450' and t in ('pml5','pml75','pmlWide'):
            match,=[[spc,md] for spc,md in early if md['name']==n and md['tier']==t and not md['ref']]
            spc,md=match
            assert norm_deck(q['design'])==norm_deck((R/spc['cwd']/'design.ind').read_text())
            assert spc['cmd'][6:]==q['args'] and spc['expects']==q['expected']
            record('NUMERICALLY_IDENTICAL_PML_ALREADY_QUEUED',spc['id'],alias=md['design_sha256']);continue
        root,group,name,tier=normalize_label(q)
        cur=assignment(q,r,db,focus)
        if ref and q['series']!='lab':
            group='ruler';name=n;tier=t
            if t in ('sweepF','adaptive','route'):root=B
        details=dict(legacy_key=stem,legacy_name=n,legacy_tier=t,legacy_kind=q['kind'],legacy_line=int(r['frozen_line']))
        if q['series']=='lab':
            h=abs(q['settings']['height_um']);name='V'+str(h)+'_minus_'+('A' if ref else 'D')
            q['settings']=parity_cfg(q['settings'],q['design']);seq=[]
        else:seq=seq_for(r,q)
        if not ref and group=='whole':
            details.update(route_details(name,seq,cache))
            if name=='Z1778_610':details['alias']='O0'
        if group=='sweep':
            if name not in sw:group='other'
            else:
                row=sw[name]
                assert uid(row['sequence'])==uid(seq)
                details.update(pair=name[:-1],family=row['family'],source_sha256=uid(row))
        if name in db and tier in 'CMFUXZ':assert uid(db[name]['sequence'])==uid(seq)
        if group=='axis' and tier=='M' and name=='my_V450':
            a=np.asarray(seq);assert np.max(abs(a-np.array(sj.vertical(-450))))<1e-8
        start=None if ref else pick_ref(tier,name,group,q['settings']['length_um'],ids,refmap,q['settings'])
        spc=normal_case(root,group,name,tier,seq,cur['priority'],as_ref=ref,refid=start,details=details,raw=q,
            ram=(130 if ref else (340 if h>=700 else 220)) if q['series']=='lab' else None)
        if ref:refmap[n,t]=spc['id']
        if spc['id'] in seen:raise ValueError((spc['id'],seen[spc['id']],r))
        seen[spc['id']]=r['frozen_line']
        sets[root,cur['shape']].append(spc)
        record('DISTINCT_REPEAT_2026' if t=='repeat' else 'RESTORE_EXACT_DECK_2026',spc['id'])
    # Validate every same-version reference before exposing any queue to the scheduler.
    all_jobs=[x for v in sets.values() for x in v]+[x for x,q in early]
    ids_lower={x['id'].lower() for x in all_jobs};assert len(ids_lower)==len(all_jobs)
    by={x['id']:jread(R/x['cwd']/'case.json') for x in all_jobs}
    for key,meta in by.items():
        if meta['ref']:continue
        ruler=by[meta['reference']]
        assert ruler['ref']
        cfg=meta['settings'];cfg2=ruler['settings']
        if meta['group']!='vertical':
            for k in ('dx','dz','pad','vector','pol','bc','order','wa_solve','shift'):
                assert cfg.get(k)==cfg2.get(k),(key,meta['reference'],k)
            assert cfg2['length_um']>=cfg['length_um']-1e-8,(key,cfg2['length_um'],cfg['length_um'])
        else:
            assert (abs(cfg['height_um']),cfg['dz'],cfg['dx'])==(abs(cfg2['height_um']),cfg2['dz'],cfg2['dx'])
        auditset.append(dict(device=key,reference=meta['reference'],z_length_um=cfg['length_um'],ref_z_length_um=cfg2['length_um'],rule='cartesian_tail' if meta['group']=='vertical' else 'exact_native_z'))
    assert len(expanded)==930
    cwrite(P/'recovery_map_930.csv',sorted(expanded,key=lambda r:r['frozen_line']))
    cwrite(P/'reference_map.csv',auditset)
    print('legacy map',Counter(r['decision'] for r in expanded))
    for (root,stem),specs in sets.items():
        archive_enabled(root,stem,specs)
    print(len(all_jobs),'total including new controls and 38 early cases')
def activate():
    old_map=cread(P/'recovery_map_930.csv')
    assert len(old_map)==930
    for folder in (P,B):
        for f in sorted(folder.glob('[123][0-9]_*.pending.jsonl')):
            q=f.with_name(f.name.replace('.pending.', '.queue.'))
            assert not q.exists()
            f.replace(q)
if __name__=='__main__':
    prepare()
    if '--activate' in sys.argv:activate()
