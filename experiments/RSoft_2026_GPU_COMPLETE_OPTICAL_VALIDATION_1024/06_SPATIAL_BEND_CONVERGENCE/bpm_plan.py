"""Generate RSoft 2026 BeamPROP inputs without invoking any solver or prior launcher.
Each job has one immutable input descriptor and isolated output directory.
The only runnable manifest type is *.queue.jsonl. Staged panels end in *.pending.jsonl.
"""
from prepare_migration import P,R,V,S,sha,queue
import os,sys,math,shutil,json,csv,re,hashlib
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
sys.dont_write_bytecode=True
sys.path.insert(0,str(V/'scripts'))
import numpy as np
import spatial as sp
import study_jobs as sj
from common import uid,cread,cwrite,jread,jwrite
B=R/'07_COMPLETE_ROUTE_PROPAGATION'
G=V/'01_geometry_extraction'
SW=V/'04_parameter_sweep'
NR=V/'03_real_geometry_simulations'
CV=V/'05_numerical_convergence'
WHO=V/'06_physical_mechanism'
H=V/'07_loss_model_fitting/propagator/full_route'
LAB=V/'02_native_rsoft_models/lab'
O=V/'11_loss_aware_milp'
h209='128d3afc96369b0500a8'; h421='6ea50494bf4209ca7a7e'
BFILES=['basis%d.dat'%k for k in range(3)]
BASIS=P/'jobs/v_even'
BH={k:sha(BASIS/k) for k in BFILES}
assert BH==jread(BASIS/'archive.json')['execution']['basis_sha256']
CC={**sj.CONFIGS,'pml':dict(sj.CONFIGS['M'],bc='BC_PML'),'ftbc':dict(sj.CONFIGS['M'],bc='BC_FTBC'),
  'pml5':dict(sj.CONFIGS['M'],bc='BC_PML',pml_width_x=5.,pml_width_y=5.),
  'pml75':dict(sj.CONFIGS['M'],bc='BC_PML',pml_width_x=7.5,pml_width_y=7.5),
  'pmlWide':dict(sj.CONFIGS['M'],pad=30,bc='BC_PML',pml_width_x=7.5,pml_width_y=7.5),
  'semiXU':dict(sj.CONFIGS['U'],vector=1,pol=0),'semiYU':dict(sj.CONFIGS['U'],vector=1,pol=1),
  'adi22':dict(sj.CONFIGS['M'],order=2),'direct22':dict(sj.CONFIGS['M'],order=2,wa_solve='PADE_DIRECT'),
  'F26':dict(sj.CONFIGS['F'],pad=26),'Rwide':dict(sj.CONFIGS['R'],pad=30),
  'W20':dict(sj.CONFIGS['M'],pad=20),'W36':dict(sj.CONFIGS['M'],pad=36),
  'Zstep':dict(sj.CONFIGS['R'],dz=.25), 'Xp':dict(sj.CONFIGS['X'],dz=.5),
  'Xwin':dict(sj.CONFIGS['X'],pad=26.25),'Ustep':dict(sj.CONFIGS['U'],dz=.25),
  'pmlWide5':dict(sj.CONFIGS['M'],pad=30,bc='BC_PML',pml_width_x=5.,pml_width_y=5.),
  'pml36':dict(sj.CONFIGS['M'],pad=36,bc='BC_PML',pml_width_x=7.5,pml_width_y=7.5)}
def digest(x):return hashlib.sha256(x if isinstance(x,bytes) else x.encode('ascii')).hexdigest()
def frozen_text(path,txt):
    if path.exists():
        assert path.read_bytes()==txt,path
    else:path.write_bytes(txt)
@lru_cache(maxsize=24)
def pool_sha(f):return sha(f)
def linklocal(source,dest):
    if dest.exists():return
    assert source.resolve().is_relative_to(R)
    # NTFS imposes a per-file hard-link ceiling. Rotate among independent *new*
    # copies of exactly the same calibrated files before reaching the limit.
    if source.stat().st_nlink>=995 and source.parent==BASIS:
        parents=[P/'jobs'/f'v_{n}' for n in ('odd','P2C','P2F','V50A','V50D')]
        for folder in parents:
            alt=folder/source.name
            if alt.is_file() and alt.stat().st_nlink<995 and pool_sha(alt)==BH[source.name]:
                source=alt
                break
    try:os.link(source,dest)
    except OSError:shutil.copyfile(source,dest)
def safe_name(s):return re.sub('[^A-Za-z0-9_-]+','_',s)
def frame(name,seq,t,ref=False):
    cfg=CC[t];a=sj.job(name,seq,t,options=cfg,ref=ref,kind='reference' if ref else 'sample')
    assert 'launch_pathway = 1\nlaunch_type = LAUNCH_FILE\nlaunch_file = basis0.dat\n' in a['design']
    return a
def normal_case(root,group,name,t,seq,priority,*,title=None,refid=None,as_ref=False,details=None,raw=None,ram=None,mark=None,addfiles=None,threads=1,profile_dir=None):
    a=raw if raw is not None else frame(name,seq,t,as_ref)
    cfg=a['settings']
    ns=cfg['length_um']/cfg['dz']
    n=(1+int(math.ceil((2*cfg['pad']+2*cfg.get('pml_width_x',0))/cfg['dx'])))
    mem=ram or int(66+n*n*(115 if cfg.get('vector') else 82)/1048576+ns*.00004)
    mem=max(mem,82)
    rel=safe_name(mark or ((title or group)+'_'+name+'_'+t))
    assert len(rel)<66 and '..' not in rel
    target=root/'jobs'/rel
    target.mkdir(exist_ok=True,parents=True)
    if addfiles:
        for fn,p in addfiles.items():
            if not (target/fn).exists():shutil.copyfile(p,target/fn)
            assert sha(p)==sha(target/fn)
    source=profile_dir or BASIS
    hashes=BH if profile_dir is None else {k:sha(source/k) for k in BFILES}
    if profile_dir is not None:
        assert source.is_relative_to(R)
        details=dict(details or {},reference_basis_dir=source.relative_to(R).as_posix())
    for k in BFILES:
        linklocal(source/k,target/k)
        if profile_dir is not None:assert sha(target/k)==hashes[k]
    frozen_text(target/'design.ind',a['design'].encode('ascii'))
    ident='bpm_'+rel
    specs=dict(id=ident,lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads='+str(threads),*a['args']],
        cwd=target.relative_to(R).as_posix(),expects=a['expected'],priority=priority,ram=mem,threads=threads,
        timeout=108000 if t=='Z' or ns>400000 or cfg.get('wa_solve') else 43200,deps=[])
    meta=dict(id=ident,group=group,name=name,tier=t,ref=as_ref,reference=refid,sequence=seq,
        sequence_sha256=uid(seq) if seq else None,settings=cfg,cmd=specs['cmd'],
        design_sha256=digest(a['design']),basis_sha256=hashes,details=details or {},expected=a['expected'])
    frozen_text(target/'case.json',(json.dumps(meta,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf-8'))
    return specs
def archive_panel(root,stem,specs):
    assert len(specs)==len(set(x['id'].lower() for x in specs))>0
    designs=[]
    for spec in specs:
        d=R/spec['cwd'];a=jread(d/'case.json');cfg=a['settings']
        scale=(.25/cfg['dx']*cfg['pad']/24)**2
        if 'x_max' in cfg:
            scale=((cfg['x_max']-cfg['x_min'])*(cfg['y_max']-cfg['y_min']))/(48*48)*(.25/cfg['dx'])**2
        designs.append(dict(id=a['id'],category=a['group'],name=a['name'],tier=a['tier'],priority=spec['priority'],
            reference=a['reference'],is_reference=a['ref'],z_length_um=cfg['length_um'],dx_um=cfg['dx'],dz_um=cfg['dz'],
            transverse_half_width_um=cfg['pad'],m_equivalent_steps=cfg['length_um']/cfg['dz']*scale,
            design_sha256=a['design_sha256'],sequence_sha256=a['sequence_sha256'],cwd=spec['cwd']))
    cwrite(root/(stem+'_index.csv'),designs)
    q=root/(stem+'.queue.jsonl')
    queue(q if q.exists() else root/(stem+'.pending.jsonl'),specs)
    print(stem,len(specs),'M-equivalent Msteps',round(sum(r['m_equivalent_steps'] for r in designs)/1e6,3))
def from_geom(board,rid,route,f,sha_file):
    a=sp.derive(route['parts']);s=a['stats']
    assert route['route_id']==rid and s['n_arcs']<=16 and (s['r_min_mm'] or 15)>=15-1.e-7
    assert abs(sum(x[0] for x in a['sequence'])*.001-s['length_mm'])<1.e-7
    return a['sequence'],dict(board=board,route_id=rid,source_file=f.relative_to(V.parent).as_posix(),source_sha256=sha_file,
        route_sha256=uid(route),stats=s,analytic=a['analytic'],
        part_ends_um=np.cumsum([sp.part_length(t)*1000 for t in route['parts']]).tolist(),
        part_kinds=[t['kind'] for t in route['parts']])
def short_refs():
    specs=[]
    for tier,length,pri in [
         ('M',18000,13),('F',36000,15),('U',18500,16),('X',10700,18),('Z',5500,20)]:
        specs.append(normal_case(P,'ruler','local',tier,[[length,0,0]],pri,as_ref=True))
    return specs
def primary_cases():
    db=jread(G/'centerlines.json')
    sw={**jread(SW/'initial.json'),**jread(SW/'adaptive.json')}
    assert len(sw)==186
    assert len(db)==184
    v450=sj.vertical(450)
    specs=short_refs()
    for name,tier,pri in [('V450','M',14),('V450','F',15),('V450','U',17),('V450','X',18),('V450','Z',20),(h421,'F',17)]:
        seq=db[name]['sequence'] if name in db else v450
        specs.append(normal_case(P,'device',name,tier,seq,pri,refid='bpm_ruler_local_'+tier,details=dict(study='O2 grid and migration')))
    for t,pri in [('pml',15),('ftbc',16),('pml5',18),('pml75',18),('pmlWide',19),('wide',19)]:
        ref=normal_case(P,'ruler','V450',t,v450,pri,as_ref=True)
        specs+=[ref,normal_case(P,'device','V450',t,v450,pri+.1,refid=ref['id'],details=dict(study='O2 V450 boundary at fixed dx dz'))]
    # One complete E/F pair at each important disagreement, plus one fast small-angle test.
    short=min(sw,key=lambda k:sw[k]['stats']['length_mm'])[:-1]
    checks=[]
    for i,pair in enumerate((short,'sa73f055f7914','s63149b2a8702')):
        a,b=(sw[pair+tag] for tag in ('E','F'))
        gaps={k:math.dist(a['stats'][k],b['stats'][k]) for k in ('start_mm','end_mm','t_in','t_out')}
        assert max(gaps.values())<1e-8
        checks.append(dict(pair=pair,**gaps))
        for tag in ('E','F'):
            name=pair+tag
            row=sw[name]
            seq=row['sequence']
            assert sum(a[0] for a in seq)<211025
            ruler='bpm_ruler_local_M' if sum(a[0] for a in seq)<=18000 else 'bpm_ruler_route_M'
            specs.append(normal_case(B,'sweep',name,'M',seq,[14.5,17.5,18.5][i],refid=ruler,
                details=dict(pair=pair,family=tag,source_sha256=uid(row),geom_checks=gaps)))
    cwrite(B/'primary_pose_checks.csv',checks)
    archive_panel(P,'01_hot',[k for k in specs if k['cwd'].startswith(P.name)])
    archive_panel(B,'01_hot',[k for k in specs if k['cwd'].startswith(B.name)])
def primary_routes():
    specs=[];evidence=[]
    pred={(r['board'],int(r['route_id']),r['grid']):r for r in cread(WHO/'whole/matched/predictions.csv')}
    previous={(r['board'],int(r['route_id']),r['tier']):r for r in cread(WHO/'continuous_routes.csv') if r['scope']=='fund'}
    assert len(previous)==15 and len(pred)==32
    for tier in 'MF':
        specs.append(normal_case(B,'ruler','route',tier,[[211025,0,0]],17.1 if tier=='M' else 18.1,as_ref=True))
    jobs=[('O2',610,'M',18.2),('O0',610,'M',18.2),('O1',610,'M',18.3),
        ('Z2188',897,'F',18.4),('Z2188',637,'F',19.3),('Z2177',697,'F',19.4),
        ('Z1778',118,'F',19.5)]
    more=[]
    for board,rid,tier,priority in jobs:
        f=sp.BOARDS[board] if board.startswith('Z') else O/board/'routes_ramp.json'
        route=sp.routes(f)[rid-1];seq,metadata=from_geom(board,rid,route,f,sha(f))
        assert sum(x[0] for x in seq)<=211025
        if (board,rid,tier) in pred:assert uid(seq)==pred[board,rid,tier]['seq_key']
        if board=='O0':
            assert sha(f)==sha(sp.BOARDS['Z1778'])
            metadata['alias']='Z1778'
        name=f'{board}_{rid}'
        item=normal_case(B,'whole',name,tier,seq,priority,refid='bpm_ruler_route_'+tier,details=metadata)
        specs.append(item)
        evidence.append(dict(task_id=item['id'],board=board,route_id=rid,grid=tier,raw_route_hash=uid(route),sequence_sha256=uid(seq),length_mm=sum(x[0] for x in seq)/1000,arcs=metadata['stats']['n_arcs'],source_sha256=sha(f)))
    cwrite(B/'priority_geometry.csv',evidence)
    archive_panel(B,'02_routes',specs)
if __name__=='__main__':
    primary_cases();primary_routes()
