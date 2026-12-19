"""Phase 5 B oblique straight launch controls. Prepare for the central resource queue only."""
from audit_common import *
import shutil
R=D.parent;B=P/'B_planar_single_arc';HERE=D/'B_oblique'
def fixed(p,b):
    if isinstance(b,str):b=b.encode('utf-8')
    p.parent.mkdir(exist_ok=True,parents=True)
    if p.exists():assert p.read_bytes()==b,p
    else:
        t=p.with_suffix('.tmp');t.write_bytes(b);t.replace(p)
def jobs():
    old=jread(B/'native_oblique_straight_calibration.json')
    assert old['criterion_for_launch']==.98
    tasks=[];manifest=[];controls=[]
    for r in old['cases']:
        angle=r['angle_deg'];sign={None:'tilt',1:'plus',-1:'minus'}[r.get('carrier_sign')]
        source=B/r['path'];rec=jread(source/'execution.json')
        assert rec['return_code']==0
        cfg=rec['parameters'];raw=(source/'design.ind').read_bytes()
        assert sha(raw)==cfg['design_sha256']
        for name,sig in cfg['basis_sha256'].items():assert sha(source/name)==sig
        match=re.search(rb'(?m)^launch_field 1\n([\s\S]*?)^end launch_field\n',raw)
        assert match
        lines=match[1].replace(b'\t',b'')
        assert b'launch_file = 'in lines and b'launch_type = LAUNCH_FILE'in lines
        control=dict(angle_deg=angle,declared=sign,legacy_path=source,legacy_mon_sha256=sha(source/'out.mon'),
               legacy_fld_sha256=sha(source/'out.fld'),input_fraction=r['input_fundamental_fraction'],
               terminal_fraction=r['output_fundamental_fraction'],intraguide_legacy_db=r['intraguide_fundamental_change_db'])
        controls.append(control)
        for variant in (['local','global','fine','no_extra_tilt']if sign!='tilt' else ['local','global','fine']):
            scope='local'if variant=='local'else'global';grid=.5;step=cfg['step_z_um'];z=cfg['endpoint_um']
            deck=raw
            if scope=='global':
                stem=lines+(b'launch_tilt = 0\nlaunch_align_file = 0\n' if variant=='no_extra_tilt'else b'')
                deck=stem+raw.replace(match[0],b'')
                assert deck.removeprefix(stem)==raw.replace(match[0],b'')
            if variant=='fine':
                grid=.25;step=z/math.ceil(z/.5)
                for param,val in [('grid_size',grid),('grid_size_y',grid),('step_size',step)]:
                    deck,n=re.subn(rb'(?m)^'+param.encode()+rb' = [0-9.]+$',f'{param} = {val}'.encode(),deck);assert n==1
            name=f'audit_oblique_{angle}_{sign}_{variant}';folder=HERE/name
            fixed(folder/'design.ind',deck)
            for f,h in cfg['basis_sha256'].items():
                cached=HERE/'library'/h;fixed(cached,(source/f).read_bytes())
                if not (folder/f).exists():
                    try:os.link(cached,folder/f)
                    except OSError:shutil.copyfile(cached,folder/f)
                assert sha(folder/f)==h
            info=dict(id=name,cwd=folder.relative_to(R).as_posix(),**control,variant=variant,declaration=scope,grid_um=grid,
                    step_um=step,nominal_z_um=z,source_design_sha256=cfg['design_sha256'],design_sha256=sha(deck),
                    auxiliary=cfg['basis_sha256'],angle_projection='as archived, scalar BPM',historical_launch_gate=.98)
            manifest.append(info)
            fixed(folder/'setup.json',json.dumps(info,ensure_ascii=False,indent=2,default=str)+'\n')
            tasks.append(dict(id=name,cwd=info['cwd'],lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'],
                     expects=['out.mon','out.fld','log.txt'],threads=1,native_threads=1,profile='home',ram=130 if grid==.5 else 174,
                     timeout=5400,priority=(16.84 if grid==.5 else 23.15)+.0001*len(tasks),group='audit_oblique',limit=2,deps=[]))
    for a in [2,5]:
        same=[r for r in controls if r['angle_deg']==a]
        assert len(same)==3 and len({r['legacy_mon_sha256']for r in same})==len({r['legacy_fld_sha256']for r in same})==1
    assert len(tasks)==22
    case_ids=[t['id']for t in tasks]
    folder=HERE/'read';folder.mkdir(exist_ok=True,parents=True)
    tasks.append(dict(id='audit_oblique_compare',cwd=folder.relative_to(R).as_posix(),lane='post',
            cmd=['python','-B','../../oblique_read.py'],expects=['reduction.json'],threads=1,priority=17.,ram=290,
            deps=case_ids,timeout=1800,group='audit_oblique_reduce',limit=1))
    cwrite('source/B_historical_oblique.csv',controls)
    cwrite('source/B_oblique_manifest.csv',manifest)
    jwrite('source/B_OBLIQUE_PLAN.json',dict(legacy_cases=6,distinct_monitor_sha256=2,distinct_field_sha256=2,new_tasks=22,
        launch_criterion=.98,carrier_scope='A local-only and global-only declaration for each of the six historical inputs, a joint mesh and step refinement for each global version, and four explicit-carrier cases with automatic source alignment and tilting disabled.'))
    if '--register'in sys.argv:
        assert (D/'oblique_read.py').exists()
        fixed(D/'oblique.queue.jsonl',''.join(json.dumps(t,separators=(',',':'))+'\n'for t in tasks))
    print(len(tasks),max(t['ram']for t in tasks))
if __name__=='__main__':jobs()
