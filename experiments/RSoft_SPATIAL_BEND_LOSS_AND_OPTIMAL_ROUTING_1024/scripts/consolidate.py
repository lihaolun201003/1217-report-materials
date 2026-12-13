"""Sequence checks and reductions of already completed jobs. Never launches
a solver, changes the finite candidate library, or searches for a routing.
The public CLI lists the archived plan only. See REPRODUCE.md for checks.
"""
from common import *
import argparse,re
from collections import Counter

REPORT=S/'queues'/'consolidate'
ORDER={
    'crossing':[
        'cross_curves --final','cross_budget','cross_final --refresh','event_trace',
        'junction_reduce','curve_pressure --tail','cross_final --final','event_trace',
        'fig_crossing'],
    'measurements':[
        'postbeam --export','decks --build','decks','boundary_panel --report',
        'refine_numerics --report','vertical_extrema --final','midplane_test --collect --verify',
        'scalar_catalog --verify','numerics','real_tables','plane_basis --final',
        'catalog_audit','roll_test --final','phasecheck','phase_outliers --final',
        'vertical_parity --final','symmetry --final','axis_traces --final','catalog_followup --final',
        'meter_edges --final'],
    'sweep':[
        'numerics --sweep','controlled_analysis','peak --collect','real_alternatives --final',
        'site_joint --analyze','models','validation_audit'],
    'library':[
        'planar_sign --final','planar_validate','build_db','build_db --verify','database_test'],
    'accounting':[
        'board','catalog_audit --boards','additivity','history_report --final','prospective --score',
        'dynamic_score --parts --final','whole_extremes --final',
        'sem_analysis --direct s24w s28w s32w s24_3 h24w h28w h32w','coherence_report --final'],
}
def sequence(stage):
    for label in stage:
        for ix,token in enumerate(ORDER[label],1):
            k,*args=token.split()
            command=['scripts/'+k+'.py',*args]
            assert (ROOT/command[0]).is_file() and not any(x=='--run' for x in args)
            yield label,ix,command

def scheduled():
    q=S/'queues'
    # Distinct jobs in this common root are shared by preloads and
    # ordinary workers. Count the *requested output* once, not attempts.
    groups=['beam_mode','extension','joint_controls','refine_numerics',
            'history_checks','vertical_extrema','catalog_refine']
    expected=set();missing=Counter();queue=[]
    for name in groups:
        plans=jread(q/name/'plan.json')
        for a in plans:
            code=(a['name'],a['tier'])
            assert code not in expected,(name,code)
            expected.add(code)
            matches=list((S/'beam_mode'/code[0]/code[1]).glob('*/success.json'))
            if not matches:missing[name]+=1;continue
            assert len(matches)==1,(name,code)
            f=matches[0]
            plan=jread(f.parent/'input.json')
            assert plan['design']==a['design'] and plan['args']==a['args'] and plan['settings']==a['settings']
            assert jread(f)['key'][:16]==f.parent.name
            queue.append((name,code,f))
    print('requested',len(expected),'present',len(queue),'remaining',dict(missing),flush=True)
    return missing

def inspect(label):
    def n(rel):return len(cread(ROOT/rel))
    if label=='crossing':
        assert n('03_real_geometry_simulations/planar_crossing/curvature_panel/native/response.csv')==12
    elif label=='measurements':
        if scheduled():raise RuntimeError('Not all requested native outputs exist')
    elif label=='sweep':
        assert n('numerical_convergence.csv')==398
        assert sum(v['tier'] in ('sweep','adaptive') for v in cread(ROOT/'03_real_geometry_simulations/beam_pairs.csv'))==186
    elif label=='library':
        assert n('numerical_convergence.csv')==398 and n('model_validation.csv')==120
        from curve_pressure import pressures
        assert len(pressures())>0
    elif label=='accounting':
        from board import release
        assert jread(ROOT/'08_optical_database_v3/standalone_check.json')['release']==release()

def execute(phases,restart=None):
    REPORT.mkdir(exist_ok=True,parents=True)
    seq=list(sequence(phases))
    skip=0
    if restart:
        skip,=[k for k,(label,ix,cmd) in enumerate(seq) if label+'.'+str(ix)==restart]
    prev=None
    for label,ix,cmd in seq[skip:]:
        if prev!=label:inspect(label)
        prev=label
        stamp=label+'.'+str(ix)
        log=REPORT/(stamp+'_'+str(time.time_ns())+'.log')
        t=time.monotonic()
        record=dict(stage=label,index=ix,utc=utc(),command=cmd,script_sha256=sha(ROOT/cmd[0]),raw=log.relative_to(S).as_posix())
        jwrite(REPORT/'active.json',record)
        print(record['utc'],stamp,*cmd,flush=True)
        with log.open('wb') as f:
            result=subprocess.run([sys.executable,'-u',*cmd],cwd=ROOT,stderr=subprocess.STDOUT,stdout=f,
                env=dict(os.environ,PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
        record.update(end=utc(),elapsed_s=round(time.monotonic()-t,3),exit_code=result.returncode,log_sha256=sha(log))
        jwrite(REPORT/'active.json',record)
        with (REPORT/'journal.jsonl').open('a',encoding='utf-8') as f:
            f.write(json.dumps(record,ensure_ascii=False)+'\n')
        if result.returncode:
            print(log.read_text(encoding='utf-8',errors='replace')[-1800:],flush=True)
            raise RuntimeError('step failed, rerun with --from-step '+stamp)
        print(record['end'],stamp,'passed',record['elapsed_s'],flush=True)
    if 'crossing' in phases:
        from curve_pressure import pressures
        assert len(pressures())>0
    if 'accounting' in phases:
        from board import require_accepted
        g=require_accepted();print('verified optical inputs',g['release'])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep Python assertions enabled')
    p=argparse.ArgumentParser()
    p.add_argument('--stage',choices=list(ORDER),nargs='+')
    p.add_argument('--from-step')
    p.add_argument('--ready',action='store_true')
    p.add_argument('--list',action='store_true')
    a=p.parse_args()
    if a.ready or a.from_step or (a.stage and not a.list):
        p.error('Archived pre-freeze plan. Only --list is enabled for this release. Read REPRODUCE.md for offline audits.')
    if a.list or not (a.stage or a.ready):
        for label,ix,cmd in sequence(a.stage or ORDER):print(label+'.'+str(ix),*cmd)
    elif a.stage:execute(a.stage,a.from_step)

