"""A single central-scheduler job. No dispatch, no shared or historical writes.
Reuses the exact frozen spectral model and transformation class.
"""
from wave_prepare import *
import time
def run():
    start=time.perf_counter()
    plan_in=jread('input.json')
    jobid=plan_in['jobid']
    assert Path.cwd().resolve()==D/'wave_jobs'/jobid
    assert all(os.environ[k]=='1' for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'))
    for f,digest in plan_in['files'].items():assert sha(PAYLOAD/(f+'.py'))==digest
    os.environ['SP3D']=str(Path.cwd())
    sys.path.insert(0,str(PAYLOAD))
    import numpy as np, scipy
    import sem_forward as model
    from common import jwrite as output
    # Execute only the audited formula definitions, with no queue runners or historical-side file output.
    space=dict(ForwardSolver=model.ForwardSolver,root=model.root,np=np,guard=lambda:None)
    for filename,symbols in [('wave_stress',['Wave','sequence']),('sem_check',['d4'])]:
        p=PAYLOAD/(filename+'.py'); tree=ast.parse(p.read_text(encoding='utf-8-sig'))
        tree.body=[x for x in tree.body if isinstance(x,(ast.FunctionDef,ast.ClassDef)) and x.name in symbols]
        assert len(tree.body)==len(symbols)
        exec(compile(tree,str(p),'exec'),space)
    p=plan_in['plan']
    assert uid(p)==plan_in['old_plan_sha256']
    assert p['case'] in ('scale_plus','scale_minus')
    cfg=model.CONFIGS[p['level']];factor=p['factor']
    assert cfg.slug()==p['config'] and factor==dict(scale_plus=1.001,scale_minus=.999)[p['case']]
    s=space['Wave'](cfg,factor)
    control=plan_in['control']
    d4=space['d4'](s) if control else []
    straight=s.run([[230000.,0.,0.]])
    assert max(abs(straight[k]) for k in ('fund_db','guided_db','window_db'))<1e-6 and straight['ref_fund']>.997
    assert s.info['gap_to_fourth']>0 and s.info['nxy'] in (24,28)
    print(jobid,utc(),'control',control,'n',len(plan_in['picks']),'guide',s.info,flush=True)
    values=[]; witness=[]
    for i,rec in enumerate(plan_in['picks']):
        e=rec['entry']; k=e['seq_key']
        assert uid(e['sequence'])==k
        r=dict(seq_key=k,**s.run(space['sequence'](e['sequence'],factor)))
        qualify(r,k,e,factor)
        values.append(r)
        if control:
            old=rec['old']
            assert old['seq_key']==k
            diff={field:abs(old[field]-r[field]) for field in old if field not in ('seq_key','elapsed_s')}
            print('witness',k,max(diff.values()),flush=True)
            assert max(diff.values())<1e-7
            witness.append(dict(seq_key=k,diff=diff))
        if (i+1)%16==0:print('done',i+1,utc(),flush=True)
    output(Path.cwd()/'result.json',dict(job=jobid,identity=uid(p),control=control,guide=s.info,straight230=straight,d4=d4,
        source_sha256=sha(__file__),input_sha256=sha('input.json'),protocol=p,rows=values,witness=witness,operators=s.events,
        versions=dict(numpy=np.__version__,scipy=scipy.__version__,python=sys.version),seconds=time.perf_counter()-start,utc=utc()),None)
    print('verified',jobid,len(values),utc())
if __name__=='__main__':run()

