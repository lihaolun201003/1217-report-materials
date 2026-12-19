"""Recover native controls that never entered the 1,577-key lock.
This script prepares inputs only. A queue is atomically published only on --publish.
"""
from audit_common import *
import shutil,contextlib
sys.dont_write_bytecode=True
for bind in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[bind]='1'
R=D.parent
B=R/'06_SPATIAL_BEND_CONVERGENCE'
sys.path[:0]=[str(S/'scripts'),str(B)]
import plane_sweep as ps,footprint_native as fn,native_queue as nq
BASE=B/'jobs/v_even'
BASIS={f'basis{i}.dat':sha(BASE/f'basis{i}.dat') for i in range(3)}
assert BASIS==jread(BASE/'archive.json')['execution']['basis_sha256']
def fixed(dest,raw):
    assert dest.resolve().is_relative_to(D)
    draft='--refresh-unpublished' in sys.argv and not (D/'extra_native.queue.jsonl').exists() and dest.name in ('pairing.json','extra_native.pending.jsonl')
    if dest.exists() and not draft:assert dest.read_bytes()==raw,dest
    else:
        temp=dest.with_suffix('.tmp'+str(os.getpid()))
        temp.write_bytes(raw);temp.replace(dest)
def linkbases(dest):
    for name,h in BASIS.items():
        tmp=D/'extra_native'/name
        if not tmp.exists():fixed(tmp,(BASE/name).read_bytes())
        assert sha(tmp)==h
        if not (dest/name).exists():
            try:os.link(tmp,dest/name)
            except OSError:shutil.copyfile(tmp,dest/name)
        assert sha(dest/name)==h
def main():
    control=ps.DIR/'protocol.json'
    assert control.is_file() and fn.PROTOCOL.is_file()
    for p in (ps,fn):assert not list((RAW/p.LABEL).glob('*/*/*/attempt-*/execution.json'))
    with contextlib.redirect_stdout(io.StringIO()):
        plans,rot=ps.designs();db,foo=fn.work()
    assert uid(rot)==jread(control)['spec']['native']
    assert uid(foo)==jread(fn.PROTOCOL)['spec']['jobs']
    assert len(rot)==13 and len(foo)==43
    geometry={x['name']:x for x in cread(ps.DIR/'geometry.csv')}
    centers=jread(ps.G/'centerlines.json')
    full=[]
    nominal={}
    for a in rot:
        t=a['tier'][-1];meta=geometry[a['name']]
        assert uid(a['sequence'])==meta['sequence_sha256']
        seq=centers[meta['id']]['sequence']
        b=nq.job(meta['id'],seq,t)
        assert b['settings']==a['settings']
        h=sha(b['design'].encode())
        nominal[h]=(b,dict(id=meta['id'],board=meta['board'],route_id=meta['route_id']))
        full.append(('orientation',a,meta,h))
    selection=jread(fn.PROTOCOL)['spec']['selection']
    for a in foo:
        meta=db[a['name']]['meta'].copy()
        assert uid(a['sequence'])==meta['sequence_sha']
        meta['selection']=selection.get(meta['pair'],{'reason':'offgrid'})['reason']
        full.append(('footprint',a,meta,None))
    full.extend(('nominal',a,m,None) for a,m in nominal.values())
    backlog=cread(B/'dispatcher_costs.csv')
    references=[v for v in backlog if v['category']=='ruler' and v['tier'] in ('M','F')]
    pool=defaultdict(list);seeking={sha(a['design'].encode()) for purpose,a,meta,pin in full}
    lengths={round(a['settings']['length_um'],2) for purpose,a,meta,pin in full}
    for v in backlog:
        if not v['z_length_um'] or round(float(v['z_length_um']),2) not in lengths or v['category'] in ('threads','ruler'):continue
        p=R/v['cwd']/'case.json'
        if not p.exists():continue
        data=jread(p)
        h=data.get('design_sha256')
        if h not in seeking:continue
        if data['basis_sha256']!=BASIS:continue
        assert sha(p.parent/'design.ind')==h,p
        pool[h].append(v)
    frozen={r['design_sha256'] for r in rows(D/'frozen_947_audit.csv')}
    rows_out=[];jobs=[];checks=[];lookup={}
    store=D/'extra_native';store.mkdir(exist_ok=True)
    for purpose,a,meta,pin in full:
        t=a['tier'][-1];name=a['name']
        h=sha(a['design'].encode())
        stamp='audit_'+purpose+'_'+name+'_'+t
        assert re.fullmatch('[A-Za-z0-9_-]+',stamp)
        assert not a['ref'] and a['threads']==1 and a['args']==['monitor_step_size='+str(a['settings']['dz'])]
        z=a['settings']['length_um']
        target=min((v for v in references if v['tier']==t and float(v['z_length_um'])>=z),key=lambda v:float(v['z_length_um']))
        y=jread(R/target['cwd']/'case.json')
        assert y['ref'] and all(a['settings'][k]==y['settings'][k] for k in ('pad','dx','dz'))
        assert y['basis_sha256']==BASIS and y['cmd'][6:]==a['args']
        alias=False
        if pool[h]:
            v=pool[h][0]
            d=R/v['cwd'];rid=v['id']
            assert jread(d/'case.json')['cmd'][6:]==a['args'] and jread(d/'case.json')['settings']==a['settings']
            alias=True
        elif h in lookup:
            d,rid=lookup[h];alias=True
        else:
            d=store/stamp[6:];rid=stamp
            d.mkdir(exist_ok=True)
            linkbases(d)
            fixed(d/'design.ind',a['design'].encode())
            cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1',*a['args']]
            spec=dict(id=rid,lane='cpu',cmd=cmd,cwd=d.relative_to(R).as_posix(),expects=a['expected'],priority=23 if purpose=='nominal' else 24,ram=110,threads=1,timeout=43200,deps=[])
            desc=dict(id=rid,group=purpose,name=name,tier=t,source_tier=a['tier'],ref=False,reference=target['id'],sequence=a['sequence'],sequence_sha256=uid(a['sequence']),
                settings=a['settings'],cmd=cmd,design_sha256=h,basis_sha256=BASIS,details=meta,expected=a['expected'])
            fixed(d/'case.json',(json.dumps(desc,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode())
            jobs.append(spec)
        lookup[h]=d,rid
        verify_id='audit_check_'+stamp[6:]
        out=store/('check_'+stamp[6:]);out.mkdir(exist_ok=True)
        refpath=(R/target['cwd'])
        info=dict(id=stamp,solver_id=rid,group=purpose,tier=t,name=name,settings=a['settings'],sequence_sha256=uid(a['sequence']),basis_sha256=BASIS,meta=meta,
          design_sha256=h,solver_cwd=d.relative_to(R).as_posix(),ruler=target['id'],ruler_cwd=target['cwd'],ruler_ind_sha256=y['design_sha256'],
          nominal_ind_sha256=pin,check_id=verify_id,check_cwd=out.relative_to(R).as_posix(),already_planned=alias,in_947=h in frozen)
        fixed(out/'pairing.json',(json.dumps(info,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode())
        checks.append(dict(id=verify_id,lane='post',cmd=['python','-B','../../extra_measure.py'],cwd=out.relative_to(R).as_posix(),expects=['measurement.json'],priority=19,ram=225,threads=1,timeout=1800,deps=[rid,target['id']]))
        rows_out.append(info)
    assert len({v['id'] for v in rows_out})==len(rows_out)
    cwrite('extra_native_manifest.csv',rows_out)
    report=dict(protocols={str(p):sha(p) for p in (control,fn.PROTOCOL,fn.DIR/'locked.csv',ps.DIR/'geometry.csv',ps.G/'centerlines.json',S/'scripts/plane_sweep.py',S/'scripts/footprint_native.py')},
        orientation_sha=uid(rot),footprint_sha=uid(foo),obligations=len(full),roles=Counter(x['group'] for x in rows_out),tier=Counter(x['tier'] for x in rows_out),
        distinct_inputs=len(seeking),reused=sum(x['already_planned'] for x in rows_out),solver_jobs=len(jobs),post_jobs=len(checks),
        in_947=sum(x['in_947'] for x in rows_out),aux=BASIS,new_solver_steps=sum(round(x['settings']['length_um']/x['settings']['dz']) for x in rows_out if not x['already_planned']))
    jwrite('EXTRA_NATIVE_PLAN.json',report)
    print({k:v for k,v in report.items() if k not in ('protocols','aux')},flush=True)
    raw=''.join(json.dumps(x,ensure_ascii=False,separators=(',',':'))+'\n' for x in jobs+checks).encode()
    fixed(D/'extra_native.pending.jsonl',raw)
    if '--publish' in sys.argv:
        assert (D/'extra_measure.py').exists()
        fixed(D/'extra_native.queue.jsonl',raw)
if __name__=='__main__':main()

