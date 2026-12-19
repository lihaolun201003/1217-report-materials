"""Read-only reconstruction of the stopped coherent stress plan. Register jobs via the central dispatcher."""
from audit_common import *
import ast
SPEC=RAW/'queues/wave_stress/plan.json'
LIB=RAW/'spectral/geometry/LIB.json'
CW=RAW/'spectral/conditional'
PAYLOAD=D/'wave_src'
BASE=('sem','sem_forward','common','field','sem_check','wave_stress')
def put_bytes(p,b):
    p.parent.mkdir(exist_ok=True,parents=True)
    if p.exists(): assert p.read_bytes()==b, p
    else:
        tmp=p.with_suffix(p.suffix+'.tmp')
        tmp.write_bytes(b);tmp.replace(p)
def checked_queue(fn,jobs):
    put_bytes(D/fn, b''.join((json.dumps(j,separators=(',',':'))+'\n').encode() for j in jobs))
def library():
    spec=jread(SPEC)
    lib=jread(LIB)['entries']
    by={}
    for e in lib:
        k=e['seq_key']
        assert uid(e['sequence'])==k
        if k in by:assert by[k]['sequence']==e['sequence']
        by[k]=e
    assert len(lib)==9427 and len(spec['seq_keys'])==len(by)==9372 and set(spec['seq_keys'])==set(by)
    return spec,lib,by
def qualify(r,key,e,f):
    assert key==r['seq_key']
    assert all(math.isfinite(v) for k,v in r.items() if k!='seq_key')
    assert abs(r['length_um']*.001-f*e['length_mm'])<2e-8
    assert r['rounding_integral_rad']<1e-9 and r['maximum_step_gain']<1e-7 and r['ref_fund']>.997
    assert 0<r['fund']<=r['guided']<=r['window']+1e-9 and r['window']<1.000001
    assert abs(r['fund']+r['end_x']+r['end_y']-r['guided'])<1e-10
    for t in ('fund','guided'):
        assert abs(-10*math.log10(r[t]/r['ref_'+t])-r[t+'_db'])<1e-11
def old_plan(level,case,spec):
    tag=level+'_'+case
    orig=CW/tag/'input.json'
    if orig.exists():p=jread(orig)
    else:
        assert tag=='h28w_scale_plus'
        p={**jread(CW/'h28w_scale_minus/input.json'),'factor':1.001,'case':'scale_plus'}
    assert (p['model'],p['level'],p['case'],p['paths'])==('coherent_fabrication_1',level,case,uid(spec['seq_keys']))
    for k,f in [('code','wave_stress'),('sem','sem'),('forward','sem_forward')]:assert p[k]==sha(S/f'scripts/{f}.py')
    return p
def prepare():
    spec,lib,by=library()
    files={}
    for k in BASE:
        p=S/f'scripts/{k}.py';dest=PAYLOAD/p.name
        put_bytes(dest,p.read_bytes())
        files[k]=sha(dest)
    index=[]
    controls=[];prod=[];missing=[]
    def chunk(jobid,plan,picks,control,dependencies,pri):
        d=D/'wave_jobs'/jobid
        data=dict(jobid=jobid,plan=plan,old_plan_sha256=uid(plan),files=files,control=control,picks=picks,
                  metadata=dict(frozen_library_sha256=sha(LIB),frozen_plan_sha256=sha(SPEC)))
        put_bytes(d/'input.json',(json.dumps(data,separators=(',',':'))+'\n').encode())
        job=dict(id=jobid,lane='num',cmd=['python','-B','../../wave_worker.py'],cwd=d.relative_to(D.parent).as_posix(),
                 expects=['result.json'],priority=pri,ram=(400 if plan['level']=='h28w' else 310),threads=1,
                 timeout=14400,deps=dependencies,group='wave_num',limit=2)
        (controls if control else prod).append(job)
    for lev,case in spec['jobs']:
        tag=lev+'_'+case; plan=old_plan(lev,case,spec)
        expected=uid(plan)
        samples=[]
        for n in range(147):
            keys=spec['seq_keys'][n*64:(n+1)*64]
            p=CW/tag/f'batch{n:03d}.json'
            old=dict(tag=tag,batch=n,n=len(keys),protocol=expected,input_path=str(p),first_seq=keys[0],last_seq=keys[-1])
            if p.is_file():
                y=jread(p); assert y['identity']==expected and len(y['rows'])==len(keys)
                for row,key in zip(y['rows'],keys):
                    qualify(row,key,by[key],plan['factor'])
                if tag in ['h24w_scale_plus','h28w_scale_minus'] and n in [0,79,135]:
                    samples.append(dict(entry=by[keys[10]],old=y['rows'][10],old_path=str(p),old_sha256=sha(p)))
                index.append(dict(**old,state='ARCHIVED_RAW_REPLAY_OK',sha256=sha(p)))
            else:
                assert case=='scale_plus'
                jobid='audit_wave_'+lev+'_'+str(n).zfill(3)
                deps=['audit_wave_test_'+lev+'_scale_plus']
                if lev=='h28w':deps+=['audit_wave_test_h28w_scale_minus']
                chunk(jobid,plan,[dict(entry=by[k]) for k in keys],False,deps,42+n/1000.)
                index.append(dict(**old,state='MISSING_AT_FREEZE',new_job=jobid))
                missing.extend(dict(tag=tag,batch=n,position=i+n*64,seq_key=k,job=jobid,route_example=by[k]['id']) for i,k in enumerate(keys))
        if tag in ['h24w_scale_plus','h28w_scale_minus','h28w_scale_plus']:
            chunk('audit_wave_test_'+tag,plan,samples,True,[],15.9)
    assert len(missing)==10040 and len(controls)==3 and len(prod)==158
    cwrite('wave_legacy_batches.csv',index);cwrite('wave_missing_10040.csv.gz',missing)
    jwrite('WAVE_PLAN.json',dict(legacy_pairs=149952,legacy_complete=149952-len(missing),missing=len(missing),
           missing_by_tag=Counter(v['tag'] for v in missing),jobs=len(prod),controls=len(controls),workers_sha256=sha(D/'wave_worker.py'),
           frozen_plan=dict(path=str(SPEC),sha256=sha(SPEC)),frozen_library=dict(path=str(LIB),sha256=sha(LIB)),sources=files))
    checked_queue('wave_controls.queue.jsonl',controls)
    checked_queue('wave_production.queue.jsonl',prod)
    print(len(missing),'missing cases',len(prod),'jobs registered')
if __name__=='__main__':prepare()

