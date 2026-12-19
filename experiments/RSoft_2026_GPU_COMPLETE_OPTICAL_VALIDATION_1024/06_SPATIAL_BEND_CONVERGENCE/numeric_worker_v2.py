"""Second implementation restricted to prequalified unstarted 3D-process jobs.
The device still follows field.integrate on the full mesh. Only a centered
straight reference in the double-even scalar sector may be reduced.
"""
from pathlib import Path
import sys,os,time,json,traceback,math
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
sys.dont_write_bytecode=True
from prepare_migration import P,V,sha
sys.path.insert(0,str(V/'scripts'))
from common import uid,jread,utc
from field import Config,run_pair
from quarter_reference import paired
sys.path.insert(0,str(P.parent/'17_AUTOMATION'))
from record import save
def execute(authorized,d,gate,digest):
    source=jread(d/'input.json')
    for n,h in source['source'].items():assert sha(V/'scripts'/n)==h
    assert sha(P/'quarter_reference.py')==gate['quarter_sha']
    assert sha(Path(__file__))==gate['v2_sha'] and sha(P/'numeric_worker.py')==gate['dispatcher_sha']
    assert authorized['input_sha']==sha(d/'input.json') and authorized['keys']==[v['key'] for v in source['items']]
    version=dict(dispatcher_sha=gate['dispatcher_sha'],worker_sha=gate['v2_sha'],quarter_sha=gate['quarter_sha'],
          qualification=digest,validation_sha=gate['validation_sha'],device_engine='historical full FFT field.integrate',
          reference_basis='quarter-domain DCT-II with both reflections even',previous_worker=gate['v1_sha'])
    completed=[]
    for x in source['items']:
        key=x['key'];cfg=x['cfg'];assert key==uid({k:v for k,v in x.items() if k!='key'})
        assert x['family']=='process_3d' and not x.get('trace') and cfg in gate['calibrated_cfg']
        p=d/('out_'+key[:20]+'.json')
        if p.exists():
            r=jread(p)
            assert r['key']==key and r['verified'] and r['numerics']==version
        else:
            t0=time.monotonic();start=utc();fallback=None
            try:
                observed,_=paired(x['seq'],Config(**cfg))
            except (AssertionError,FloatingPointError,ArithmeticError,ValueError) as exc:
                # Do not let a failed symmetry check hide evidence or stall other valid measurements.
                file=d/('quarter_retry_'+key[:20]+'.json')
                save(file,dict(key=key,reason=repr(exc),traceback=traceback.format_exc(),time=utc(),numerics=version))
                fallback=dict(path=file.name,sha256=sha(file))
                observed,_=run_pair(x['seq'],Config(**cfg),trace=False)
            for k in ('sample','reference'):
                q=observed[k]
                assert 0<q['fund']<=q['guided']+1e-9<=q['window']+2e-9<=1+5e-9
                assert abs(q['length_um']-2*cfg['lead']-sum(v[0] for v in x['seq']))<1e-6
                assert q['eigen_residual']<1.e-8 and q['odd_odd_eigen']<0
            assert max(abs(observed[k+'_db']) for k in ('fund','guided','window'))<200
            vals={x['name']:[observed[s+'_db'] for s in ('fund','guided')]}
            r=dict(key=key,source=source['source'],name=x['name'],family=x['family'],scenario=x['scenario'],
               start_utc=start,end_utc=utc(),elapsed_s=round(time.monotonic()-t0,4),verified=True,max_replay_error_db=None,
               raw=observed,values=vals,numerics=version,full_domain_fallback=fallback)
            save(p,r)
            print(utc(),r['name'],r['scenario'],r['elapsed_s'],'fallback' if fallback else 'verified_double_even',flush=True)
        completed.append(dict(key=key,path=p.name,sha256=sha(p)))
    save(d/'complete.json',dict(items=completed,source=source['source'],code_sha256=version['worker_sha'],numerics=version,time=utc()))
