"""One scheduled, single-thread independent FFT batch. It never launches child solvers.
Only verified immutable straight-prefix records are shared. Each case has a checkpoint.
"""
from pathlib import Path
import json,math,sys,os,time,traceback
from prepare_migration import S,P,R,V,sha
sys.dont_write_bytecode=True
sys.path.insert(0,str(V/'scripts'))
from common import jread,jwrite,uid,utc
from field import Config,run_pair
from planar import Even
import numpy as np
from functools import lru_cache
@lru_cache(maxsize=2)
def solver(config):
    return Even(Config(**json.loads(config)))
def single(item):
    family=item['family'];op=item['scenario']
    cfg=item['cfg']; seq=item.get('seq')
    if family in ('process_3d','mechanism','check_3d'):
        observed,trace=run_pair(seq,Config(**cfg),trace=item.get('trace',False))
        for s in ('sample','reference'):
            q=observed[s]
            assert 0<q['fund']<=q['guided']+1e-9<=q['window']+2e-9<=1+5e-9
            assert abs(q['length_um']-2*cfg['lead']-sum(p[0] for p in seq))<1e-6
            assert q['eigen_residual']<1e-8 and q['odd_odd_eigen']<0
        assert max(abs(observed[k+'_db']) for k in ('fund','guided','window'))<200
        if trace:
            np.savez_compressed('trace_'+item['key']+'.npz',**trace)
            observed['trace_sha256']=sha(Path('trace_'+item['key']+'.npz'))
        return dict(raw=observed,values={item['name']:[observed[s+'_db'] for s in ('fund','guided')]})
    assert family in ('planar_F','process_planar','check_planar')
    e=solver(json.dumps(cfg,sort_keys=True))
    if item['type']=='prefix':
        ends=item['ends']
        arc=e.series(item['k_um'],ends)
        ref=item['ref']
        if family=='check_planar':
            for L,n in ends:
                direct=e.group([[L/1000,0]],True)
                assert max(abs(float(x)-float(y)) for x,y in zip(direct,ref[n]))<1e-9
    elif item['type']=='one':
        n=item['name']
        arc={n:e.group(seq)}
        ref=item['ref']
    else:
        assert len(seq)>1
        n=item['name']
        arc={n:e.group(seq)}
        ref={n:e.group(seq,True)}
    assert arc.keys()==ref.keys()
    values={}
    for n,a in arc.items():
        assert min(a)>0 and max(a)<1+2e-9 and min(ref[n])>0 and max(ref[n])<1+2e-9
        values[n]=[-10*math.log10(x/y) for x,y in zip(a,ref[n])]
    return dict(raw=dict(sample=arc,reference=ref),values=values)
def run():
    d=Path.cwd()
    assert d.is_relative_to(P/'numeric')
    job=jread(d/'input.json')
    for n,h in job['source'].items():
        assert sha(V/'scripts'/n)==h,(n,h)
    completed=[]
    for x in job['items']:
        key=x['key']
        assert key==uid({k:v for k,v in x.items() if k!='key'})
        p=d/('out_'+key[:20]+'.json')
        if p.exists():
            r=jread(p);assert r['key']==key and r['verified']
            completed.append(dict(key=key,path=p.name,sha256=sha(p)))
            continue
        t0=time.monotonic()
        start=utc()
        result=single(x)
        err=None
        if 'compare' in x:
            err=max(abs(a-b) for k in result['values'] for a,b in zip(x['compare'][k],result['values'][k]))
            assert err<=1.e-8,('historical independent-pair mismatch',err)
        r=dict(key=key,source=job['source'],name=x['name'],family=x['family'],scenario=x['scenario'],
               start_utc=start,end_utc=utc(),elapsed_s=round(time.monotonic()-t0,4),verified=True,
               max_replay_error_db=err,**result)
        jwrite(p,r)
        completed.append(dict(key=key,path=p.name,sha256=sha(p)))
        print(utc(),r['name'],r['scenario'],r['elapsed_s'],len(result['values']),err,flush=True)
    jwrite(d/'complete.json',dict(items=completed,source=job['source'],code_sha256=sha(Path(__file__)),time=utc()))
if __name__=='__main__':run()
