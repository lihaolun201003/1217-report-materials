"""Change one numerical control at a time on the same 269 preselected contact pairs."""
from board_base import *
from near_refine import ORIGIN,Engine,apply,MODELS
from sem_forward import ForwardConfig,CONFIGS
from dataclasses import asdict,replace
import numpy as np
from numpy.linalg import norm
from functools import lru_cache
VARIANTS={'d36':(36,{},'retained dimension 32 to 36'),
  'halved':(32,dict(absorption=.045),'absorber strength 0.090 to 0.045'),
  'doubled':(32,dict(absorption=.18),'absorber strength 0.090 to 0.180'),
  'wider':(32,dict(half=48.),'half window 40 to 48 um. cap 16 um, therefore absorber onset 24 to 32 um'),
  'thicker':(32,dict(half=48.,cap=24.),'half window 40 to 48 um. absorber onset unchanged at 24 um, cap 16 to 24 um'),
  'd40':(40,{},'retained dimension 32 to 40')}
def plan(batch,variants):
    return feed(batch,[(f'spot_variant_{key}','near_variant.py',[key],
       ['contacts.csv','checks.json','source.csv','operators.csv','complex.npz'],
       dict(lane='num',group='board_near_fields',ram=1200 if key in ('d36','d40')else 790,limit=1,priority=24.61+.01*j,
          deps=['board_spot_basis_32'],timeout=28800))for j,key in enumerate(variants)])
def run(key):
    n,changes,meaning=VARIANTS[key]
    nominal=CONFIGS['s32w'];case=replace(CONFIGS[f's{n}w'],**changes)
    cfg=ForwardConfig(**asdict(case));assert cfg.slug()==case.slug() and cfg.slug()!=nominal.slug()
    # Registry is local to this Python worker. The historical read-only files stay unchanged.
    CONFIGS[f's{n}w']=case;CONFIGS[f'h{n}w']=cfg
    files=[Path(__file__),HERE/'near_refine.py',HERE/'board_base.py',HERE/'states.py',SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',
       ORIGIN/'profiles.json',ORIGIN/'selection.csv',ORIGIN/'checks.json',JOB/'spot_basis_32/contacts.csv',JOB/'spot_basis_32/complex.npz']
    rows=cread(ORIGIN/'selection.csv');profiles=jread(ORIGIN/'profiles.json')
    assert all(uid(v)==k for k,v in profiles.items())
    tasks=set([('P',r['prefix_id'])for r in rows]+[('S',r['suffix_id'])for r in rows])
    e=Engine(n);assert e.A==case and e.B==cfg
    e.z.get=lru_cache(maxsize=4)(e.z.get)
    result,nodes=e.execute(profiles,tasks)
    incident=np.stack([result['P',r['prefix_id']]@e.z.modes.T for r in rows])
    tail=np.stack([result['S',r['suffix_id']]for r in rows])
    assert incident.shape==(len(rows),2,3)and tail.shape==(len(rows),2,3,3)
    assert np.max(norm(incident,axis=-1))<1.00001 and np.max(norm(tail,ord=2,axis=(-2,-1)))<1.00001
    with np.load(JOB/'spot_basis_32/complex.npz',allow_pickle=False)as z:
        reference=z['incident'];reference_tail=z['readout']
    terms=[];max_delta=0.
    for i,r in enumerate(rows):
        for name in ['fraction','energy','tail']:
            base=apply(name,reference[i],reference_tail[i],r)
            alternate=[apply(name,incident[i,k],tail[i,k],r) for k in (0,1)]
            offset=db(alternate[1]/base);max_delta=max(max_delta,abs(offset))
            terms.append(dict(variant=key,board=r['board'],source=r['source'],receiver=r['receiver'],row0=i,
                model=name,sensitivity_flag=r['fail_'+name],priority=r['priority'],is_main=r['is_main'],h32_db=db(base),
                h_variant_db=db(alternate[1]),s_variant_db=db(alternate[0]),h_variant_minus_h32_db=offset,
                s_minus_h_variant_db=db(alternate[0]/alternate[1]),control_1db_pass=abs(offset)<=1.,
                incident_higher=norm(incident[i,1,1:])**2/norm(incident[i,1])**2,
                tail_best_odd=norm(tail[i,1,:,1:],2)**2,absolute_valid=False))
    cwrite('contacts.csv',terms);cwrite('operators.csv',e.log.values());cwrite('source.csv',manifest(files))
    np.savez_compressed('complex.npz',level=np.array(['paraxial','square_root']),incident=incident,readout=tail)
    cache=e.z.get.cache_info()
    jwrite('checks.json',dict(variant=key,control=meaning,base=asdict(nominal),variant_parameters=asdict(case),
        profile_hash=case.slug(),profile_stations=len(rows),observations=len(terms),operators=len(e.log),peak_step_gain=e.max_gain,
        worst_abs_db=max_delta,controls_above_1db=sum(not r['control_1db_pass']for r in terms),
        local_cache_hits=cache.hits,cache_misses=cache.misses,absolute_valid=False,
        scope='comparison of numerical modeling choices at fixed isolated observation stations. No full-board extrapolation.'))
if __name__=='__main__':run(sys.argv[1])
