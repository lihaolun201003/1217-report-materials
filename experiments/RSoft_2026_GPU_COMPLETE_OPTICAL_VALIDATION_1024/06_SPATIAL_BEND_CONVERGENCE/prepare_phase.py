"""Queue the investigative phase tests after reading the historical projection series."""
from numeric_queue import *
from dataclasses import asdict,replace
from field import Config
from aggregate import H421,H209
NR=V/'03_real_geometry_simulations'
def make():
    specs=[]
    plans=[]
    raw={(r['id'],r['tier']):r for r in cread(NR/'scalar_pairs.csv')}
    beam={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    for i,(n,grid,rid) in enumerate([(H209,'U','209'),(H421,'X','421')]):
        x=raw[n,'F'];y=beam[n,grid]
        f=Path(x['path']);g=Path(y['path'])
        a=jread(S/f/'input.json');q=jread(S/f/'result.json')
        assert q['key']==a['key']
        assert sha(S/f/'trace.npz')==q['trace_sha256']==x['trace_sha256']
        assert sha(S/f/'result.json')==x['result_sha256'] and sha(S/g/'out.mon')==y['monitor_sha256']
        task='phase_bend_'+rid
        d=P/'phase'/rid
        plan=dict(task=task,id=n,fft_folder=f.as_posix(),beam_folder=g.as_posix(),beam_tier=grid,
           originals={p.as_posix():sha(S/p) for p in [f/'input.json',f/'result.json',f/'trace.npz',g/'out.mon']},
           beam_loss={k+'_db':float(y[k+'_db']) for k in ['fund','guided','window']},
           field_source_sha256=sha(V/'scripts/field.py'))
        immutable_input(d,plan)
        specs.append(dict(id=task,lane='num',cmd=['python','-B','../../phase_worker.py'],cwd=d.relative_to(R).as_posix(),
             priority=14.44+i*.03,ram=215,threads=1,group='bendphase',limit=1,timeout=9000,deps=[],
             expects=['results.json','matched_fields.npz','phase_response.csv']))
        for label,cfg,pri in [
            ('F_add',replace(LEVELS['F'],law='add'),20.1),
            ('F_lin',replace(LEVELS['F'],law='lin'),29.1),
            ('F_wide',replace(LEVELS['F'],half=36,cap=12),26.2),
            ('F_dz',replace(LEVELS['F'],ds=.25),30.2),
            ('F_dx',replace(LEVELS['F'],dx=.2),21.4),
            ('FFT_U',LEVELS['U'],28.7)]:
            seq=a['sequence']
            row=dict(family='mechanism',scenario=label,cfg=asdict(cfg),seq=seq,name=n,members=[n],
               nominal_id=a['key'],context='independent phase accumulation, exact straight reference',length_mm=sum(v[0] for v in seq)/1000,trace=True)
            spec=batch('mech_'+rid+'_'+label,[row],pri+i*.012,ram=260)
            spec.update(group='bendmech',limit=1)
            plans.append(spec)
    queue(P/'46_phase_replay.queue.jsonl',specs)
    queue(P/'47_phase_independent.queue.jsonl',plans)
    print('phase replay',len(specs),'and separate FFT changes',len(plans))
if __name__=='__main__':make()
