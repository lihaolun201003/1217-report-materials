"""Register complete 699 routes in the common numerical lane."""
from p8_common import *
def prepare():
    seed=jread(JOBS/'fft_GM_e/input.json')
    jobs=[];manifest=[]
    for board,label in (('G4','G'),('variable_radius','V')):
        g=jread(ROOT/f'path699_{board}.json')
        for tier,ds,dx,pri,ram in [('C',1.5,.5,19.22,180),('M',.75,.35,20.24,220),('F28',.5,.25,23.1,290),
                ('D',.375,.35,24.71,250),('MW',.75,.35,25.1,280)]:
            name='route699_'+label+'_'+tier
            inp=dict(board=board,geometry=g,tier=tier,sources=seed['sources'],events=[r['event'] for r in g['events']])
            deps=['p8_fft_'+label+'M_e'] if tier=='C' else ['p8_route699_'+label+('_C' if tier=='M' else '_M')]
            spec=after(name,['p8_route.py'],['history.csv.gz','events.csv','analysis.json','end_fields.npz'],
                    pri+(.008 if label=='V' else 0),deps,lane='num',ram=ram)
            spec.update(group='p8_long_route699',limit=2,timeout=86400)
            put(JOBS/name/'input.json',jdump(inp))
            jobs.append(spec)
            manifest.append(dict(id=spec['id'],board=board,tier=tier,length_um=g['length_um'],event_count=len(g['events']),
                 nominal_dx_um=dx,ds_limit_um=ds,steps=sum(math.ceil(s[0]/ds) for s in g['sequence'])+2*math.ceil(100./ds),
                 input_identity=uid(inp),source_sha=sha(ROOT/'p8_route.py')))
    table('route699_plan.csv',manifest)
    emit('08_route699',jobs)
if __name__=='__main__':prepare()
