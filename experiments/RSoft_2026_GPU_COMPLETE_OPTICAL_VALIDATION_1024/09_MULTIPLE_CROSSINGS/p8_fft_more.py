"""Two additional pairs on route 699. Group identity keeps historical comparisons separate."""
from p8_common import *
def prepare():
    jobs=[];plan=[]
    for label,board,events in [('H','G4',(571,575)),('R','variable_radius',(397,399))]:
        raw=jread(ROOT/f'path699_{board}.json')
        lookup={int(r['event']):r for r in raw['events']}
        a,b=[lookup[e] for e in events]
        d=(float(b['primary_station_mm'])-float(a['primary_station_mm']))*1e3
        assert 400<d<1700
        assert a['primary_first']==a['primary_last']==b['primary_first']==b['primary_last']
        assert len({r['k1_'+q] for r in (a,b) for q in ('before','after')})==1
        for r in [a,b]:
            assert r['k2_before']==r['k2_after'] and min(float(r['other_before_um']),float(r['other_after_um']))>100
        assert min(float(a['primary_before_um']),float(b['primary_after_um']))>100
        for tier,pr,ram in [('M',20.28,170),('F',23.7,225),('U',26.6,330),('W',24.1,195),('T',25.53,270)]:
            for parity in (['even','odd'] if tier in ('M','F','U') else ['even']):
                name='fft_'+label+tier+'_'+parity[0]
                seed=jread(JOBS/('fft_G'+tier+'_'+parity[0])/'input.json')
                pair_key=board+'/'+str(events[0])+'-'+str(events[1])
                sample=2. if tier!='T' else 0.
                extent=270 if sample else 0
                inp={**seed,'board':pair_key,'physical_board':board,'a':a,'b':b,'d':d,'extra_um':50.,'sample_um':sample or 2.,
                     'shorten_um':extent,'extend_um':extent,'save_states':tier=='F'}
                req=['analysis.json','delay.csv.gz','transfer.npz']+(['mixture.csv.gz'] if parity=='even' else [])+(['midpoint_fields.npz'] if inp['save_states'] else [])
                deps=[] if tier=='M' and parity=='even' else ['p8_fft_'+label+'M_e']
                spec=after(name,['p8_fft.py'],req,pr+(.015 if label=='R' else 0)+(.10 if parity=='odd' else 0),deps,lane='num',ram=ram)
                put(JOBS/name/'input.json',jdump(inp))
                jobs.append(spec)
                plan.append(dict(id=spec['id'],board=board,event_pair=events,tier=tier,parity=parity,extension_um=extent,
                    shift_step_target_um=2.,nominal_um=d,identity=uid(inp)))
    table('fft_additional_plan.csv',plan)
    emit('07_fft_additional',jobs)
if __name__=='__main__':prepare()
