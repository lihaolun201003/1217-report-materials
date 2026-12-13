"""Adaptive full-route checks selected by the independent history residual.
Extreme-case tests, deliberately NOT additional random validation examples.
"""
from native_controls import serial
from study_jobs import matched_panel,CONFIGS,derive,routes,BOARDS
from postbeam import *
import gzip
def tasks():
    w=ME/'coherent'/'s24w_Z1778_history.csv.gz'
    with gzip.open(w,'rt') as f:r=list(csv.DictReader(f))
    assert len(r)==1024
    def worst(s,key=max):return int(key(r,key=lambda a:float(a[s]))['route_id'])
    chosen=list(dict.fromkeys([worst('fund_without_crossing_db'),worst('fund_history_db',min),worst('fund_history_db'),
                             worst('guided_history_db'),102,178,391]))
    assert chosen==[610,16,116,14,102,178,391]
    geom=routes(BOARDS['Z1778'])
    jobs=[];why=[]
    for suffix in ['M','F']:
        tier='history'+suffix
        CONFIGS[tier]=CONFIGS[suffix]
        body={}
        for rid in chosen if suffix=='M' else chosen[:4]:
            result=derive(geom[rid-1]['parts'])
            name=f'LZ1778_{rid}';seq=result['sequence']
            assert len(seq)<=16 and abs(result['stats']['length_mm']-float(r[rid-1]['length_mm']))<1.e-7
            body[name]=seq
            why.append(dict(route_id=rid,tier=tier,length_mm=result['stats']['length_mm'],n_sections=len(seq),
                      trigger_fund_db=r[rid-1]['fund_history_db'],trigger_guided_db=r[rid-1]['guided_history_db'],
                      selection=['largest_coherent_fund','most_negative_residual','most_positive_residual','largest_guided_shift',
                         'both_sensitive','parallel_source','parallel_source'][chosen.index(rid)],source_sha=sha(w)))
        jobs+=matched_panel(body,tier,kind='whole_adaptive')
    cwrite(ME/'history_selection.csv',why)
    return jobs
if __name__=='__main__':
    a=tasks()
    print('history controls',len(a),round(sum(r['settings']['length_um']/r['settings']['dz'] for r in a)),flush=True)
    if '--run' in sys.argv:serial(a,'history_checks',slot=10,solver_cap=15,cpu_threshold=87)

