"""Independent boundary tests with functional PML and Full TBC selectors.
Keep 'tbc' in the original study as a reproducibility / alias test only.
"""
from native_controls import serial
from study_jobs import *
from postbeam import NR,CV
from boundary_gate import D

def planned():
    controls={r['symbol']:r for r in cread(D/'selectors.csv')}
    assert controls['BC_TBC']['same_as']=='BC_STBC'
    assert controls['BP_PML']['same_as']=='BC_STBC'
    assert len({controls[n]['field_sha'] for n in ('BC_STBC','BC_FTBC','BC_PML','BC_DIRICHLET')})==4
    db,ids=selection()
    cases={i:db[i]['sequence'] for i in ids[:5]}
    cases.update({f'V{n}':vertical(n) for n in (50,450)})
    jobs=[]
    for tier,bc in [('pml','BC_PML'),('ftbc','BC_FTBC')]:
        CONFIGS[tier]=dict(CONFIGS['M'],bc=bc)
        jobs.extend(matched_panel(cases,tier,kind='boundary'))
    return jobs

def report():
    arr=cread(NR/'beam_pairs.csv')
    m={(r['id'],r['tier']):r for r in arr}
    out=[]
    for q in planned():
        if q['ref']:continue
        h,t=q['name'],q['tier']
        a=m[h,'M'];b=m[h,t];c=m[h,'tbc']
        assert a['monitor_sha256']==c['monitor_sha256'],(h,'alias response changed')
        for k in ['fund','guided','window']:
            v=float(b[k+'_db']);base=float(a[k+'_db'])
            out.append(dict(id=h,tier=t,selector=q['settings']['bc'],scope=k,value_db=v,BC_STBC_db=base,
               difference_db=v-base,alias_bit_identical=True,alias_sha=c['monitor_sha256'],monitor_sha=b['monitor_sha256'],
               peak_window=float(b['peak_window']),min_window=float(b['min_window']) if b.get('min_window') else None))
    assert len(out)==42
    cwrite(D/'full_checks.csv',out)
    for t in ['pml','ftbc']:
        for s in ['fund','guided','window']:
            y=[abs(r['difference_db']) for r in out if r['tier']==t and r['scope']==s]
            print(t,s,len(y),max(y))
if __name__=='__main__':
    if '--run' in sys.argv:serial(planned(),'boundary_panel',slot=11,solver_cap=13,cpu_threshold=84)
    if '--report' in sys.argv:report()

