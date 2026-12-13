"""Covariance under a quarter turn in the semi-vector approximation.

A rotation exchanges x- and y-polarization. A reflection leaves the axis
unchanged. Use the same nominal square, lead, file launch and monitor. Do not
use these responses to identify optical library entries or to calibrate v3.
"""
from study_jobs import *
from postbeam import CV
import native_queue as nq
HC=CV/'symmetry'
LAB='oriented'
POL=['semiX','semiY']
def plan():
    base={a['name']:a['sequence'] for a in sequence_batch('polarization') if not a['ref']}
    tau=sequence_batch('symmetries')
    a1,a2,a3,a4,a5=selection()[1][:5]
    assert set(base)=={a1,a2,a3,a4,a5,'P45','V450'}
    jobs=[]
    for row in tau:
        g,id_=row['name'].split('_')
        # Primary spatial cases and both single-axis controls.
        assert id_ in [a1,a2,'P45','V450']
        if g=='rot90':
            for t in POL:jobs.append(job(row['name'],row['sequence'],t,kind='axis_exchange'))
        elif g=='my' or g=='mx' and id_=='P45':
            # One fixed linear polarization, one reflection per structure.
            jobs.append(job(row['name'],row['sequence'],'semiX',kind='axis_reflection'))
    # Choose real descending 741 and rising 637, both sides
    # of the 897 comparison, V450 and P45.
    # M for several targets has already been inspected.
    for i,t in enumerate(POL):
        name=t+'U'
        CONFIGS[name]=dict(CONFIGS['U'],vector=1,pol=i)
        jobs+=matched_panel({h:base[h] for h in (a1,a2,a4,a5,'P45','V450')},name,'polarization_fine')
    assert len(jobs)==26 and len({(a['name'],a['tier']) for a in jobs})==26
    assert len(set(jobcode(a) for a in jobs))==26
    manifest=dict(selection='637 E, 741 F, 897 F and traditional, vertical 450 and in-plane 45; four quarter turns at M in both polarizations, single mirrors with semiX only',
           condition='same file input; compare co-rotated axes or unchanged reflection axis. Levels M/U are a sensitivity test. Previous M data partly seen.',
           plan=uid(jobs),items=[dict(id=r['name'],tier=r['tier'],solver_key=jobcode(r),ref=r['ref'],length_um=r['settings']['length_um'],
                   design_sha256=sha(r['design'].encode())) for r in jobs])
    lock=HC/'axes_protocol.json'
    if not lock.is_file():
        assert not any((S/LAB).glob('*/*/*/attempt-*/execution.json'))
        jwrite(lock,dict(utc=utc(),spec=manifest))
    assert jread(lock)['spec']==manifest
    print(utc(),'axis tests',len(jobs),sum(a['settings']['length_um']/a['settings']['dz']*(.25/a['settings']['dx']*a['settings']['pad']/24)**2 for a in jobs)/1e6,'m grid equivalent',flush=True)
    return jobs
def start(jobs):
    nq.NROOT=S/LAB
    q=S/'queues'/LAB;q.mkdir(exist_ok=True,parents=True)
    if not (q/'limit.txt').exists():(q/'limit.txt').write_text('1')
    with (q/'lock').open('a+b') as f:
        if not f.tell():f.write(b'X');f.flush()
        f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
        nq.run(jobs,LAB,15)
if __name__=='__main__':
    jobs=plan()
    if '--run' in sys.argv:start(jobs)
