"""Orthogonal discretization / port / window controls for the real two-event experiment."""
from p8_geometry import *
def submit():
    jobs=[];log=[]
    plan=[('w',19.10,dict(pad=12.)),('x',19.30,dict(dx=.175)),('t',19.40,dict(dz=.175)),
       ('f',19.60,dict(dx=.175,dz=.175)),('l',20.55,dict(extra=30.,pad=10.)),
       ('p',21.60,dict(pad=12.)),('p5',22.60,dict(pad=12.)),
       ('q',23.05,dict(pade=3)),('o',23.08,dict(offset=.125)),('r',22.3,dict(reversed_path=True)),
       ('a',24.10,dict(shift=-98.)),('b',24.30,dict(shift=98.))]
    for label in LABELS:
        for variant,prio,opts in plan:
            m=cluster(label,**opts)
            if variant in ('p','p5'):m.update(boundary='BC_PML',pml_um=7.5 if variant=='p' else 5.)
            suffix=label+'_'+variant;prefix='c'+suffix
            cell_count=(2*m['x_half_um']/m['dx']+1)*(2*m['y_half_um']/m['dx']+1)
            for i,bits in enumerate(([False,False],[True,False],[False,True],[True,True])):
                name=prefix+str(i)
                v=dict(**m,variant=variant,active=bits)
                j=native(name,deck(v,bits),orig_bases(),v,COMMON+['monitor_step_size='+str(v['dz'])],
                    prio+i*.001,ram=round(100+cell_count*.00034),deps=['p8_measure_'+label+'_m'])
                jobs.append(j);log.append(dict(job=j['id'],**v))
            jobs.append(after('measure_'+suffix,['p8_cluster.py',prefix],['contrast.json','trace.csv.gz'],
                       18.2,[j['id'] for j in jobs[-4:]],ram=245))
    table('cluster_ladder_inputs.csv',log)
    emit('05_cluster_ladder',jobs)
if __name__=='__main__':submit()

