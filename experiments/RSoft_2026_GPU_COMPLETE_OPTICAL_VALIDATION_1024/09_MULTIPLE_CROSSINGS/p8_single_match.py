"""Same 2026 deck family for both the curved junction and its two local tangents.
Legacy migration carries a pade_form line and slightly different primitive rounding.
The two controls below deliberately separate those differences from grid sensitivity.
"""
from p8_single import *
def prepare():
    jobs=[];pool={};ledger=[]
    for file in JOBS.glob('*/experiment.json'):
        try:pool[jread(file)['command_digest']]=file.parent.name
        except KeyError:continue
    related=[]
    for label in 'abcd':
        for v,dx,dz in [('m',.25,.35),('f',.175,.175),('x',.125,.175)]:
            if label in 'bd' and v=='x':continue
            for line in (False,True):
                if not line and (v=='x' or label in 'bd'):continue
                options=dict(dx=dx,dz=dz,tangent=line)
                variant=('s' if v=='m' else 's'+v) if line else v
                p=19.82 if v=='m' else (20.44 if v=='f' else 24.14)
                related.append((label,variant,p,options))
    for i,(label,v,prio,kw) in enumerate(related):
        m=description(label,**kw);prefix='s'+label+'_'+v
        dep=['p8_check_m581_m' if label in 'ab' else 'p8_check_m29_m']
        for l in (0,1):
            name=prefix+str(l);dx=m['dx']
            cells=(2*m['x_half_um']/dx+1)*(2*m['y_half_um']/dx+1)
            job=native(name,single_deck(m,bool(l)),orig_bases(),dict(**m,pair=bool(l),variant=v),
               COMMON+['monitor_step_size='+str(m['dz'])],prio+i*.0001+l*.00001,ram=round(80+cells*.00034),deps=dep)
            digest=jread(JOBS/name/'experiment.json')['command_digest']
            assert pool.get(digest,name)==name,(name,pool[digest]);pool[digest]=name
            jobs.append(job)
            ledger.append(dict(id=job['id'],variant=v,label=label,pair=l,digest=digest,**m))
        post=after('pair_'+prefix,['p8_pair.py',prefix],['paired.json','trace.csv.gz'],18.04,[j['id'] for j in jobs[-2:]],ram=230)
        jobs.append(post)
    table('single_fully_matched.csv',ledger)
    emit('09_single_matched',jobs)
if __name__=='__main__':prepare()
