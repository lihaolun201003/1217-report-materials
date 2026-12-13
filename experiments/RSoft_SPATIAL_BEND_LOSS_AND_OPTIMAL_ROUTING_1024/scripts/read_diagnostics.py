"""Post-process only the comparisons present at the stop. Never submits a job."""
from common import *
from collections import defaultdict, Counter
SW=ROOT/'04_parameter_sweep'
A=ROOT/'03_real_geometry_simulations'
B=ROOT/'05_numerical_convergence'/'boundaries'
def controls():
    cells=defaultdict(list)
    for q in cread(SW/'controlled_contrasts.csv'):cells[q['contrast'],q['pair'],q['scope']].append(q)
    rows=[]
    for (c,p,s),g in sorted(cells.items()):
        a=g[0]
        panel={q['model']:q for q in g}
        assert len(panel)==len(g)
        assert set(panel)==({'h28w','s28w','FFT_M','FFT_F'} if c=='F-E' else {'h28w','s28w'})
        assert all({k:r[k] for k in ('first_id','second_id')}=={k:a[k] for k in ('first_id','second_id')} for r in g)
        y=[float(q['delta_db']) for q in g];z=[float(q['delta_including_prop_db']) for q in g]
        def status(v):return 'first_lower' if max(v)<-.005 else 'first_higher' if min(v)>.005 else 'undetermined'
        rows.append(dict(contrast=c,pair=p,scope=s,first_id=a['first_id'],second_id=a['second_id'],
            n_models=len(g),native_pairs=0,low_db=min(y),high_db=max(y),range_db=max(y)-min(y),
            decision=status(y),low_with_prop_db=min(z),high_with_prop_db=max(z),decision_with_prop=status(z),
            **{k+'_db':r['delta_db'] for k,r in panel.items()}))
    assert len(rows)==2*(93+5*29)
    cwrite(SW/'engineering_sign_hulls.csv',rows)
    for x in ('F-E','E-D','F-D','Dhalf-D','E-Dhalf','F-Dhalf'):
        print(x,Counter(r['decision'] for r in rows if r['scope']=='fund' and r['contrast']==x))
def boundary():
    t={(r['id'],r['tier']):r for r in cread(A/'beam_pairs.csv')}
    samples=sorted(k for k,v in t if v=='pml')
    assert len(samples)==7
    out=[]
    for h in samples:
        a=t[h,'M'];b=t[h,'pml'];s=t[h,'tbc']
        assert a['monitor_sha256']==s['monitor_sha256']
        for q in ('fund','guided','window'):
            f=q+'_db'
            out.append(dict(id=h,scope=q,default_db=a[f],alias_db=s[f],BC_PML_db=b[f],
                difference_db=float(b[f])-float(a[f]),base_sha256=a['monitor_sha256'],
                alias_sha256=s['monitor_sha256'],pml_sha256=b['monitor_sha256']))
    for q in ('fund','guided','window'):
        v=[abs(r['difference_db']) for r in out if r['scope']==q];print(q,len(v),max(v))
    cwrite(B/'completed.csv',out)
if __name__=='__main__':controls();boundary()
