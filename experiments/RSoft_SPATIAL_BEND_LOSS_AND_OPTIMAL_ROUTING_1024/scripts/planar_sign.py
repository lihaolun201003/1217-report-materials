"""Negative signed bends on the actual planar spectrum at both released grids.
Preserve signed sequences *inside* groups. Negate the full transverse axis.
"""
from planar import inputs,engine,LEVELS,init
from postbeam import *
from collections import defaultdict
PAR=CV/'symmetry'
OUT=S/'planar_sign'
def selected():
    groups=defaultdict(list)
    for k,(seq,r) in inputs().items():
        family='compound' if len(seq)>1 else 'R15' if abs(seq[0][1]-1/15)<1.e-9 else 'other'
        groups[family].append((sum(q[0] for q in seq),k,seq))
    assert sorted(map(len,groups.values()))==[251,1460,11703]
    for k,pool in sorted(groups.items()):
        p=sorted(pool)
        for rank in [0,len(p)//4,len(p)//2,len(p)-1]:
            length,tag,seq=p[rank];assert seq[0][1]>0
            yield k,rank,len(p),length,tag,seq

def checks(run,final):
    base={(r['tier'],r['group_id']):r for r in cread(NR/'planar_blocks.csv')} if (NR/'planar_blocks.csv').exists() else {}
    init()
    out=[];cases=[]
    for t in ['M','F']:
        e=engine(t)
        reflective=[np.max(abs(a[...,::-1]-a)) for a in [e.absorb,e.n2,e.mode[0],e.before]]
        odd=np.max(abs(e.mode[1,:,::-1]+e.mode[1]))
        assert max(*reflective,odd)<1e-9
        for fam,r,n,l,k,seq in selected():
            neg=[[L,-v] for L,v in seq]
            ident=uid([k,t,neg,vars(LEVELS[t]),sha(Path(__file__).with_name('planar.py')),sha(Path(__file__).with_name('field.py'))])
            path=OUT/t/(ident+'.json')
            if not path.exists():
                if not run:raise FileNotFoundError(path)
                import time
                start=time.time()
                w=e.group(neg)
                jwrite(path,dict(id=k,identity=ident,arc=w,utc=utc(),elapsed_s=time.time()-start,sequence=neg))
            a=jread(path)
            assert a['identity']==ident and a['sequence']==neg
            cases.append(dict(id=k,tier=t,family=fam,rank_0based=r,size=n,length_mm=l,source_seq=seq,
                   reflected=neg,key=ident,file_sha256=sha(path),elapsed_s=a['elapsed_s'],negative_fund=a['arc'][0],
                   negative_guided=a['arc'][1],field_symmetry_error=max(reflective),odd_parity_error=odd))
            print(utc(),t,k,round(a['elapsed_s'],1),a['arc'],flush=True)
            cwrite(PAR/'planar_negative.csv',cases)
            if (t,k) not in base:continue
            for j,s in enumerate(['fund','guided']):
                original=base[t,k]
                val=float(original['sample_'+s]);ref=float(original['ref_'+s]);nom=float(original[s+'_db'])
                test=a['arc'][j];d=-10*np.log10(test/ref);assert abs(nom+10*np.log10(val/ref))<1.e-10
                out.append(dict(id=k,tier=t,scope=s,length_mm=l,family=fam,positive=val,negative=test,ref=ref,
                    positive_db=nom,negative_db=d,delta_db=d-nom,delta_power=test-val,key=ident))
    assert len(cases)==24
    if out:
        cwrite(PAR/'planar_direction.csv',out)
        print('maximum dB',max(abs(x['delta_db']) for x in out))
    if final:
        assert len(out)==48
        assert max(abs(x['delta_db']) for x in out)<1.e-8
if __name__=='__main__':checks('--run' in sys.argv,'--final' in sys.argv)
