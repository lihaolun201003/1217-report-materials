"""Interim coverage check. No MILP is launched here.
All rows go to the local scratch folder only. The final reports use board.py.
"""
from recipes import *
from planar import collect
from postbeam import powers,read_monitor

def endpoints(tier='M'):
    def case(i):
        for p in (S/'beam_mode'/i/tier).glob('*/success.json'):
            d=p.parent/jread(p)['attempt']
            if not (d/'ports.json').exists():continue
            yield d
    ref=next(case('A'),None)
    if not ref:return {}
    a=read_monitor(ref);p=powers(a);cache={}
    for i in jread(G/'centerlines.json'):
        d=next(case(i),None)
        if not d:continue
        r=jread(d/'ports.json')
        j=r['rows']-1;v=r['last']
        assert v[0]==a[j,0] and min(v[1],a[j,1])>0
        cache[i]=-10*np.log10(np.divide([v[1],v[1]+v[3]+v[4]],p[j,:2]))
    return cache
def results(tier='M'):
    pp={r['group_id']:np.array([r['fund_db'],r['guided_db']]) for r in collect([tier])}
    cc={'V'+r['height_um']:np.array([float(r['lfund_db']),float(r['lguided_db'])]) for r in cread(RF/'optical_database/s_bend_loss_final.csv')}
    ss=endpoints(tier)
    items={**pp,**cc,**ss}
    old=old_budgets()
    sets=defaultdict(list);count=Counter()
    for r in read_recipes([*HIST,*BOARDS]):
        n=r['board'];rid=r['route_id']
        parts=[r['planar_ids'],r['vertical_ids'],[i for k,i in r['special']]]
        ids=sum(parts,[])
        count[n]+=1
        if not all(i in items for i in ids):continue
        values=[np.full(2,r['length_mm']*.005),*[sum((items[i] for i in row),np.zeros(2)) for row in parts],
             np.array([float(old[n,rid,s]['v2_hybrid_crossing_db']) for s in ['fund','guided']]) if n in HIST else np.zeros(2)]
        sets[n].append(np.array(values))
    rows=[]
    for n in count:
        if len(sets[n])!=1024:
            print(n,len(sets[n]),'partial',flush=True);continue
        v=np.array(sets[n]);total=v.sum(axis=1)
        for j,scope in enumerate(['fund','guided']):
            t=total[:,j]
            rows.append(dict(board=n,scope=scope,n=1024,**{key:np.mean(a[:,j]) for key,a in
                zip(['prop','planar','vertical','spatial','cross'],v.transpose(1,0,2))},mean=t.mean(),p95=np.quantile(t,.95),max=t.max(),worst=t.argmax()+1))
        print(n,'mean/p95/max',np.round([total.mean(0),np.quantile(total,.95,axis=0),total.max(0)],6).T.tolist(),flush=True)
    cwrite(S/('interim_'+tier+'.csv'),rows)
if __name__=='__main__':results(sys.argv[1] if len(sys.argv)>1 else 'M')
