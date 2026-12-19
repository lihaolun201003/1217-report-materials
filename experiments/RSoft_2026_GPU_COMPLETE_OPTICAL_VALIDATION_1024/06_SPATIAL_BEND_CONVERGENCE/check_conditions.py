"""Algebra and archive consistency checks for conditional board summaries. No propagation."""
from board_conditional import *
import random
def check():
    rng=random.Random(13101024);ncase=0;corners=0;largest=0
    for n in (2,3,4,5):
        for count in range(n+1):
            for j in range(6):
                left=[];right=[];e=(0.,.01,.1)[j%3]
                for k in range(2*n-count):
                    m=round(rng.random(),1)
                    v=Route((k,k),k,m,.05,m,'obs' if rng.random()<.15 else '')
                    if k<n:left.append(v)
                    if k<count or k>=n:right.append(v)
                q=compare(left,right,endpoints(left,e),endpoints(right,e),e)
                values=[];seen={t.k for t in left+right if t.u}
                for signs in itertools.product((-e,e),repeat=len(seen)):
                    u=dict(zip(sorted(seen),signs))
                    a=[v.loss+u.get(v.k,0) for v in left]
                    b=[v.loss+u.get(v.k,0) for v in right]
                    z=pq(a)-pq(b)
                    assert q['p95_lo_db']-1e-12<=z<=q['p95_hi_db']+1e-12
                    values.append((max(a)-max(b),(sum(a)-sum(b))/n))
                for col,key in enumerate(('max','mean')):
                    for name,fn in [('lo',min),('hi',max)]:
                        gap=abs(q[key+'_'+name+'_db']-fn(z[col] for z in values))
                        assert gap<1e-12;largest=max(largest,gap)
                ncase+=1;corners+=len(values)
    with gzip.open(D/'per_route.csv.gz','rt',encoding='utf8') as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==36864 and len({(q['board'],q['model'],q['grid'],q['scope'],q['route_id']) for q in rows})==36864
    g=defaultdict(list)
    for q in rows:
        a=float(q['measured_excess_db'] or q['forecast_excess_db'])
        assert abs(a+float(q['length_um'])*.000005-float(q['conditional_total_db']))<1e-12
        g[q['board'],q['model'],q['grid'],q['scope']].append(float(q['conditional_total_db']))
    comparisons=0
    for q in read(D/'contrasts.csv'):
        left,right=[g[q[k],q['model'],q['grid'],q['scope']] for k in ('left','right')]
        for stem,metric in [('mean',lambda x:math.fsum(x)/len(x)),('p95',pq),('max',max)]:
            assert abs(metric(left)-metric(right)-float(q[stem+'_delta_db']))<1e-12
            comparisons+=1
    save(D/'algorithm_tests.json',dict(script=sha(P/'board_conditional.py'),check=sha(Path(__file__)),seed=13101024,
           tests=ncase,exhaustive_endpoint_corners=corners,largest_mean_or_peak_extrema_gap_db=largest,
           p95_endpoint_all_enclosed=True,validated_file=sha(D/'per_route.csv.gz'),validated_rows=len(rows),
           board_contrasts_rebuilt=comparisons))
if __name__=='__main__':check()
