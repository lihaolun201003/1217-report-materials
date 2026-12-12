"""Check both the optimizer and the stand-alone dual verifier against enumeration."""
import random,unittest
from copy import deepcopy
from optimality import verify,issue
from select_moves import exact


class TestSelection(unittest.TestCase):
    def test_mixed_conflicts(self):
        rng=random.Random(7521)
        for _ in range(40):
            options=[]
            for i in range(9):
                p=rng.randint(1,9)
                options.append(dict(id=i,first=p,last=p+rng.randrange(4),route_id=rng.randint(1,3),
                                    lifts_saved=rng.randint(1,4),vertical_saved_um=rng.randrange(20),
                                    length_saved_mm=rng.random(),family='short'))
            edges=[];all_edges=[]
            for i,x in enumerate(options):
                for j in range(i):
                    y=options[j]
                    if x['route_id']==y['route_id']:
                        if x['last']>=y['first'] and y['last']>=x['first']:all_edges.append((j,i))
                    elif rng.random()<.25:
                        edges.append((j,i));all_edges.append((j,i))
            answer=exact(options,edges,{'short'})
            best=(0,0,0)
            for mask in range(1<<len(options)):
                if any((mask>>a)&(mask>>b)&1 for a,b in all_edges):continue
                s=[x for x in options if (mask>>x['id'])&1]
                best=max(best,(sum(x['lifts_saved'] for x in s),sum(x['vertical_saved_um'] for x in s),
                               sum(round(x['length_saved_mm']*1e6) for x in s)))
            self.assertEqual(answer['score'],best)
            graph=dict(arms={arm:answer for arm in ('all','plus_ramp','plus_inclined','straight')},
                       cross_edges=edges)
            proof=issue(options,graph)
            self.assertEqual(verify(options,graph,proof)['all'],best[0])
            corrupt=deepcopy(proof)
            next(x for x in corrupt['arms']['all'] if x.get('prices'))['prices'].clear()
            with self.assertRaises(ValueError):verify(options,graph,corrupt)


if __name__=='__main__':unittest.main()
