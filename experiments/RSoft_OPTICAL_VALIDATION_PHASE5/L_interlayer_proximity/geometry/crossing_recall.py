"""Cross-check antecedent analytic crossing coordinates against the wider 105 um extraction."""
import csv
import json
import math
from collections import Counter,defaultdict
from screen import AUDIT,OUT,SCHEMES,load_inventory
def verify():
    centers,_=load_inventory()
    stats={}
    for scheme in SCHEMES:
        p=defaultdict(list);pooled=defaultdict(list);routecount=Counter(c.route for c in centers[scheme]);miss=[]
        with (OUT/(scheme+'.csv')).open(newline='') as f:
            for r in csv.DictReader(f):
                key=(r['route_a'],r['segment_a'],r['route_b'],r['segment_b'])
                val=tuple(float(r[k]) for k in ['s_a_min_mm','s_a_max_mm','s_b_min_mm','s_b_max_mm'])
                p[key].append(val);pooled[(key[0],key[2])].append(val)
        counts=Counter()
        with (AUDIT/'REAL_GEOMETRY_REQUIREMENTS.csv').open(encoding='utf-8-sig',newline='') as f:
            for r in csv.DictReader(f):
                if r['scheme']!=scheme or r['record_type'] not in ['crossing','projected_crossing']:continue
                counts['old_'+r['record_type']]+=1
                key=(r['route_a'],r['segment_a'],r['route_b'],r['segment_b'])
                sa=float(r['s_a_mm']);sb=float(r['s_b_mm'])
                def fits(vals):return any(l-1e-6<=sa<=h+1e-6 and v-1e-6<=sb<=w+1e-6 for l,h,v,w in vals)
                if fits(p[key]):counts['same_primitives_and_stations']+=1
                elif fits(pooled[(key[0],key[2])]):counts['at_adjacent_primitive_boundary']+=1
                else:miss.append([*key,sa,sb,r['id']])
        n=len(centers[scheme]);pairs=n*(n-1)//2 - sum(k*(k-1)//2 for k in routecount.values())
        stats[scheme]=dict(counts,source_route_pairs_with_distinct_primitives=pairs,unmatched_count=len(miss),unmatched_examples=miss[:5])
    (OUT/'crossing_recall.json').write_text(json.dumps(stats,indent=2),encoding='utf-8')
    print(stats)
    assert all(r['unmatched_count']==0 for r in stats.values())
if __name__=='__main__':verify()

