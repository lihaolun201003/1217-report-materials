"""Find simultaneous distinct neighbours on a common directed route station.
The two neighbours need not be mutually close. The geometrical arclength window is 105 um.
"""
import csv
import json
from collections import defaultdict,Counter
from itertools import groupby
from screen import SCHEMES,OUT,sha

def sweep():
    dest=OUT/'simultaneous_neighbours.csv';tmp=dest.with_suffix('.tmp');stats={}
    with tmp.open('w',newline='',encoding='utf-8') as f:
        writer=csv.writer(f);writer.writerow(['scheme','host_route','s_min_mm','s_max_mm','length_mm','distinct_neighbours',
            'neighbour_routes','host_has_transition','any_neighbour_transition','underlying_pair_events'])
        for scheme in SCHEMES:
            by_host=defaultdict(list);counts=Counter();maxn=0;host_routes=set();length=0.
            with (OUT/f'{scheme}.csv').open(encoding='utf-8',newline='') as inp:
                for row in csv.DictReader(inp):
                    if row['method']=='threshold_grazing_candidate':continue
                    for h,n in [('a','b'),('b','a')]:
                        lo=float(row[f's_{h}_min_mm']);hi=float(row[f's_{h}_max_mm'])
                        if hi-lo<2e-8:continue
                        token=(int(row[f'route_{n}']),row['event_id'],row['kind_'+h],row['kind_'+n])
                        host=int(row['route_'+h]);by_host[host].extend([(lo,1,token),(hi,-1,token)])
            for host,edges in sorted(by_host.items()):
                active=set();last=0.
                for station,changes in groupby(sorted(edges),key=lambda v:v[0]):
                    if station-last>2e-8 and len(active)>=2:
                        neighbours=sorted({v[0] for v in active})
                        if len(neighbours)>=2:
                            ht=any(v[2]=='transition' for v in active)
                            nt=any(v[3]=='transition' for v in active)
                            writer.writerow([scheme,host,format(last,'.13g'),format(station,'.13g'),format(station-last,'.13g'),
                                 len(neighbours),'|'.join(map(str,neighbours)),int(ht),int(nt),'|'.join(sorted(v[1] for v in active))])
                            maxn=max(maxn,len(neighbours));counts['elementary_host_spans']+=1;length+=station-last;host_routes.add(host)
                            if ht:counts['host_transition_spans']+=1
                            if nt or ht:counts['any_transition_spans']+=1
                    for point,sign,token in changes:
                        if sign==1:active.add(token)
                        else:active.remove(token)
                    last=station
                assert not active
            stats[scheme]=dict(**dict(counts),max_distinct_simultaneous_neighbours=maxn,distinct_host_routes=len(host_routes),
                               sum_host_interval_mm=length)
    tmp.replace(dest)
    (OUT/'simultaneous_neighbours.json').write_text(json.dumps({'threshold_um':105,'source':dest.name,
            'sha256':sha(dest),'by_scheme':stats},indent=2),encoding='utf-8')
    print(stats)
if __name__=="__main__":sweep()

