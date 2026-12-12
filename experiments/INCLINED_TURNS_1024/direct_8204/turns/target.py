"""Find the fewest simultaneous turning ramps needed to meet a lift budget.

The calculation is over the same frozen candidate catalogue as the two controls.
At each turn budget choose the maximum lift reduction, then Z and length savings.
"""
from bisect import bisect_left
from functools import lru_cache
import argparse
from pathlib import Path
from collections import defaultdict
from run import CONTROL,read,save,validate,sha,require

def frontier(options,edges):
    by_route=defaultdict(list)
    for o in options:
        by_route[o['route_id']].append(o)
    for items in by_route.values():
        items.sort(key=lambda x:(x['last'],x['first'],x['id']))
    zero={0:(0,0,0,())}

    def update(dst,k,entry):
        if k not in dst or entry>dst[k]:
            dst[k]=entry

    def combine(a,b):
        return (a[0]+b[0],a[1]+b[1],a[2]+b[2],tuple(sorted(a[3]+b[3])))

    @lru_cache(None)
    def solve(blocked):
        full=zero
        for group in by_route.values():
            # best non-overlapping edits on this route, by number of curved lifts
            dp=[zero]
            ends=[]
            for x in group:
                if x['id'] in blocked:continue
                edit=(x['lifts_saved'],x['vertical_saved_um'],round(x['length_saved_mm']*1e6),(x['id'],))
                state=dp[-1].copy()
                for k,prev in dp[bisect_left(ends,x['first'])].items():
                    update(state,k+int(x['family'] not in CONTROL),combine(prev,edit))
                ends.append(x['last'])
                dp.append(state)
            joined={}
            for i,left in full.items():
                for j,right in dp[-1].items():
                    update(joined,i+j,combine(left,right))
            full=joined
        # Any feasible choice must exclude one end of a cross-route conflict.
        for value in full.values():
            active=set(value[3])
            hit=next(((i,j) for i,j in edges if i in active and j in active),None)
            if hit:
                exact={}
                for i in hit:
                    for k,solution in solve(blocked|{i}).items():
                        update(exact,k,solution)
                return exact
        return full
    return solve(frozenset())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--limit',type=int,default=2177)
    p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    root=a.folder
    d=root/'result'
    bank=read(d/'catalogue.json')
    selection=read(d/'selection.json')
    ref=root/'planar/routes_spatial.json'
    require(sha(ref)==bank['source_sha256'] and sha(d/'catalogue.json')==selection['catalogue_sha256'],'inputs')
    initial=read(root/'planar/validation.json')['lifts']
    lines=frontier(bank['options'],selection['cross_edges'])
    table=[dict(curved_lifts=k,lifts=initial-e[0],vertical_saved_um=e[1],length_saved_nm=e[2],
                selected=list(e[3])) for k,e in sorted(lines.items())]
    require(table[0]['lifts']==read(d/'control/validation.json')['lifts'],'control bound')
    require(min(x['lifts'] for x in table)==read(d/'validation.json')['lifts'],'full bound')
    best=next((row for row in table if row['lifts']<=a.limit),None)
    report=dict(limit=a.limit,met=best is not None,solution=best,frontier=table,
                catalogue_sha256=sha(d/'catalogue.json'),
                scope='Minimum number of simultaneous bends among the recorded options on this fixed layout.')
    if best is not None:
        outcome,_=validate(read(ref),root/'target',bank['options'],best['selected'],sha(ref),a.verify)
        require(outcome['lifts']==best['lifts'] and outcome['simultaneous_turns']==best['curved_lifts'],'replay')
        report['board_sha256']=outcome['board_sha256']
    save(root/'budget.json',report,a.verify,True)
    print('limit',a.limit,'result',best and best['lifts'],'curved lifts',best and best['curved_lifts'])

if __name__=='__main__':main()
