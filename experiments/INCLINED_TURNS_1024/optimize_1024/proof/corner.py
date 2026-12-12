"""Independent, exact 1024-route lower bound using curvature at the corners.
python -B corner.py [--check]     No solver, external libraries or old results required.
"""
from bisect import bisect_left
from collections import defaultdict
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import argparse
import csv
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SRC = ROOT/'1217-report-materials/experiments/variable_bend_radius_1024/00_baseline_frozen'
DEST = HERE/'certificate.json'
D = 150000  # micrometres
G = {609,610,611,612}


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def um(x):
    raw = Decimal(str(x))*1000
    check(raw==int(raw),'noninteger um')
    return int(raw)


def inputs():
    files = [SRC/k for k in ('process_rules.json','assignment_1024.csv','routes_l3d.json')]
    rules = read(files[0])
    radius = um(rules['min_bend_radius_mm'])
    check(radius==15000,'radius changed')
    ref = {r['route_id']:r for r in read(files[2])['routes']}
    edges = defaultdict(dict)
    min_sq = D*D
    with files[1].open(encoding='utf-8-sig',newline='') as fp:
        for t in csv.DictReader(fp):
            i = int(t['route_id'])
            r = ref.pop(i)
            h = um(t['interface_z_mm'])
            check(h==um(rules['interfaces'][t['plane']])==um(r['start_z_mm'])==um(r['end_z_mm']),'level')
            xy,ports = [],[]
            for k,name in ((0,'source'),(-1,'target')):
                x,y = (um(t[name+'_'+axis+'_mm']) for axis in 'xy')
                side = t[name+'_side']
                check(r[name+'_side']==side and r[name+'_endpoint']==t[name+'_endpoint'],'identity')
                offset,u = {'S':(y,x),'E':(D-x,y),'N':(D-y,D-x),'W':(x,D-y)}[side]
                check(offset==0 and 0<u<D,'bad port')
                ports.append('SENW'.index(side)*D+u)
                xy.append((x,y))
                # Read only the tangent and position at the two ports, ignoring the interior.
                p = r['parts'][k]['primitives'][k]
                start,end = (p['p0'],p['p1']) if k==0 else (p['p1'],p['p0'])
                check(p['kind'] in ('line','arc') and all(abs(a*1000-b)<1e-4 for a,b in zip(start,(x,y))),'position')
                dx,dy = (a-b for a,b in zip(end,start))
                if p['kind']=='arc':
                    ux,uy = (a-b for a,b in zip(start,p['center']))
                    sign = 1 if (p['sweep']>0)==(k==0) else -1
                    dx,dy = -sign*uy,sign*ux
                nx,ny = {'S':(0,1),'E':(-1,0),'N':(0,-1),'W':(1,0)}[side]
                check(nx*dx+ny*dy>0 and abs(nx*dy-ny*dx)<1e-7,'port tangent')
            min_sq = min(min_sq,sum((a-b)**2 for a,b in zip(*xy)))
            edges[h][i] = sorted(ports)
    check(not ref and sorted(edges)==[25,525] and all(len(e)==512 for e in edges.values()),'coverage')
    for e in edges.values():
        check(len({x for ab in e.values() for x in ab})==2*len(e),'tied endpoints')
    # Every chord is longer than 2R, hence each path extends beyond pi*R/2.
    check(min_sq>(2*radius)**2,'paths must extend past the corner test')
    gap = um(rules['same_layer_2d_clearance_mm'])
    check(gap==80,'same-interface clearance')
    return edges,radius,gap,min_sq,{p.name:sha256(p.read_bytes()).hexdigest() for p in files}


def cross(ab,cd):
    a,b = ab
    c,d = cd
    return (a<c<b)!=(a<d<b)


def corners(ab,cd,R):
    # Opposite signs encode ports on the two sides of a common corner.
    out = []
    for j,name in enumerate(('SW','SE','NE','NW')):
        a,b = [min(((x-j*D+2*D)%(4*D)-2*D for x in pair),key=abs) for pair in (ab,cd)]
        # d < R*(sqrt(2)-1), checked in integer arithmetic.
        if a*b<0 and (max(abs(a),abs(b))+R)**2<2*R**2:
            out.append(dict(corner=name,offsets_um=[a,b]))
    return out


def envelope_conflicts(e,state,R,gap):
    """All distinct route pairs excluded by the unequal-offset test, per interface."""
    square,forced,near = set(),set(),set()
    for k in range(4):
        ports = [((x-k*D+2*D)%(4*D)-2*D,i) for i,ab in e.items() for x in ab]
        # At offsets >= R the test can never fire: sqrt(5)*R > 2*R+gap.
        check(5*R*R>(2*R+gap)**2,'offset filter')
        right = [(x,i) for x,i in ports if 0<x<R]
        left = [(-x,i) for x,i in ports if -R<x<0]
        for a,i in right:
            for b,j in left:
                if i==j:
                    continue
                key = tuple(sorted((i,j)))
                d2 = (R+a)**2+(R+b)**2
                if (max(a,b)+R)**2<2*R*R:
                    square.add(key)
                if d2<=(2*R)**2:
                    forced.add(key)
                if d2<(2*R+gap)**2:
                    near.add(key)
    check(square<=forced<=near,'conflict sets')
    extra = sorted((i,j) for i,j in near if not cross(e[i],e[j]))
    surviving = sum(not any((s>>i)&(s>>j)&1 for i,j in extra) for s in state[4])
    check(surviving==state[1],'new opportunity to raise bound')
    return dict(square_pairs=len(square),forced_intersection_pairs=len(forced),
                with_clearance_pairs=len(near),nonalternating_pairs=len(extra),
                nonalternating_ids=[list(x) for x in extra],surviving_choices=surviving)


# State = size, number of optima, intersection, union and at most 32 example masks.
# Route IDs in each set are stored as bits. Subproblems joined below have disjoint IDs.
def choose(a,b):
    if a[0]!=b[0]:
        return max(a,b)
    return (a[0],a[1]+b[1],a[2]&b[2],a[3]|b[3],(a[4]+b[4])[:32])


def plus(a,b):
    samples = tuple(x|y for x in a[4] for y in b[4])[:32]
    return (a[0]+b[0],a[1]*b[1],a[2]|b[2],a[3]|b[3],samples)


def singleton(i):
    return (1,1,1<<i,1<<i,(1<<i,))


def best(edges):
    """Right-endpoint sweep, with precomputed optimal interiors. O(n²) time, O(n) states."""
    order = sorted((b,a,i) for i,(a,b) in edges.items())
    rights = [b for b,a,i in order]
    before = {i:bisect_left(rights,a) for b,a,i in order}
    position = {i:j for j,(b,a,i) in enumerate(order)}
    empty = (0,1,0,0,(0,))
    inside = {}
    # For each left boundary, solve only up to the matching right boundary.
    # Chords whose left endpoints are further right already have interior solutions.
    for limit,k in sorted([(a,i) for b,a,i in order],reverse=True)+[(-1,None)]:
        dp = [empty]
        for j in range(position.get(k,len(order))):
            b,a,i = order[j]
            d = dp[-1]
            if a>limit:
                d = choose(d,plus(dp[before[i]],inside[i]))
            dp.append(d)
        if k is None:
            return dp[-1]
        inside[k] = plus(singleton(k),dp[-1])


def ids(mask):
    return [i for i in range(1,1025) if mask>>i&1]


def summary(state,e):
    n,count,always,possible,witnesses = state
    check(count==len(witnesses)==len(set(witnesses)),'incomplete list of optimal sets')
    lists = []
    for witness in witnesses:
        picked = ids(witness)
        check(len(picked)==n and always & witness==always and witness & possible==witness,'witness')
        check(all(not cross(e[i],e[j]) for i,j in combinations(picked,2)),'alternation in witness')
        lists.append(picked)
    check(set(ids(always))==set.intersection(*(set(x) for x in lists)), 'mandatory')
    check(set(ids(possible))==set.union(*(set(x) for x in lists)), 'possible')
    return dict(max_direct=n,optimal_subsets=count,mandatory=ids(always),possible=ids(possible),choices=lists)


def report():
    levels,R,gap,min_sq,hashes = inputs()
    a,b = levels[25],levels[525]
    proof = []
    for i,j in combinations(sorted(G),2):
        item = dict(pair=[i,j],alternating=cross(b[i],b[j]),corner_conflict=corners(b[i],b[j],R))
        check(item['alternating'] or item['corner_conflict'],'incomplete clique')
        proof.append(item)
    rest = {i:ab for i,ab in b.items() if i not in G}
    low,high,reduced = best(a),best(b),best(rest)
    # Independently optimize each branch of the at-most-one restriction.
    tight = reduced
    branches = {}
    for i in sorted(G):
        sub = {j:ab for j,ab in rest.items() if not cross(b[i],ab)}
        branch = plus(singleton(i),best(sub))
        tight = choose(tight,branch)
        branches[str(i)] = dict(max_direct=branch[0],optimal_subsets=branch[1])
    check((low[0],high[0],reduced[0],tight[0])==(134,82,80,81),'DP result')
    n = len(a)+len(b)
    return dict(input_sha256=hashes,units='um',side=D,min_radius=R,min_chord_squared_um2=min_sq,
                perimeter_origin='SW, then SE, NE, NW',group_ports={str(i):b[i] for i in sorted(G)},
                incompatibilities=proof,endpoint_only=dict(z25=low[0],z525=high[0],min_lifts=2*(n-low[0]-high[0])),
                z525_without_group=summary(reduced,rest),z525_branches=branches,
                z25=summary(low,a),z525=summary(tight,b),
                max_direct_upper_bound=low[0]+reduced[0]+1,
                min_lifts=2*(n-low[0]-reduced[0]-1),
                equality_candidate_subsets=low[1]*tight[1],
                unequal_offset_test=dict(gap_um=gap,z25=envelope_conflicts(a,low,R,gap),
                                         z525=envelope_conflicts(b,tight,R,gap)),
                scope='固定端口及法向、R≥15 mm、板内 G1 且曲率受限、端点同高、同高异路不可相交。达界候选满足端点次序和角点局部必要条件，未验证全局几何。')


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true')
    result = report()
    if p.parse_args().check:
        check(result==read(DEST),'certificate mismatch')
    else:
        DEST.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    for z in ('z25','z525'):
        r = result[z]
        print(z,r['max_direct'],'subsets',r['optimal_subsets'],'mandatory',len(r['mandatory']),'possible',len(r['possible']))
    print('PASS. Lower bound:',result['min_lifts'])
