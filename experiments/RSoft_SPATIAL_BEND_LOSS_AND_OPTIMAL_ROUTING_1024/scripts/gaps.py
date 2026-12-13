"""Guaranteed route-to-route distance brackets, all extended parts and high-risk events."""
from spatial import *
import argparse,heapq,psutil
sys.path.insert(0,str(Z/'master'))
import solve
from solve import expand,g
import certify as ct
X=ROOT/'10_crosstalk_validation'
GUARD=2e-9
def chord(a,b):
    p,q=ct.closest_chords(a,b); d=math.dist(p,q)
    lo=0.
    if d:
        n=ct.sub(q,p)
        gap=(min(ct.dot(ct.sub(b.p,a.p),n),ct.dot(ct.sub(b.q,a.p),n))-max(0.,ct.dot(ct.sub(a.q,a.p),n)))/d
        lo=max(0.,gap-a.sag()-b.sag()-GUARD)
    u,v=a.on_curve(p),b.on_curve(q)
    return lo,math.dist(u,v)+GUARD,u,v
def bracket(a,b,cut,eps=.000035):
    pile=[]; best=math.inf; n=0
    def add(p,q):
        nonlocal n,best,u,v
        lo,hi,i,j=chord(p,q); n+=1
        if hi<best:best,u,v=hi,i,j
        if lo<cut:heapq.heappush(pile,(lo,n,p,q))
    u=v=None
    add(a,b)
    while pile:
        lo,_,p,q=heapq.heappop(pile)
        if lo>=cut:return
        if best-lo<=eps:return lo,best,u,v
        assert n<200000 and max(p.sag(),q.sag())>1.e-12,(best,lo,n)
        if p.sag()>=q.sag():
            for pt in p.split():add(pt,q)
        else:
            for qt in q.split():add(p,qt)
def nearest(idx,pieces,eps=.00004):
    rr=pieces[0].tag[0]; R=.105
    while R<500:
        best=math.inf; L=math.inf
        for u in pieces:
            x,y,b,c=g.bounds(u)
            for m in idx.tree.query(g.shapely.box(x-R,y-R,b+R,c+R)):
                v=idx.parts[m]
                if v.tag[0]==rr or max(v.lo-u.hi,u.lo-v.hi)>2000*R:continue
                hit=bracket(u.arc,v.arc,min(R,best),eps)
                if not hit:continue
                l,h,p,q=hit
                L=min(L,l)
                if h<best:best=h; witness=(v.tag[0],u.tag[1],v.tag[1],p,q)
        if best<R:
            assert best-L<eps+1.e-9
            j,a,b,p,q=witness
            return dict(nearest_route=j,lower_um=L*1000,upper_um=best*1000,own_part=a,other_part=b,point_mm=p,neighbour_mm=q)
        R*=2
    raise RuntimeError('no distance witness')
def board_idx(rr):
    return g.Index(x for r in rr for x in expand(r))
def structures():
    occurs=cread(G/'occurrences.csv')
    out=[]; hist=[]
    for board,f in {**BOARDS,**catalog()}.items():
        needed=[r for r in occurs if r['board']==board]
        if not needed:continue
        cache=S/'gaps'/f'{board}_{sha(f)[:12]}.json'
        if cache.exists():out.extend(jread(cache));continue
        t=time.monotonic()
        parts=board_idx(routes(f))
        spans=defaultdict(list)
        for v in parts.parts:spans[v.tag[:2]].append(v)
        data=[]
        for r in needed:
            pair=int(r['route_id']),int(r['part'])
            data.append({**r,**nearest(parts,spans[pair])})
        print(board,len(data),round(time.monotonic()-t,2),flush=True)
        jwrite(cache,data)
        out.extend(data)
    stats={r['id']:r for r in cread(G/'structures.csv')}
    cwrite(ROOT/'geometry_inventory.csv',[{**r,**stats[r['id']]} for r in out])
    assert len(out)==len(occurs)
    print('min bracket',min(r['lower_um'] for r in out),min(r['upper_um'] for r in out))
if __name__=='__main__':structures()
