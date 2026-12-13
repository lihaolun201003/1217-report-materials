"""Portable maps for refining the 100-um screen along each source arc.
An event refers to the *subdivided* analytic elements used in the geometry
index. Original route IDs are 1-based. Packed primitive columns are 0-based.
"""
from neighbours import *
DIR=X/'modal'/'exposure'
def pack(tag,idx,pairs):
    ids=np.array(pairs,dtype=np.int32)
    data=[]
    for piece in idx.parts:
        x=piece.arc
        P,Q=np.array(x.p),np.array(x.q)
        if x.center:
            R=x.radius;n=unit(np.cross(P-x.center,Q-x.center));U=(P-x.center)/R;T=np.cross(n,U)
            K=-U/R
            assert math.dist(Q,x.center+R*(math.cos(x.angle)*U+math.sin(x.angle)*T))<1.e-8
            assert x.angle<math.pi/2
        else:
            K=np.zeros(3);T=unit(Q-P)
        data.append([*piece.tag[:3],*P,*Q,*T,*K,span_length(x)])
    arr=np.array(data)
    assert arr.shape[1]==16
    assert len(ids)==jread(X/(tag+'_metrics.json'))['pieces_in_screen'] if (X/(tag+'_metrics.json')).exists() else len(ids)>0
    p=DIR/(tag+'_arcs.npz');DIR.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(p,index=ids,arc_mm=arr)
    print(tag,'packed',len(arr),len(ids),flush=True)
def build(tag):
    f=BOARDS[tag] if tag in BOARDS else ROOT/'11_loss_aware_milp'/tag/'routes_ramp.json'
    idx=board_idx(routes(f))
    arc=idx.parts;threshold=.100
    groups=defaultdict(list)
    for n,w in enumerate(arc):groups[w.tag[:2]].append(n)
    events=[]
    # Use witness positions only to resolve the primitive indices, then
    # re-test both range enclosures. At shared endpoints multiple matches
    # are possible. Account for multiplicity without reusing a primitive pair.
    used=set()
    def subset(r,a):
        k,j,coords=('i','part_i','1') if a==0 else ('j','part_j','2')
        P=tuple(float(r[c+coords]) for c in 'xyz')
        for i in groups[int(r[k]),int(r[j])]:
            x=arc[i].arc
            if not x.center:
                if abs(math.dist(x.p,P)+math.dist(x.q,P)-math.dist(x.p,x.q))<1.e-8:yield i
                continue
            if abs(math.dist(P,x.center)-x.radius)>1.e-7:continue
            if max(math.dist(P,x.p),math.dist(P,x.q))<=math.dist(x.p,x.q)+1.e-7:yield i
    with gzip.open(S/'pairs'/tag/'events.csv.gz','rt') as fp:
        for r in csv.DictReader(fp):
            candidates=[]
            for i in subset(r,0):
                for j in subset(r,1):
                    if (i,j) in used:continue
                    a,b=arc[i].arc,arc[j].arc
                    if abs(range_upper(a,b,threshold)-float(r['source_i_extent_mm']))>1.e-10:continue
                    if abs(range_upper(b,a,threshold)-float(r['source_j_extent_mm']))>1.e-10:continue
                    candidates.append((i,j))
            if len(candidates)>1:
                keep=[]
                for i,j in candidates:
                    y=bracket(arc[i].arc,arc[j].arc,threshold+GUARD,.000025)
                    if y and abs(y[0]*1000-float(r['lo_um']))<1.e-8 and abs(y[1]*1000-float(r['hi_um']))<1.e-8:keep.append((i,j))
                candidates=keep
            assert candidates,r
            e=candidates[0];events.append(e);used.add(e)
    assert len(events)==len(used)
    pack(tag,idx,events)
if __name__=='__main__':
    for tag in sys.argv[1:] or ['Z1778','Z2177']:build(tag)

