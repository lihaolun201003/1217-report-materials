"""Constructive displacement witnesses with fixed ports and tangents.

Take two *flat straight* interiors on adjacent levels. A crossing of the
projected lines gives visible separation exactly 50 um. On each participating
guide use a single vertical bump a sin(pi s/B)^4, 0<s<B, centered at the
crossing and pointing toward the other guide. Both endpoints and their
first three derivatives are unchanged, even when connected to another
segment. Pick a disjoint set of route pairs to give ONE simultaneous
perturbation, without interpreting worst-case positions as a yield model.
"""
from common import *
from spatial import BOARDS,routes
from collections import defaultdict
import gzip,io,argparse
D=ROOT/'12_robustness'/'registration'/'local'
WIDTHS=[1.25,2.,5.,10.,20.]
OFFSETS=[.25,.5,1.,2.]
def optical(tag):
    return BOARDS[tag] if tag in BOARDS else ROOT/'11_loss_aware_milp'/tag/'routes_ramp.json'
def spans(board):
    lookup=defaultdict(list)
    for i,g in enumerate(board,1):
        for j,p in enumerate(g['parts']):
            if p['kind']!='flat':continue
            z=p['z_mm']
            for k,t in enumerate(p['primitives']):
                if t['kind']!='line':continue
                u,v=t['p0'],t['p1']
                L=math.dist(u,v)
                if L<WIDTHS[0]:continue
                lookup[round(z*1e6)].append([i,j,k,*u,*v,L,z])
    return lookup
def cross(a,b):return a[...,0]*b[...,1]-a[...,1]*b[...,0]
def contacts(board):
    lines=spans(board)
    for height in sorted(lines):
        if height+50000 not in lines:continue
        y=np.array(lines[height+50000],dtype=float)
        c=y[:,3:5];v=y[:,5:7]-c
        for w in lines[height]:
            x=np.array(w);a=x[3:5];u=x[5:7]-a
            div=cross(u,v)
            js=np.flatnonzero((y[:,0]!=x[0]) & (np.abs(div)>1.e-10*x[7]*y[:,7]))
            # All admissible line intersections independent of the 100 um
            # clearance screen and without any discretization along a route.
            ii=cross(c[js]-a,v[js])/div[js];jj=cross(c[js]-a,u)/div[js]
            W=2.*np.minimum(np.minimum(ii,1.-ii)*x[7],np.minimum(jj,1.-jj)*y[js,7])
            for m in np.flatnonzero(W>=min(WIDTHS)+1.e-8):
                b=y[js[m]]
                p=a+ii[m]*u;w2=c[js[m]]+jj[m]*v[js[m]]
                assert norm(p-w2)<1e-7 and abs((b[8]-x[8])*1000.-50.)<1e-6
                yield dict(lower=int(x[0]),upper=int(b[0]),lower_part=int(x[1]),upper_part=int(b[1]),lower_line=int(x[2]),upper_line=int(b[2]),
                        pos_lo_mm=x[7]*ii[m],pos_hi_mm=b[7]*jj[m],x_mm=p[0],y_mm=p[1],z_lo_mm=x[8],z_hi_mm=b[8],
                        max_support_mm=W[m],angle_deg=np.degrees(np.arctan2(abs(div[js[m]]),abs(u@v[js[m]]))))
def norm(x):return float(np.sqrt(np.sum(x*x)))
def ids(t):return tuple(sorted([int(t['lower']),int(t['upper'])]))
def save_events(tag,ev):
    g=D/(tag+'_crossings.csv.gz')
    with g.open('wb') as out,gzip.GzipFile(filename='',mode='wb',fileobj=out,mtime=0) as z,io.TextIOWrapper(z,encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(ev[0]),lineterminator='\n');w.writeheader();w.writerows(ev)
    return sha(g)
def verify_geom(board,r,B):
    pts=[]
    for h,k in [('lower','lo'),('upper','hi')]:
        j=int(r[h]);p=board[j-1]['parts'][int(r[h+'_part'])]
        t=p['primitives'][int(r[h+'_line'])]
        assert p['kind']=='flat' and t['kind']=='line'
        old=[float(r['x_mm']),float(r['y_mm'])]
        s=math.dist(old,t['p0'])
        L=math.dist(t['p1'],t['p0'])
        assert s>B/2 and L-s>B/2 and abs(s-float(r['pos_'+k+'_mm']))<1e-7
        x,y=[a+(b-a)*s/L for a,b in zip(t['p0'],t['p1'])]
        assert math.dist([x,y],old)<1.e-7
        pts.append([x,y,p['z_mm']])
    assert abs(math.dist(*pts)*1000.-50.)<1.e-6
    a,b=pts
    for t in OFFSETS:
        new=math.dist([a[0],a[1],a[2]+t/1000],[b[0],b[1],b[2]-t/1000])*1000
        assert abs(new-(50.-2*t))<1.e-6
def profile(W,t):
    a=t*.001
    # f'' = (4 pi^2 / W^2) (3 sin^2 - 4 sin^4). The largest magnitude
    # occurs at the middle where the slope vanishes. Curvature is exact.
    m=a*3*math.sqrt(3)*math.pi/(4*W)
    R=W**2/(4*math.pi**2*a)
    assert R>=15.
    u,v=np.polynomial.legendre.leggauss(24)
    z=np.pi*.5*(1.+u)
    dl=(np.sqrt(1.+(4*np.pi*a/W*np.sin(z)**3*np.cos(z))**2)-1.)@v*W*.5
    return dict(bump_um=t,local_min_R_mm=R,peak_added_slope=m,trial_gap_at_center_um=50.-2*t,
           extra_length_per_disturbed_route_um=dl*1000,extra_propagation_per_disturbed_route_db=dl*.005)
def process(tag):
    import networkx as nx
    board=routes(optical(tag));assert len(board)==1024
    ev=list(contacts(board));assert ev
    sha0=save_events(tag,ev)
    result=[];pairs=[]
    for B in WIDTHS:
        a=[r for r in ev if r['max_support_mm']>=B+1e-8]
        by={}
        for r in a:
            key=ids(r)
            if key not in by or by[key]['max_support_mm']<r['max_support_mm']:by[key]=r
        G=nx.Graph()
        G.add_edges_from(sorted(by))
        # A verified matching suffices. No global extremal claim is made for
        # arbitrary perturbations, supports, or even for this set of witnesses.
        match=sorted(tuple(sorted(e)) for e in nx.max_weight_matching(G,maxcardinality=True))
        assert len({v for e in match for v in e})==2*len(match)
        for e in match:
            r=by[e];verify_geom(board,r,B)
            pairs.append(dict(tag=tag,support_mm=B,**r))
        for u in OFFSETS:
            result.append(dict(tag=tag,support_mm=B,**profile(B,u),admissible_crossings=len(a),exposed_pairs=len(by),
                incident_routes=len(G),simultaneous_shortfalls_at_least=len(match),distinct_disturbed_routes=2*len(match),
                event_sha=sha0,source_sha=sha(optical(tag))))
        print(tag,B,len(a),len(by),len(match),flush=True)
    cwrite(D/(tag+'_disjoint.csv'),pairs)
    cwrite(D/(tag+'_bounds.csv'),result)
def verify(tag):
    board=routes(optical(tag))
    rows=cread(D/(tag+'_bounds.csv')); assert len(rows)==len(WIDTHS)*len(OFFSETS)
    match=cread(D/(tag+'_disjoint.csv'))
    for W in WIDTHS:
        q=[r for r in match if float(r['support_mm'])==W]
        assert len({i for e in q for i in ids(e)})==2*len(q)
        for r in q:verify_geom(board,r,W)
        for r in rows:
            if float(r['support_mm'])!=W:continue
            assert len(q)==int(r['simultaneous_shortfalls_at_least']) and sha(optical(tag))==r['source_sha']
            assert r['event_sha']==sha(D/(tag+'_crossings.csv.gz'))
            for k,v in profile(W,float(r['bump_um'])).items():assert abs(float(r[k])-v)<1e-8
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tags',nargs='+');p.add_argument('--check',action='store_true')
    a=p.parse_args()
    if not a.check:D.mkdir(exist_ok=True,parents=True)
    for tag in a.tags:
        if not a.check:process(tag)
        verify(tag)
    if not a.check:cwrite(D/'summary.csv',[r for p in sorted(D.glob('*_bounds.csv')) for r in cread(p)])

