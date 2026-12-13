"""Close-call distances under anisotropic affine position errors.

Split the original analytic arc, not a fitted circle in the deformed frame.
The deformed sag/chord Hausdorff error is bounded by ||A|| times the original.
"""
from gaps import ct,expand,routes,BOARDS,ROOT,bracket,GUARD
from functools import lru_cache
import numpy as np,heapq,math
def resized(p,a,b):return (p[0]*a,p[1]*a,p[2]*b)
def bounds(x,y,a,b):
    u=ct.Span(resized(x.p,a,b),resized(x.q,a,b))
    v=ct.Span(resized(y.p,a,b),resized(y.q,a,b))
    p,q=ct.closest_chords(u,v);n=ct.sub(q,p);l=math.hypot(*n)
    low=0.
    if l:
        # Project endpoints on n and deduct sagitta envelopes, all in mm.
        lo=min(ct.dot(ct.sub(z,u.p),n) for z in (v.p,v.q))
        hi=max(0.,ct.dot(ct.sub(u.q,u.p),n))
        low=max(0.,(lo-hi)/l-max(a,b)*(x.sag()+y.sag())-GUARD)
    pp=x.on_curve(resized(p,1/a,1/b))
    qq=y.on_curve(resized(q,1/a,1/b))
    high=math.dist(resized(pp,a,b),resized(qq,a,b))+GUARD
    assert low<=high
    return low,high,pp,qq
def distance(x,y,a,b,eps=2.0e-8):
    stack=[];m=0;best=math.inf;wit=None
    def add(x,y):
        nonlocal m,best,wit
        l,h,p,q=bounds(x,y,a,b)
        if h<best:best=h;wit=(p,q)
        if l<best:heapq.heappush(stack,(l,m,x,y))
        m+=1
    add(x,y)
    while stack:
        lo,_,u,v=heapq.heappop(stack)
        if best-lo<eps:return max(0.,min(lo,best)),best,wit,m
        if m>1000000:raise RuntimeError((lo,best,m))
        assert max(u.sag(),v.sag())>1.e-14
        if u.sag()>v.sag():
            for z in u.split():add(z,v)
        else:
            for z in v.split():add(u,z)
    raise ArithmeticError('lost pair')
@lru_cache(maxsize=1)
def get(tag):
    path=BOARDS[tag] if tag in BOARDS else ROOT/'11_loss_aware_milp'/('robust32/R4' if tag=='R4' else tag)/'routes_ramp.json'
    return routes(path)
@lru_cache(maxsize=512)
def pieces(tag,i,j):
    return [x.arc for x in expand(get(tag)[i-1]) if x.tag[1]==j]
def refine(tag,row,a,b):
    i,j,pi,pj,cls,lo,hi,xy,z,_,angle=row
    choices=[]
    for x in pieces(tag,int(i),int(pi)):
        for y in pieces(tag,int(j),int(pj)):
            hit=bracket(x,y,.1+GUARD,.000025)
            if not hit:continue
            l,h,p,q=hit
            if abs(1000*l-lo)>1.e-7 or abs(1000*h-hi)>1.e-7:continue
            if abs(1000*abs(p[2]-q[2])-z)>1.e-7 or abs(1000*math.dist(p[:2],q[:2])-xy)>1.e-7:continue
            choices.append(distance(x,y,a,b))
    assert choices,(tag,row)
    # Tied tuples occur at joins. Keep the joint minimum, never credit a
    # larger margin by arbitrary tie-breaking.
    k=int(np.argmin([w[1] for w in choices]))
    p,q=choices[k][2]
    return dict(lo_um=min(r[0] for r in choices)*1000.,hi_um=choices[k][1]*1000.,
                nominal_p_mm=p,nominal_q_mm=q,nbounds=sum(r[3] for r in choices),ties=len(choices))

