"""Extract continuous 105 um centreline-neighbour intervals from the frozen typed primitives.

Flat sections: solve analytic boundary intersections of the exact finite line/arc tube;
obtain minima from intersections, endpoint extrema and common normals. Lengths in mm.
The 105 um screening radius is a geometric selection setting only.
"""
from __future__ import annotations
import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path

import numpy as np
from shapely import STRtree, LineString
from scipy.optimize import minimize_scalar, brentq

OUT = Path(__file__).resolve().parent
L = OUT.parent
AUDIT = L.parent / "00_audit"
ROOT = L.parents[2]
SCHEMES = ["G4", "variable_radius", "G5", "G6", "G7", "512_E4"]
MIGRATION_VARIANTS = ["512_E1", "512_E2", "512_E3"]
R = 0.105
SAG = 0.001
TOL = 2.e-9
TAU = 2 * math.pi
FIELDS = """event_id scheme route_a segment_a route_b segment_b event_class kind_a kind_b center_distance_um
distance_lower_um distance_upper_um s_a_min_mm s_a_max_mm s_b_min_mm s_b_max_mm s_a_closest_mm s_b_closest_mm
x_a_mm y_a_mm z_a_mm x_b_mm y_b_mm z_b_mm dz_um signed_angle_deg projected_angle_deg
kappa_a_mm_inv kappa_b_mm_inv overlap_parallel_mm axis_aligned_core_gap_um action_a_geom_mm action_b_geom_mm
interval_boundary_error_um method""".split()
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
    return h.hexdigest()

def norm(a): return math.hypot(a[0],a[1])
def dot(a,b): return a[0]*b[0]+a[1]*b[1]
def cross(a,b): return a[0]*b[1]-a[1]*b[0]
def sub(a,b): return a[0]-b[0],a[1]-b[1]
def shift(a,u,t): return a[0]+t*u[0],a[1]+t*u[1]
def clip(t,l,h): return max(l,min(h,t))
def ang(a,b): return math.acos(clip(a,-b,b)/b) * 180.0/math.pi if b>0 else None

@dataclass
class Curve:
    route:int
    seg:str
    base:float
    length:float
    z:float
    endz:float
    p:dict
    def __post_init__(self):
        p=self.p
        self.kind=p["kind"]
        if self.kind=="line":
            self.o=tuple(p["p0"])
            self.e=tuple(p["p1"])
            v=sub(self.e,self.o)
            self.u=v[0]/self.length,v[1]/self.length
            self.support=("l",self.o,self.u)
        elif self.kind=="arc":
            self.c=tuple(p["center"]);self.r=p["radius"];self.phi=p["start_angle"]
            self.sw=p["sweep"];self.sign=math.copysign(1,self.sw)
            self.o=self.xy(0);self.e=self.xy(self.length)
            self.support=("c",self.c,self.r)
        else:
            self.o=tuple(p["start"]);self.e=tuple(p["end"]);self.u=tuple(p["direction"])
            self.r=p["radius_mm"];self.th=abs(p["theta_rad"]);self.sign=math.copysign(1,self.endz-self.z)
        self.zlo=min(self.z,self.endz);self.zhi=max(self.z,self.endz)
    def xy(self,s):
        if self.kind=="arc":
            t=self.phi+self.sign*s/self.r
            return self.c[0]+self.r*math.cos(t),self.c[1]+self.r*math.sin(t)
        if self.kind=="line":return shift(self.o,self.u,s)
        return self.xyz(s)[:2]
    def arc_s(self,phi):
        a=(self.sign*(phi-self.phi))%TAU
        if a>TAU-1e-11:a=0.
        return a*self.r
    def param(self,q):
        if self.kind=="line":return dot(sub(q,self.o),self.u)
        return self.arc_s(math.atan2(q[1]-self.c[1],q[0]-self.c[0]))
    def xy_foot(self,q):
        if self.kind=="line":s=clip(self.param(q),0,self.length)
        else:
            s=self.param(q)
            if s>self.length:s=0. if norm(sub(q,self.o))<=norm(sub(q,self.e)) else self.length
        return s,norm(sub(q,self.xy(s)))
    def xyz(self,s):
        if self.kind!="transition":return (*self.xy(s),self.z)
        first=s<=self.length/2
        t=(s if first else self.length-s)/self.r
        run=self.r*math.sin(t)
        h=self.sign*2*self.r*math.sin(t/2)**2
        if first:return (*shift(self.o,self.u,run),self.z+h)
        return (*shift(self.e,self.u,-run),self.endz-h)
    def foot(self,q):
        if self.kind!="transition":
            s,d=self.xy_foot(q)
            return s,math.hypot(d,q[2]-self.z)
        # Project onto the two finite circular arcs in their vertical plane.
        left=dot(sub(q,self.o),self.u); right=-dot(sub(q,self.e),self.u)
        t0=clip(math.atan2(left,self.r-self.sign*(q[2]-self.z)),0,self.th)
        t1=clip(math.atan2(right,self.r+self.sign*(q[2]-self.endz)),0,self.th)
        a=t0*self.r;b=self.length-t1*self.r
        da=math.dist(q,self.xyz(a));db=math.dist(q,self.xyz(b))
        return (a,da) if da<=db else (b,db)
    def tangent(self,s):
        if self.kind=="line":return (*self.u,0.)
        if self.kind=="arc":
            t=self.phi+self.sign*s/self.r
            return -self.sign*math.sin(t),self.sign*math.cos(t),0.
        t=min(s,self.length-s)/self.r
        return self.u[0]*math.cos(t),self.u[1]*math.cos(t),self.sign*math.sin(t)
    def curvature(self,s):
        if self.kind=="line":return 0.
        if self.kind=="arc":return self.sign/self.r
        return (self.sign if s<=self.length/2 else -self.sign)/self.r
    def shape(self):
        if self.kind!="arc":return LineString([self.o,self.e])
        n=max(1,math.ceil(abs(self.sw)/(2*math.acos(1-SAG/self.r))))
        return LineString([self.xy(self.length*i/n) for i in range(n+1)])

def cuts(a,b):
    """All isolated intersections of the infinite support lines/circles."""
    k,o,v=a;j,p,w=b
    if k=="l" and j=="l":
        det=cross(v,w)
        if abs(det)<1.e-13:return []
        return [shift(o,v,cross(sub(p,o),w)/det)]
    if k=="c" and j=="l":return cuts(b,a)
    delta=sub(p,o)
    if k=="l":
        t=dot(delta,v);d=cross(delta,v);h2=w*w-d*d
        if h2 < -1e-12*max(1.,w*w):return []
        h=math.sqrt(max(0.,h2))
        return [shift(o,v,t-h),shift(o,v,t+h)]
    d=norm(delta)
    if d<1e-11 or d>v+w+TOL or d<abs(v-w)-TOL:return []
    t=(d*d+(v-w)*(v+w))/(2*d); u=delta[0]/d,delta[1]/d
    # Factored height handles near-tangent circular contacts.
    h2=((v+w-d)*(v+w+d)*(d-v+w)*(d+v-w))/(4*d*d)
    h=math.sqrt(max(0.,h2)); c=shift(o,u,t);n=-u[1],u[0]
    return [shift(c,n,h),shift(c,n,-h)]

def boundary_supports(b,rho):
    if b.kind=="line":
        n=-b.u[1],b.u[0]
        yield "l",shift(b.o,n,rho),b.u
        yield "l",shift(b.o,n,-rho),b.u
    else:
        yield "c",b.c,b.r+rho
        if b.r>rho:yield "c",b.c,b.r-rho
    yield "c",b.o,rho
    yield "c",b.e,rho

def planar_spans(a,b,rho):
    knots=[0.,a.length]
    for boundary in boundary_supports(b,rho):
        for q in cuts(a.support,boundary):
            s=a.param(q)
            if 0<s<a.length:knots.append(s)
    knots.sort()
    spans=[]
    for lo,hi in zip(knots,knots[1:]):
        if hi-lo<1.e-11:continue
        if b.xy_foot(a.xy((lo+hi)*.5))[1]<=rho+TOL:
            if spans and abs(spans[-1][1]-lo)<3e-9:spans[-1]=(spans[-1][0],hi)
            else:spans.append((lo,hi))
    for s in knots:
        if b.xy_foot(a.xy(s))[1]<=rho+TOL and not any(lo-TOL<=s<=hi+TOL for lo,hi in spans):
            spans.append((s,s))
    return sorted(spans)

def critical(a,b):
    pts=[0.,a.length]
    def add(q):
        s=a.param(q)
        if -TOL<=s<=a.length+TOL:pts.append(clip(s,0,a.length))
    def normal(phi):
        for angle in (phi,phi+math.pi):
            s=a.arc_s(angle)
            if s<=a.length:pts.append(s)
    for q in (b.o,b.e):
        pts.append(a.xy_foot(q)[0])
        if a.kind=="arc":normal(math.atan2(q[1]-a.c[1],q[0]-a.c[0]))
    for q in cuts(a.support,b.support):add(q)
    if a.kind=="arc":
        normal(math.atan2(b.u[0],-b.u[1]) if b.kind=="line" else math.atan2(b.c[1]-a.c[1],b.c[0]-a.c[0]))
    elif b.kind=="arc":pts.append(a.xy_foot(b.c)[0])
    return pts

def planar(a,b):
    dz=abs(a.z-b.z)
    if dz>R+TOL:return []
    rho=math.sqrt(max(0.,R*R-dz*dz))
    aspans=planar_spans(a,b,rho)
    if not aspans:return []
    bspans=planar_spans(b,a,rho)
    points=critical(a,b)
    rows=[]
    for l,h in aspans:
        sa,sb,d=min(((s,*b.xy_foot(a.xy(s))) for s in [l,h]+[x for x in points if l<x<h]),key=lambda v:v[2])
        matches=[x for x in bspans if x[0]-1e-6<=sb<=x[1]+1e-6]
        if not matches:raise ValueError(("unmatched reciprocal interval",a.route,a.seg,b.route,b.seg,l,h,sa,sb,d,bspans))
        bl,bh=matches[0];dist=math.hypot(d,dz)
        rows.append((l,h,bl,bh,sa,sb,dist,dist,0.00001,"analytic_finite_tube"))
    return rows


def trans_spans(a,b):
    # Distance to a closed curve is 1-Lipschitz in source arclength.
    # Classify whole intervals using midpoint enclosures; retain ambiguous grazing
    # cells (<= 0.02 um) for separate reporting and witness validation.
    stack=[(0.,a.length)]; cells=[]
    def d(s):return b.foot(a.xyz(s))[1]
    while stack:
        lo,hi=stack.pop(); mid=(lo+hi)/2; v=d(mid); rad=(hi-lo)/2
        if v-rad>R+1e-11:continue
        if v+rad<=R or hi-lo<=0.00002:
            cells.append((lo,hi));continue
        stack.extend([(mid,hi),(lo,mid)])
    spans=[]
    for l,h in cells:
        if spans and abs(l-spans[-1][1])<1e-11:spans[-1]=(spans[-1][0],h)
        else:spans.append((l,h))
    return spans

def chord_closest(p0,p1,q0,q1):
    v=np.subtract(p1,p0);w=np.subtract(q1,q0);q=np.subtract(p0,q0)
    av=float(v@v);aw=float(w@w);vw=float(v@w);vq=float(v@q);wq=float(w@q)
    test=[(0.,clip(wq/aw,0,1) if aw else 0.),(1.,clip((wq+vw)/aw,0,1) if aw else 0.),
          (clip(-vq/av,0,1) if av else 0.,0.),(clip((vw-vq)/av,0,1) if av else 0.,1.)]
    det=av*aw-vw*vw
    if det>1e-14*av*aw:
        t=(vw*wq-aw*vq)/det; u=(av*wq-vw*vq)/det
        if 0<t<1 and 0<u<1:test.append((t,u))
    return min(((math.sqrt(float((off:=q+v*t-w*u)@off)),t,u) for t,u in test),key=lambda x:x[0])

def circ_error(a,lo,hi):
    return 0. if a.kind=="line" else (hi-lo)**2/(8*a.r)

def continuous_min(a,b,al,ah,bl,bh):
    # Finite-arc chords differ from the true curves by <= L^2/(8R).
    # Split double arcs at their inflections; bound all retained rectangles.
    import heapq
    def parts(c,lo,hi):
        m=c.length/2
        return [(lo,m),(m,hi)] if c.kind=="transition" and lo<m<hi else [(lo,hi)]
    heap=[];best=(float('inf'),al,bl);tol=0.00005
    def put(l,h,v,w):
        nonlocal best
        cd,t,u=chord_closest(a.xyz(l),a.xyz(h),b.xyz(v),b.xyz(w))
        sa=l+(h-l)*t;sb=v+(w-v)*u
        st,dist=b.foot(a.xyz(sa))
        # A global foot outside this B window is only a lower-distance trial.
        for aa,bb in [(sa,sb),(sa,clip(st,v,w)),(clip(a.foot(b.xyz(sb))[0],l,h),sb)]:
            d=math.dist(a.xyz(aa),b.xyz(bb))
            if d<best[0]:best=(d,aa,bb)
        ea=circ_error(a,l,h);eb=circ_error(b,v,w)
        z_a=sorted((a.xyz(l)[2],a.xyz(h)[2]));z_b=sorted((b.xyz(v)[2],b.xyz(w)[2]))
        lower=max(0.,cd-ea-eb-1e-10,z_a[0]-z_b[1],z_b[0]-z_a[1])
        if lower<best[0]:heapq.heappush(heap,(lower,l,h,v,w,ea,eb))
    for l,h in parts(a,al,ah):
        for v,w in parts(b,bl,bh):put(l,h,v,w)
    while heap and heap[0][0]<best[0]-tol:
        low,l,h,v,w,ea,eb=heapq.heappop(heap)
        if ea>=eb:put(l,(l+h)/2,v,w);put((l+h)/2,h,v,w)
        else:put(l,h,v,(v+w)/2);put(l,h,(v+w)/2,w)
    return best,min(best[0],heap[0][0] if heap else best[0])

def spatial(a,b):
    aa=trans_spans(a,b)
    if not aa:return []
    bb=trans_spans(b,a);rows=[]
    for l,h in aa:
        for v,w in bb:
            (d,sa,sb),low=continuous_min(a,b,l,h,v,w)
            if low<=R+1e-10:
                rows.append((l,h,v,w,sa,sb,d,low,0.02,"3d_circular_arc_enclosure" if d<=R+1e-10 else "threshold_grazing_candidate"))
    return rows

def event(a,b,r,scheme,idx):
    l,h,bl,bh,sa,sb,d,lower,err,method=r
    pa,pb=a.xyz(sa),b.xyz(sb);ta,tb=a.tangent(sa),b.tangent(sb)
    alpha=ang(sum(x*y for x,y in zip(ta,tb)),1.)
    axy=ang(dot(ta,tb),norm(ta)*norm(tb))
    k1,k2=a.kind,b.kind
    overlap=0.; gap=None
    if "transition" in (k1,k2):cl="transition_transition" if k1==k2 else "transition_"+(k2 if k1=="transition" else k1)
    elif k1==k2=="line" and abs(cross(a.u,b.u))<1e-10:
        u,v=sorted((a.param(b.o),a.param(b.e)))
        overlap=max(0.,min(a.length,v)-max(0.,u))
        cl="parallel" if overlap>1e-8 else "end_to_end"
        if overlap>1e-8:
            side=abs(cross(sub(b.o,a.o),a.u))
            gap=math.hypot(max(0.,side-.007),max(0.,abs(a.z-b.z)-.007))*1000
    elif math.dist(pa[:2],pb[:2])<=2.e-8:
        cl="same_layer_crossing" if abs(a.z-b.z)<=1e-8 else "projected_crossing"
        if min(alpha,180-alpha)<1e-4:cl=cl.replace("crossing","tangency_or_coincidence")
    else:cl="nonparallel"
    vals=[f"{scheme}.{a.route}.{a.seg}.{b.route}.{b.seg}.{idx}",scheme,a.route,a.seg,b.route,b.seg,cl,k1,k2,1000*d,1000*lower,
          1000*d,a.base+l,a.base+h,b.base+bl,b.base+bh,a.base+sa,b.base+sb,*pa,*pb,(pb[2]-pa[2])*1000,alpha,axy,
          a.curvature(sa),b.curvature(sb),overlap,gap,h-l,bh-bl,err,method]
    return dict(zip(FIELDS,vals,strict=True))

def load_inventory():
    sets=defaultdict(list); hist=defaultdict(Counter)
    with (AUDIT/"REAL_GEOMETRY_REQUIREMENTS.csv").open(encoding="utf-8-sig",newline="") as f:
        for r in csv.DictReader(f):
            scheme=r["scheme"];kind=r["record_type"]
            if scheme not in SCHEMES+MIGRATION_VARIANTS:continue
            if kind=="route":hist[scheme]["routes"]+=1
            if kind not in {"line","arc","transition"}:continue
            hist[scheme]["primitives"]+=1
            if r["z_a_mm"]=="" or r["z_b_mm"]=="":
                hist[scheme]["missing_physical_z"]+=1
                continue
            p=json.loads(r["members"])
            sets[scheme].append(Curve(int(r["route_a"]),r["segment_a"],float(r["s_a_mm"]),float(r["length_mm"]),
                                      float(r["z_a_mm"]),float(r["z_b_mm"]),p))
    return sets,hist

def process(scheme,items,hist):
    shapes=[c.shape() for c in items];tree=STRtree(shapes); counts=Counter(hist);classes=Counter(); methods=Counter()
    dest=OUT/f"{scheme}.csv";tmp=dest.with_suffix(".tmp")
    nearest={}
    with tmp.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,FIELDS);w.writeheader()
        for start in range(0,len(items),128):
            pairs=tree.query(shapes[start:start+128],predicate="dwithin",distance=R+2*SAG+TOL).T
            for ii,j in pairs:
                i=int(ii)+start;j=int(j)
                if i>=j:continue
                a,b=items[i],items[j]
                if a.route==b.route:continue
                counts["expanded_xy_pairs"]+=1
                if max(a.zlo-b.zhi,b.zlo-a.zhi)>R+TOL:continue
                counts["xy_and_height_candidates"]+=1
                if a.route>b.route:a,b=b,a
                sols=spatial(a,b) if "transition" in (a.kind,b.kind) else planar(a,b)
                if sols:counts["confirmed_or_grazing_primitive_pairs"]+=1
                for idx,s in enumerate(sols):
                    e=event(a,b,s,scheme,idx);classes[e["event_class"]]+=1;methods[e["method"]]+=1;counts["events"]+=1
                    key=e["event_class"]
                    if key not in nearest or e["center_distance_um"]<nearest[key]["center_distance_um"]:nearest[key]=e.copy()
                    w.writerow({k:(format(v,".13g") if isinstance(v,float) else v) for k,v in e.items()})
            if start and start%1024==0:print(scheme,start,len(items),counts["events"],flush=True)
    tmp.replace(dest)
    summary=dict(counts=dict(counts),event_classes=dict(classes),methods=dict(methods),nearest=nearest,events_sha256=sha(dest))
    (OUT/f"{scheme}.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print("complete",scheme,dict(counts),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--scheme",action="append",choices=SCHEMES+MIGRATION_VARIANTS)
    parser.add_argument("--force", action="store_true", help="Recompute even when input, code and verified artifact hashes match.")
    args=parser.parse_args()
    cache_path=OUT/"verified_cache.json"
    cache=json.loads(cache_path.read_text()) if cache_path.exists() else {}
    version=sha(Path(__file__))
    input_hash=sha(AUDIT/"REAL_GEOMETRY_REQUIREMENTS.csv")
    cache_matches=(cache.get("screen_sha256")==version and cache.get("inventory_sha256")==input_hash)
    pending=[]
    for scheme in args.scheme or SCHEMES:
        entry=cache.get("scheme_sha256",{}).get(scheme,{})
        outputs=[OUT/(scheme+ext) for ext in [".csv",".json"]]
        if not args.force and cache_matches and all(path.exists() and sha(path)==entry.get(path.suffix) for path in outputs):
            print("verified cache",scheme,flush=True)
        else:
            pending.append(scheme)
    if pending:
        sets,hist=load_inventory()
        for scheme in pending:
            process(scheme,sets[scheme],hist[scheme])


