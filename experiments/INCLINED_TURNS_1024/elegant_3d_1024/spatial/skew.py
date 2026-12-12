"""Two tangent arcs in tilted planes spanning a turn or a subturn."""
from __future__ import annotations
from dataclasses import dataclass
from collections import Counter
from functools import lru_cache
from pathlib import Path
import json, math, sys, hashlib
import numpy as np
import shapely

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / 'zero_crossing_1024'
sys.path.insert(0, str(BASE))
from certify import Span, Piece, add, sub, dot, cross, compare, height, pieces, require, GUARD
from paths import restore

R = 15.
HALF = math.pi/2
K = (0.,0.,1.)
BASEFILE = BASE/'result/routes_l3d.json'
LEVELS = {(50*k-325)/1000 for k in range(20)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding='utf8'))


def write(path,obj):
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=1),encoding='utf8')


def xy_mode(source):
    name=source.name.lower()
    if name.startswith('cold') and name[4:5] in tuple('12345'):
        return name[:5]
    if (source/'choices.txt').is_file():
        return 'tangent' if 'slant' in name else 'ortho'
    return None


def archive_path(folder,mode):
    if mode.startswith('cold'):return folder/(mode+'_parent')
    return folder/('parent_slant' if mode=='tangent' else 'parent_ortho')


def get_board(schedule=None):
    routes=sorted(read(BASEFILE)['routes'], key=lambda r:r['route_id'])
    if schedule:
        source=Path(schedule).parent
        mode=xy_mode(source)
        if mode:
            require(Path(schedule).name=='schedule.txt','XY variant requires schedule.txt')
            sys.path.insert(0,str(HERE.parent))
            from curves import decode
            parts=decode(source,mode)
        else:
            parts=restore('jitter5',schedule)
        for r in routes:
            r['parts']=parts[r['route_id']]
    return routes


def parent_file(folder, delta):
    if not delta['schedule_sha256']:
        return None
    if 'xy_mode' in delta:
        source=archive_path(folder,delta['xy_mode'])
        choices=source/'choices.txt'
        require((sha(choices) if choices.is_file() else None)==delta['choices_sha256'],'XY choices changed')
        schedule=source/'schedule.txt'
    else:
        schedule=folder/'parent_schedule.txt'
    require(sha(schedule)==delta['schedule_sha256'],'schedule changed')
    return schedule


def scale(d,t):
    return d[0]*t,d[1]*t,d[2]*t


def unit(v):
    return scale(v,1/math.sqrt(dot(v,v)))


def tangent(d,e,a):
    return add(scale(d,math.cos(a)),math.sin(a),e)


def arc_data(p, ti, to, radius, tag):
    # ti and to are unit tangent vectors. The center lies in their plane.
    x=dot(ti,to)
    angle=math.atan2(math.sqrt(dot(cross(ti,to),cross(ti,to))), x)
    q=add(p,radius*math.tan(angle/2),add(ti,1,to))
    center=add(p,radius,unit(add(to,-x,ti)))
    return dict(kind=tag,start=p,end=q,center=center,radius_mm=radius,sweep_rad=angle)


def length(part):
    if 'primitives' in part:
        return sum(abs(p['radius']*p['sweep']) if 'radius' in p else math.dist(p['p0'],p['p1']) for p in part['primitives'])
    if 'sweep_rad' in part:
        return part['radius_mm']*part['sweep_rad']
    if 'length_mm' in part:
        return part['length_mm']
    return math.dist(part['start'],part['end'])


@lru_cache(None)
def skew_params(sweep_deg,delta_um,radius):
    phi=math.radians(sweep_deg)
    H=abs(delta_um)/1000
    # m = sqrt(1-s^2) * turn bisector + s * K.
    # alpha is the central angle of either tilted arc, and
    # delta_z = 2 * radius * s * tan(alpha/2) is monotone in s.
    c=math.cos(phi/2)
    lo,hi=0.,.5
    for _ in range(54):
        s=(lo+hi)*.5
        alpha=math.acos(c*math.sqrt(1-s*s))
        if 2*radius*s*math.tan(alpha/2)<H:
            lo=s
        else:
            hi=s
    # Equivalent setback radius expresses the XY chord displacement,
    # not the projected instantaneous radius of the tilted arcs.
    radius_xy=radius*math.tan(alpha/2)*(1+math.sqrt(1-s*s)/c)/math.tan(phi/2)
    return radius_xy,math.copysign(s,delta_um)


def endpoints(p):
    return (*p['primitives'][0]['p0'],p['z_mm']),(*p['primitives'][-1]['p1'],p['z_mm'])


@dataclass(slots=True)
class Window:
    rid:int
    lo:int
    turn:int
    hi:int
    start:tuple
    end:tuple
    corner:tuple
    d:tuple
    e:tuple
    left:float
    right:float
    old_length:float
    turn_deg:float
    setback_factor:float
    sideways:tuple

    @classmethod
    def from_parts(cls,r,lo,i,hi):
        ps=r['parts']
        a,p,b=ps[i]['primitives']
        d=unit((*sub2(a['p1'],a['p0']),0.))
        e=unit((*sub2(b['p1'],b['p0']),0.))
        theta=abs(p['sweep'])
        require(0<theta<=HALF+1.e-9 and abs(dot(d,e)-math.cos(theta))<1e-8,'turn')
        if abs(theta-HALF)<1.e-10:
            angle,factor,j=90,1.,e
        else:
            angle,factor=math.degrees(theta),math.tan(theta/2)
            j=unit(add(e,-dot(d,e),d))
        corner=add((*p['p0'],0.),R*factor,d)
        u=(*ps[lo]['start'],ps[lo]['z0']) if lo<i else endpoints(ps[i])[0]
        v=(*ps[hi]['end'],ps[hi]['z1']) if hi>i else endpoints(ps[i])[1]
        left=dot(sub(corner,u),d)
        right=dot(sub(v,corner),e)
        return cls(r['route_id'],lo,i,hi,u,v,corner,d,e,left,right,sum(length(x) for x in ps[lo:hi+1]),angle,factor,j)

    def make(self,alpha_deg,sweep_deg,radius=R):
        d,e=self.d,self.e
        dz=round(1000*(self.end[2]-self.start[2]))
        reff,s=skew_params(sweep_deg,dz,radius)
        setback=reff*self.setback_factor
        if setback>min(self.left,self.right)-.025 or reff<R-1e-10:
            return None
        alpha=math.radians(alpha_deg)
        beta=math.radians(alpha_deg+sweep_deg)
        p=add(self.start,self.left-setback,d)
        out=[dict(kind='line3',start=self.start,end=p)]
        v=tangent(d,self.sideways,alpha)
        w=tangent(d,self.sideways,beta)
        m=add(scale(tangent(d,self.sideways,(alpha+beta)/2),math.sqrt(1-s*s)),s,K)
        if alpha_deg>0:
            out.append(arc_data(p,d,v,reff,'planar_arc'))
        out.append(arc_data(out[-1]['end'],v,m,radius,'inclined_arc'))
        out.append(arc_data(out[-1]['end'],m,w,radius,'inclined_arc'))
        if alpha_deg+sweep_deg<self.turn_deg-1e-8:
            out.append(arc_data(out[-1]['end'],w,e,reff,'planar_arc'))
        out.append(dict(kind='line3',start=out[-1]['end'],end=self.end))
        require(math.dist(out[-1]['start'], add(self.end,setback-self.right,e))<1e-7,'biarc closure')
        return out


def sub2(a,b):
    return a[0]-b[0],a[1]-b[1]


def windows(r,minimum=2,maximum=5):
    ps=r['parts']
    for i,p in enumerate(ps):
        if ''.join(e['kind'][0] for e in p.get('primitives',[]))!='lal':continue
        for k in range(maximum,minimum-1,-1):
            for a in range(k+1):
                lo=i-2*a+1 if a else i
                hi=i+2*(k-a)-1 if k>a else i
                if lo<0 or hi>=len(ps):continue
                if any(any(x['kind']=='arc' for x in f.get('primitives',[]))
                       for f in ps[lo:i]+ps[i+1:hi+1]):continue
                win=Window.from_parts(r,lo,i,hi)
                if 0<abs(win.end[2]-win.start[2])<.450000001:
                    yield win


def spatial_pieces(prims,tag):
    for j,x in enumerate(prims):
        p,q=tuple(x['start']),tuple(x['end'])
        # Every inclined arc moves monotonically in Z, between exact
        # grid (or half-grid) endpoint heights. Subdivisions inherit bounds.
        hp,hq=round(2000*p[2]),round(2000*q[2])
        require(abs(2000*p[2]-hp)<1e-6 and abs(2000*q[2]-hq)<1e-6,'height')
        t=(*tag,j,x['kind'])
        if x['kind']=='line3':
            yield Piece(t,Span(p,q),min(hp,hq),max(hp,hq));continue
        s=Span(p,q,tuple(x['center']),x['radius_mm'],x['sweep_rad'])
        stack=[s]
        while stack:
            a=stack.pop()
            if a.angle>math.pi/15:
                stack.extend(reversed(a.split()))
            else:yield Piece(t,a,min(hp,hq),max(hp,hq))


def bounds(part):
    a,b=part.arc.p,part.arc.q
    pad=part.arc.sag()+GUARD
    return min(a[0],b[0])-pad,min(a[1],b[1])-pad,max(a[0],b[0])+pad,max(a[1],b[1])+pad


class Index:
    def __init__(self,parts):
        self.parts=list(parts)
        self.rid=np.array([p.tag[0] for p in self.parts])
        self.lo=np.array([p.lo for p in self.parts])
        self.hi=np.array([p.hi for p in self.parts])
        self.box=np.array([bounds(p) for p in self.parts])
        self.tree=shapely.STRtree(shapely.box(*self.box.T))
        self.counts=Counter()

    def clashes(self,items,margin=.062):
        # Test stricter than .05 for every transition-inclusive pair.
        if not items:return False
        box=np.array([bounds(p) for p in items])+np.array([-.08,-.08,.08,.08])
        a,b=self.tree.query(shapely.box(*box.T))
        same_item=self.rid[b]==items[0].tag[0]
        lo=np.array([p.lo for p in items])[a]
        hi=np.array([p.hi for p in items])[a]
        both=(lo==hi)&(self.lo[b]==self.hi[b])
        close=np.maximum(lo-self.hi[b],self.lo[b]-hi)<np.where(both,100,round(margin*2000))
        for i,j in zip(a[close&~same_item].tolist(),b[close&~same_item].tolist()):
            x,y=items[i],self.parts[j]
            flat=x.lo==x.hi==y.lo==y.hi
            if compare(x.arc,y.arc,.08 if flat else margin,self.counts):
                return True
        return False
