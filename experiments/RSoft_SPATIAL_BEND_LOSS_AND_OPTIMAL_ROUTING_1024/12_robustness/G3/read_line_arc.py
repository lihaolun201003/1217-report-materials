"""Portable reader for SP3D.line_arc.v1 (mm). Python 3.10+ standard library.
This does not confer legacy G3, separation, optical or manufacturing approval.
Example: python read_line_arc.py Z1778_line_arc.json.gz --route 741 --s-mm 5.
"""
import argparse,bisect,csv,gzip,json,math,re
from pathlib import Path

def check(value,*context):
    if not value:raise ValueError(*context)
def sub(x,y):return [a-b for a,b in zip(x,y,strict=True)]
def plus(x,y):return [a+b for a,b in zip(x,y,strict=True)]
def scale(x,b):return [a*b for a in x]
def dot(x,y):return math.fsum(a*b for a,b in zip(x,y,strict=True))
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def norm(x):return math.hypot(*x)
def v3(p):
    check(type(p)==list and len(p)==3 and all(type(q) in (int,float) and math.isfinite(q) for q in p),'not a finite 3-vector',p)
    return p

def parameter(c):
    """Return L (mm), p(s), tangent(s), interior axis extrema for one primitive."""
    a=v3(c['start']);b=v3(c['end'])
    chord=sub(b,a);length=norm(chord)
    check(length>1.e-10,'degenerate chord')
    if c['type']=='L':
        t=scale(chord,1./length)
        return length,lambda s:plus(a,scale(t,s)),lambda s:t,[]
    check(c['type']=='A','unknown primitive',c['type'])
    o=v3(c['center']);axis=v3(c['normal']);r=c['R'];theta=c['radians']
    check(math.isfinite(r) and math.isfinite(theta) and r>=15.-1.e-7 and 0<theta<2*math.pi,'invalid arc',c)
    u=scale(sub(a,o),1./r)
    t=cross(axis,u)
    check(abs(norm(axis)-1.)<1.e-7 and abs(norm(u)-1.)<1.e-7 and abs(dot(axis,u))<1.e-7,'invalid arc frame',c)
    def point(s):return plus(o,plus(scale(u,r*math.cos(s/r)),scale(t,r*math.sin(s/r))))
    def tangent(s):return plus(scale(u,-math.sin(s/r)),scale(t,math.cos(s/r)))
    ext=[]
    for i in range(3):
        if abs(u[i])+abs(t[i])<1.e-15:continue
        angle=math.atan2(t[i],u[i])%math.pi
        for phi in (angle,angle+math.pi):
            if 0.<phi<theta:ext.append(phi*r)
    return r*theta,point,tangent,ext

class Curve:
    def __init__(self,r):
        self.id=r['route_id'];self.stations=[0.]
        self.items=[];self.lifts=0
        pos=tan=None;dist=kink=0.;levels=set()
        rmin=math.inf
        for pi,p in enumerate(r['parts']):
            check(p['origin'] in ('flat','transition','through_ramp','long_ramp','skew_turn') and p['curves'],'unknown or empty part',self.id)
            self.lifts+=p['origin']!='flat'
            for ci,c in enumerate(p['curves']):
                L,point,tangent,ext=parameter(c)
                if c['type']=='A':rmin=min(rmin,c['R'])
                d=math.dist(point(L),c['end'])
                if pos is not None:
                    d=max(d,math.dist(pos,point(0.)))
                    kink=max(kink,math.dist(tan,tangent(0.)))
                dist=max(d,dist)
                check(dist<1.e-6 and kink<1.e-6,'join or endpoint error',self.id,pi,ci,dist,kink)
                for s in [0.,*ext,L]:
                    x,y,z=point(s)
                    check(-1e-6<=x<=150.000001 and -1e-6<=y<=150.000001 and -.325001<=z<=.625001,'out of bounds',self.id,x,y,z)
                    if p['origin']=='flat':
                        level=round((z+.325)/.05)
                        check(0<=level<20 and abs(z-(-.325+level*.05))<1.e-7 and abs(tangent(s)[2])<1.e-7,'flat level',self.id,z)
                        levels.add(level)
                self.items.append((pi,ci,c['type'],point,tangent))
                self.stations.append(self.stations[-1]+L)
                pos,tan=point(L),tangent(L)
        check(self.items,'empty route')
        self.length=self.stations[-1]
        self.rmin=rmin;self.levels=levels
        self.max_dist=dist;self.max_kink=kink
    def at(self,s):
        check(0<=s<=self.length and math.isfinite(s),'arclength out of range',s,self.length)
        k=min(len(self.items)-1,bisect.bisect_right(self.stations,s)-1)
        pi,ci,kind,p,t=self.items[k]
        x=s-self.stations[k]
        return dict(route_id=self.id,part=pi,curve=ci,kind=kind,s_mm=s,point_mm=p(x),tangent=t(x))

def read(file):
    file=Path(file)
    with (gzip.open if file.suffix=='.gz' else open)(file,'rt',encoding='utf-8-sig') as f:body=json.load(f)
    check(body['unit']=='mm' and body['schema']=='SP3D.line_arc.v1','schema or units')
    check(re.fullmatch('[0-9a-f]{64}',body['source_sha']),'source digest')
    check([r['route_id'] for r in body['routes']]==list(range(1,1025)),'incomplete or unsorted board')
    return body

def audit(body,pinfile=None):
    pins={}
    if pinfile:
        with Path(pinfile).open(encoding='utf-8-sig',newline='') as fp:
            for row in csv.DictReader(fp):
                key=row['endpoint']
                check(key not in pins,'duplicate pin')
                pins[key]=(row['role'],int(row['route_id']),json.loads(row['point_mm']),json.loads(row['inward']))
        check(len(pins)==2048,'missing pins')
    ports=set();out=[];levels=set();max_d=max_t=0.
    for r in body['routes']:
        check(re.fullmatch('[0-9a-f]{64}',r['digest']),'bad digest')
        obj=Curve(r)
        for name,pos,factor in [('source',0.,1.),('target',obj.length,-1.)]:
            key=r[name];check(key not in ports,'repeated endpoint',key);ports.add(key)
            if pins:
                role,i,x,t=pins[key];eval0=obj.at(pos)
                check(role==name and i==obj.id,'mapping mismatch',key)
                max_d=max(max_d,math.dist(eval0['point_mm'],x));max_t=max(max_t,math.dist(eval0['tangent'],scale(t,factor)))
                check(max_d<1e-6 and max_t<1e-6,'terminal pose changed',key,max_d,max_t)
        out.append(dict(id=obj.id,channel_digest=r['digest'],length_mm=obj.length,lifts=obj.lifts,
           pieces=len(obj.items),r_min_mm=obj.rmin,position_error_mm=obj.max_dist,tangent_error=obj.max_kink))
        levels.update(obj.levels)
    return out,dict(board=body['board'],channels=len(out),unique_endpoints=len(ports),pin_test=bool(pins),
        terminal_position_error_mm=max_d if pins else None,terminal_tangent_error=max_t if pins else None,levels_used=len(levels),
        lifts=sum(r['lifts'] for r in out),physical_mm=math.fsum(r['length_mm'] for r in out),min_radius_mm=min(r['r_min_mm'] for r in out),
        n_curves=sum(r['pieces'] for r in out),max_closure_mm=max(r['position_error_mm'] for r in out),max_kink=max(r['tangent_error'] for r in out))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('board',type=Path)
    p.add_argument('--pins',type=Path,default=Path(__file__).with_name('ports.csv'))
    p.add_argument('--route',type=int)
    p.add_argument('--s-mm',type=float,default=0.)
    arg=p.parse_args()
    a=read(arg.board)
    print(json.dumps(audit(a,arg.pins)[1],indent=2))
    if arg.route:
        check(1<=arg.route<=1024,'channel number')
        print(json.dumps(Curve(a['routes'][arg.route-1]).at(arg.s_mm),indent=2))

