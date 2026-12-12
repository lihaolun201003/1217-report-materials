"""Circular end caps and a genuinely inclined bridge of lines and circular turns."""
import math,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
PROJECT=HERE.parent
sys.path.insert(0,str(PROJECT/'support/elegant_3d_1024/spatial'))
import audit as au
import skew as g
from skew import add,sub,unit,dot,cross,scale,require,arc_data,read,write,sha
R=15.
MIN_SLOPE=.0005
EPS=1e-7


def through_spans(rid,i,seq):
    for k,p in enumerate(seq):
        tag=(rid,i,k,p['kind'])
        a,b=p['start'],p['end']
        span=g.Span(a,b) if p['kind']=='line3' else g.Span(a,b,p['center'],p['radius_mm'],p['sweep_rad'])
        pending=[span]
        while pending:
            s=pending.pop()
            if s.angle>math.pi/15:pending.extend(reversed(s.split()))
            else:
                low,high=sorted([s.p[2],s.q[2]])
                yield g.Piece(tag,s,math.floor(2000*low),math.ceil(2000*high))


def vertical_profile(D,H,z1,z2):
    # z_i is excess over the height of the R15 entry into the central slope.
    tail=H-z1-z2
    if tail<=0:return
    lo=0.;hi=.2
    for _ in range(44):
        m=(lo+hi)*.5
        c=1/math.sqrt(1+m*m);s=m*c
        a,b=c-z1/30,c-z2/30
        run1=R*(2*math.sqrt(1-a*a)-s)
        run2=R*(2*math.sqrt(1-b*b)-s)
        height=30*(1-c)+m*(D-run1-run2)
        if height<tail:lo=m
        else:hi=m
    inner=m*(D-run1-run2)
    if m<MIN_SLOPE or abs(height-tail)>1e-9 or inner+1e-10<max(.05,.25*H):return
    return c,s,math.acos(a),math.acos(b),run1,run2,inner


class Bridge:
    def __init__(self,r,i,j):
        ps=r['parts']
        first,last=ps[i],ps[j]
        self.rid,self.i,self.j=r['route_id'],i,j
        self.a=(*first['start'],first['z0'])
        self.b=(*last['end'],last['z1'])
        self.d=unit((*first['direction'],0.))
        self.e=unit((*last['direction'],0.))
        self.sign=1 if self.b[2]>self.a[2] else -1
        self.H=abs(self.b[2]-self.a[2])
        self.H1=abs(first['z1']-first['z0'])
        self.H2=abs(last['z1']-last['z0'])
        self.length=sum(map(g.length,ps[i:j+1]))
        self.turn=2*(math.acos(1-self.H1/30)+math.acos(1-self.H2/30))
        self.steps=[]
        self.lines=[math.dist(first['start'],first['end'])]
        self.turns=[]
        for f in ps[i+1:j]:
            for x in f['primitives']:
                if x['kind']=='line':
                    self.lines[-1]+=math.dist(x['p0'],x['p1'])
                else:
                    sweep=x['sweep']
                    sig=1 if sweep>0 else -1
                    t=x['start_angle']+sweep
                    end=(-sig*math.sin(t),sig*math.cos(t),0.)
                    q=math.tan(abs(sweep)/2)
                    self.turns.append((end,q,x['radius']))
                    self.lines.append(0.)
                    self.turn+=abs(sweep)
        self.lines[-1]+=math.dist(last['start'],last['end'])
        self.D=sum(self.lines)+2*sum(q*r for e,q,r in self.turns)
        self.via=sum(self.lines[1:-1]) if self.turns else 0.
        self.span=sum(g.length(x) for x in ps[i+1:j])

    def make(self,z1,z2,rxy=None,params=None):
        if params is None:params=vertical_profile(self.D,self.H,z1,z2)
        if not params:return
        c,s,A,B,run1,run2,inner=params
        def tangent(v,c,s):return add(scale(v,c),self.sign*s,g.K)
        lengths=self.lines[:]
        lengths[0]-=run1
        lengths[-1]-=run2
        if rxy is not None:
            if len(self.turns)!=1:return
            e,q,old=self.turns[0]
            lengths[0]-=q*(rxy-old)
            lengths[-1]-=q*(rxy-old)
        if min(lengths)<-1e-7 or min(lengths[0],lengths[-1])<.025:return
        if len(lengths)>2 and any(1e-7<k<.01 for k in lengths[1:-1]):return
        out=[]
        def pos():return out[-1]['end'] if out else self.a
        def arc(t0,t1,r=R,tag='vertical_arc'):
            out.append(arc_data(pos(),t0,t1,r,tag))
        t=tangent(self.d,c,s)
        if z1>0:
            peak=tangent(self.d,math.cos(A),math.sin(A))
            arc(self.d,peak);arc(peak,t)
        else:arc(self.d,t)
        for k,L in enumerate(lengths):
            if L>1e-7:out.append(dict(kind='line3',start=pos(),end=add(pos(),L/c,t)))
            if k<len(self.turns):
                e,q,rr=self.turns[k]
                u=tangent(e,c,s)
                gamma=math.atan2(math.hypot(*cross(t,u)),dot(t,u))
                radius=(rxy or rr)*q/(c*math.tan(gamma/2))
                if radius<15-1e-8:return
                arc(t,u,max(15.,radius),'tilted_arc');t=u
        if z2>0:
            peak=tangent(self.e,math.cos(B),math.sin(B))
            arc(t,peak);arc(peak,self.e)
        else:arc(t,self.e)
        if math.dist(pos(),self.b)>1e-7:return
        length=sum(map(g.length,out))
        turn=sum(x.get('sweep_rad',0.) for x in out)
        if length>self.length+1e-9 or turn>self.turn+1e-10:return
        return dict(route_id=self.rid,first=self.i,last=self.j,original_span_mm=self.span,
                    corner_count=len(self.turns),old_height_1=self.H1,old_height_2=self.H2,
                    height_mm=self.H,bridge_height_mm=inner,bridge_slope=s/c,
                    peaks=int(z1>0)+int(z2>0),cap_excess_mm=[z1,z2],setback_radius_mm=rxy,
                    length_saved_mm=self.length-length,turn_saved_rad=self.turn-turn,pieces=out)


def windows(r):
    ps=r['parts']
    for i,x in enumerate(ps):
        if x['kind']!='transition':continue
        j=i+1
        while j<len(ps) and ps[j]['kind']=='flat':j+=1
        if j==len(ps) or ps[j]['kind']!='transition' or j==i+1:continue
        y=ps[j]
        if (x['z1']-x['z0'])*(y['z1']-y['z0'])<=0:continue
        if abs(x['z0']-y['z1'])>.450000001:continue
        yield Bridge(r,i,j)
