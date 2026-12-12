"""Common tangents adapted from elegant_3d_1024/curves.py, with no file-level inputs."""
from math import atan2, sin, cos, dist, sqrt, pi, hypot
from paths import line, simple
R=15
INWARD={'N':(0,-1),'S':(0,1),'W':(1,0),'E':(-1,0)}
def tangent(r,h0,h1,radius=15.):
    R=radius
    start=r['parts'][0]['primitives'][0]['p0']
    end=r['parts'][-1]['primitives'][-1]['p1']
    dx,dy=INWARD[r['source_side']]
    x,y=start
    f=dx*(end[0]-x)+dy*(end[1]-y)
    t=dx*(end[1]-y)-dy*(end[0]-x)
    sig=1 if t>0 else -1
    path=[]
    def straight(w):
        nonlocal x,y
        if w<1e-7:raise ValueError(w)
        p=x,y
        x,y=x+w*dx,y+w*dy
        path.append(line(p,(x,y)))
    def arc(sweep):
        nonlocal x,y,dx,dy
        side=1 if sweep>0 else -1
        cx,cy=x-side*R*dy,y+side*R*dx
        angle=atan2(y-cy,x-cx)
        dx,dy=cos(sweep)*dx-sin(sweep)*dy,sin(sweep)*dx+cos(sweep)*dy
        p=[x,y]
        x,y=cx+side*R*dy,cy-side*R*dx
        path.append(dict(kind='arc',p0=p,p1=[x,y],center=[cx,cy],radius=R,
                         start_angle=angle,sweep=sweep,layer=0))
    if r['relation']=='same':
        straight(h0);arc(sig*pi/2);straight(abs(t)-2*R);arc(sig*pi/2);straight(h0)
    elif r['relation']=='opposite':
        if abs(t)<1e-8:return [line(start,end)]
        a=f-h0-h1
        b=abs(t)-2*R
        w=sqrt(a*a+b*b-4*R*R)
        theta=atan2(b,a)+atan2(2*R,w)
        straight(h0);arc(sig*theta);straight(w);arc(-sig*theta);straight(h1)
    else:
        a=f-h0-R
        b=abs(t)-h1-R
        if min(a,b)<.1:return simple(r)
        theta=atan2(b,a)
        straight(h0);arc(sig*theta);straight(hypot(a,b));arc(sig*(pi/2-theta));straight(h1)
    if dist([x,y],end)>1e-7:raise ValueError((r['route_id'],x,y,end))
    return path
