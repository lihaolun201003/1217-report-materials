"""Allow the incoming and outgoing legs to have different inclinations."""
from kernel import *


def shape(w,h1,h2,r):
    if len(w.turns)!=1:return
    end,q,orig=w.turns[0]
    a,b=w.lines[0]+orig*q,w.lines[1]+orig*q
    lo=0.;hi=.2/max(1,r)
    for k in range(36):
        m=(lo+hi)/2
        n=r*m
        c=1/math.sqrt(1+m*m);d=1/math.sqrt(1+n*n)
        x,y=c-h1/30,d-h2/30
        u=R*(2*math.sqrt(1-x*x)-m*c)
        v=R*(2*math.sqrt(1-y*y)-n*d)
        span=m*(a-u)+n*(b-v)
        actual=span+R*(2-c-d)+h1+h2
        if actual<w.H:lo=m
        else:hi=m
    if abs(actual-w.H)>1.e-8 or min(m,n)<MIN_SLOPE or span<max(.05,w.H/4):return
    if min(a-u,b-v)<=0:return
    ti=add(scale(w.d,c),m*c*w.sign,g.K)
    to=add(scale(w.e,d),n*d*w.sign,g.K)
    gamma=math.atan2(math.hypot(*cross(ti,to)),dot(ti,to))
    return a-u,b-v,u,v,m,n,ti,to,c,d,math.acos(x),math.acos(y),gamma,span


def make(w,a,b,ratio,radius,params=None):
    p=params or shape(w,a,b,ratio)
    if not p:return
    L,U,u,v,m,n,ti,to,c,d,A,B,gamma,span=p
    end,q,original=w.turns[0]
    tan=math.tan(gamma/2)
    rr=max(15.,(radius or original)*q/tan/max(c,d))
    lam=rr*tan
    s=L/c-lam;t=U/d-lam
    if min(s*c,t*d)<.025:return
    seq=[]
    def pos():return seq[-1]['end'] if seq else w.a
    def arc(v,z,r=R,kind='vertical_arc'):seq.append(arc_data(pos(),v,z,r,kind))
    def line(v,L):seq.append(dict(kind='line3',start=pos(),end=add(pos(),L,v)))
    if a:
        peak=add(scale(w.d,math.cos(A)),w.sign*math.sin(A),g.K)
        arc(w.d,peak);arc(peak,ti)
    else:arc(w.d,ti)
    line(ti,s);arc(ti,to,rr,'tilted_arc');line(to,t)
    if b:
        peak=add(scale(w.e,math.cos(B)),w.sign*math.sin(B),g.K)
        arc(to,peak);arc(peak,w.e)
    else:arc(to,w.e)
    length=sum(map(g.length,seq))
    turn=sum(x.get('sweep_rad',0) for x in seq)
    if math.dist(pos(),w.b)>1e-7 or length>w.length+1e-9 or turn>w.turn+1e-10:return
    return dict(route_id=w.rid,first=w.i,last=w.j,original_span_mm=w.span,corner_count=1,
                old_height_1=w.H1,old_height_2=w.H2,height_mm=w.H,bridge_height_mm=span,
                bridge_slope=min(m,n),incoming_slope=m,outgoing_slope=n,ratio=ratio,
                peaks=int(a>0)+int(b>0),cap_excess_mm=[a,b],setback_radius_mm=radius,
                length_saved_mm=w.length-length,turn_saved_rad=w.turn-turn,pieces=seq)


def fallback(index,w,step,radii,counts,max_peaks,gates,ratios):
    if len(w.turns)!=1:return
    left=[(s,z) for s,z,r in gates(index,w.a,w.d,w.lines[0]) if r!=w.rid]
    right=[(s,z) for s,z,r in gates(index,w.b,scale(w.e,-1),w.lines[1]) if r!=w.rid]
    limit=max(.05,.25*w.H)
    slots=[]
    for i in range(0,round(1000*w.H),step):
        for j in range(0,round(1000*w.H)-i,step):
            if w.H-(i+j)/1000<=limit:break
            if int(i>0)+int(j>0)<=max_peaks:slots.append((i/1000,j/1000))
    slots.sort(key=lambda x:(int(min(x)>0),sum(x)))
    for a,b in slots:
        for ratio in ratios:
            p=shape(w,a,b,ratio)
            if not p:continue
            _,q,orig=w.turns[0]
            L,U,u,v,m,n,ti,to,c,d,A,B,gamma,span=p
            h0=w.a[2]+w.sign*(a+R*(1-c))
            h1=w.b[2]-w.sign*(b+R*(1-d))
            for radius in [None]+radii:
                lam=max(15*math.tan(gamma/2),(radius or orig)*q/max(c,d))
                if (any(u<l<L+u-c*lam and abs(z-h0-w.sign*m*(l-u))<.05-EPS for l,z in left) or
                    any(v<l<U+v-d*lam and abs(z-h1+w.sign*n*(l-v))<.05-EPS for l,z in right)):
                    counts['asymmetric_culling']+=1
                    continue
                candidate=make(w,a,b,ratio,radius,p)
                if not candidate:continue
                counts['asymmetric_tests']+=1
                if not index.clashes(list(through_spans(w.rid,w.i,candidate['pieces'])),margin=.05):
                    counts['asymmetric_success']+=1
                    return candidate
