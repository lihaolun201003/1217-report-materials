"""Deterministic XY catalogue. All positions are in mm; all turns have R=15."""
from math import atan2, sin, cos, hypot, dist, sqrt, pi
from pathlib import Path
from random import Random
import sys, json
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'zero_crossing_1024'))
from paths import simple, existing, length, line, index, split, AUDIT
R=15
INWARD={'N':(0,-1),'S':(0,1),'W':(1,0),'E':(-1,0)}
ROUTES={r['route_id']:r for r in json.loads((AUDIT/'G4/routes_l3d.json').read_text(encoding='utf-8-sig'))['routes']}

def tangent(r,h0,h1):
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
        path.append(dict(kind='arc',p0=p,p1=[x,y],center=[cx,cy],radius=15.,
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

def variant(i,num,mode):
    r=ROUTES[i]
    if mode.startswith("cold"):
        from bootstrap_xy import choose
        if num==0:return choose(i,int(mode[4:]))
        mode='ortho' if mode=='cold5' else 'tangent'
    if num==0:return simple(r,Random(10000+i).uniform(.10,.90))
    rnd=Random(i*1000+num+40730)
    if r['relation']=='same':
        # Both entry straights change length together to preserve closure.
        h=rnd.uniform(2.2,9) if num%2 else rnd.uniform(6,29)
        return tangent(r,h,h)
    if mode=='ortho' or (r['relation']=='opposite' and num%4==0):
        return simple(r,rnd.uniform(0,1))
    h0,h1=(rnd.uniform(5.5,13.5) for _ in range(2))
    if num%3==0:h0,h1=(rnd.uniform(9,38) for _ in range(2))
    if r['relation']=='adjacent':
        a,b=existing(r)[0]['p0'],existing(r)[-1]['p1']
        dx,dy=INWARD[r['source_side']]
        f=dx*(b[0]-a[0])+dy*(b[1]-a[1])
        t=abs(dx*(b[1]-a[1])-dy*(b[0]-a[0]))
        h0=min(h0,(f-15)*rnd.uniform(.6,.97))
        h1=min(h1,(t-15)*rnd.uniform(.6,.97))
    return tangent(r,h0,h1)

def write_line(f,p):
    print(int(p['kind']=='arc'),length(p),*p['p0'],*p['p1'],*p.get('center',[0,0]),
          p.get('radius',0),p.get('start_angle',0),p.get('sweep',0),file=f)

def bank(path,mode,n):
    if mode not in ('ortho','tangent') and not mode.startswith('cold'):raise ValueError(mode)
    with path.open('w') as f:
        for i in range(1,1025):
            k=0 if ((mode=='ortho' and ROUTES[i]['relation']=='adjacent') or
                    (ROUTES[i]['relation']=='opposite' and len(variant(i,0,mode))==1)) else n
            print(i,k+1,file=f)
            for j in range(k+1):
                ps=variant(i,j,mode)
                print(len(ps),file=f)
                for p in ps:write_line(f,p)

def decode(folder,mode):
    schedule=folder/'schedule.txt'
    choice=folder/'choices.txt'
    selected={i:0 for i in range(1,1025)}
    if choice.is_file():
        selected=dict(tuple(map(int,l.split())) for l in choice.read_text().splitlines())
        assert set(selected)==set(ROUTES)
    by={}
    for row in schedule.read_text().splitlines():
        i,*m=row.split();i=int(i)
        assert i not in by and len(m)%3==0
        jumps=[(int(k),float(s),int(z)) for k,s,z in zip(m[::3],m[1::3],m[2::3])]
        by[i]=split(variant(i,selected[i],mode),index(ROUTES[i]['start_z_mm']),jumps)
    assert set(by)==set(ROUTES)
    return by

if __name__=='__main__':
    op,mode,name,*rest=sys.argv[1:]
    out=Path(name).resolve()
    if op=='bank':bank(out,mode,int(rest[0]))
    elif op=='check':
        parts=decode(out,mode)
        if mode=='tangent' or (mode.startswith('cold') and mode!='cold5'):
            import tangent_check as tc
            report=tc.export_and_check(parts,out)
        elif '--g3' in rest:
            import export_check as ec
            import certify,optics
            doc=ec.export(parts,out)
            cert=certify.certify(doc['routes'])
            cert.update(geometry_sha256=optics.sha(out/'routes_l3d.json'),rules_sha256=optics.sha(out/'process_rules.json'))
            ec.save(out/'clearance.json',cert)
            assert cert['clearance_pass']
            assert optics.replay(out)['events']==0
            report=ec.check(out,full='--full' in rest)
        else:
            import extended_check as ec
            report=ec.export_and_check(parts,out,full='--full' in rest)
        print(out.name,report['zero_crossing_pass'],report.get('counts'),flush=True)
        if not report['zero_crossing_pass']:sys.exit(1)
    else:raise ValueError(op)
