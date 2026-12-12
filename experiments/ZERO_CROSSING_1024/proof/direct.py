"""Construct 215 simultaneous planar routes for the direct-only relaxation."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from geometry import a, read, sha, require, endpoints

OUT=HERE/'direct.json'
REPORT=HERE/'direct_validation.json'
H=math.pi/2
LEAD=.01
IN={'W':(1,0),'N':(0,-1),'E':(-1,0),'S':(0,1)}


class PathBuilder:
    def __init__(self,p,d):
        self.p=p
        self.heading=math.atan2(d[1],d[0])
        self.ps=[]

    def line(self,length):
        require(length>1e-6,'straight segment')
        x,y=self.p
        q=[x+length*math.cos(self.heading),y+length*math.sin(self.heading)]
        self.ps.append(dict(kind='line',p0=self.p,p1=q))
        self.p=q

    def turn(self,r,theta):
        require(0<abs(theta)<=H,'sweep')
        x,y=self.p
        start=self.heading-math.copysign(H,theta)
        c=[x-r*math.cos(start),y-r*math.sin(start)]
        q=[c[0]+r*math.cos(start+theta),c[1]+r*math.sin(start+theta)]
        self.ps.append(dict(kind='arc',p0=self.p,p1=q,center=c,radius=r,start_angle=start,sweep=theta))
        self.p=q
        self.heading+=theta


def ports(r):
    return (r['parts'][0]['primitives'][0]['p0'],r['parts'][-1]['primitives'][-1]['p1'])


def make_route(r,rank):
    p,q=ports(r)
    dx,dy=IN[r['source_side']]
    du,dv=q[0]-p[0],q[1]-p[1]
    off=dx*dv-dy*du
    flip=1 if off>0 else -1
    path=PathBuilder(p,(dx,dy))
    path.line(LEAD)
    if r['relation']=='same':
        radius=15.005+.085*rank[r['route_id']]
        path.turn(radius,flip*H)
        path.line(abs(off)-2*radius)
        path.turn(radius,flip*H)
    elif r['relation']=='adjacent':
        radius=15.005
        require(abs(abs(off)-dx*du-dy*dv)<1e-7,'not symmetric')
        path.turn(radius,flip*H/2)
        path.line(math.sqrt(2)*(abs(off)-LEAD-radius))
        path.turn(radius,flip*H/2)
    else:
        # Mirror S-bends push opposite-edge paths away from the nested caps.
        radius=18.2
        theta=math.pi/3
        toward=math.copysign(1,dx*(75-p[1])-dy*(75-p[0]))
        path.turn(radius,toward*theta)
        path.turn(radius,-toward*theta)
        remaining=150-2*LEAD-4*radius*math.sin(theta)
        if abs(off)<1e-7:
            path.line(remaining)
        else:
            # Two equal and opposite arcs interpolate the lateral mismatch.
            angle=2*math.atan(abs(off)/remaining)
            inner=(remaining**2+off**2)/(4*abs(off))
            path.turn(inner,flip*angle)
            path.turn(inner,-flip*angle)
        path.turn(radius,-toward*theta)
        path.turn(radius,toward*theta)
    path.line(LEAD)
    require(math.dist(path.p,q)<1e-7,('end',r['route_id'],path.p,q))
    return {**{k:r[k] for k in a.IDENTITY},
            'parts':[dict(kind='flat',z_mm=r['start_z_mm'],primitives=path.ps)]}


def build(ref):
    cert=read(HERE/'certificate.json')
    ids=sorted(cert['z25']['choices'][0]+cert['z525']['choices'][0])
    banks=defaultdict(list)
    for i in ids:
        r=ref[i]
        if r['relation']=='same':
            banks[(r['start_z_mm'],r['source_side'])].append((math.dist(*ports(r)),i))
    rank={i:j for bank in banks.values() for j,(_,i) in enumerate(sorted(bank))}
    require(sorted(map(len,banks.values()))==[20]*4+[32]*4,'U bank dimensions')
    return dict(schema='direct_subset_v1',units='mm',routes=[make_route(ref[i],rank) for i in ids])


def validate(data,ref):
    parts=[]
    pos=tangent=total=0.
    used=set()
    for r in data['routes']:
        i=r['route_id']
        fixed=ref[i]
        require(i not in used and all(r[k]==fixed[k] for k in a.IDENTITY),'identity')
        used.add(i)
        last=endpoints(fixed['parts'][0])[0]
        direction=(*IN[r['source_side']],0.)
        for s in a.expand(r):
            arc=s.arc
            require(s.lo==s.hi and s.lo/2000==r['start_z_mm'],'not direct')
            for v in (arc.p,arc.q):
                require(all(-1.e-7<=t<=150.0000001 for t in v[:2]),'board')
            t0,t1,length=a.validate_piece(s)
            total+=length
            pos=max(pos,math.dist(last,arc.p))
            tangent=max(tangent,math.dist(direction,t0))
            last,direction=arc.q,t1
            parts.append(s)
        q=endpoints(fixed['parts'][-1])[1]
        pos=max(pos,math.dist(last,q))
        tangent=max(tangent,math.dist(direction,tuple(-t for t in (*IN[r['target_side']],0.))))
        require(max(pos,tangent)<1.e-7,('pose',i,pos,tangent))
    require(len(used)==215,'subset count')
    clearance=a.clearance(parts)
    require(clearance['pass_'],clearance)
    return dict(scope='Only 215 planar routes. Remaining 809 routes are absent.',
                routes=215,planar_25_um=sum(ref[i]['start_z_mm']==.025 for i in used),
                planar_525_um=sum(ref[i]['start_z_mm']==.525 for i in used),
                length_mm=total,port_poses=430,max_position_error_mm=pos,
                max_unit_tangent_error=tangent,min_radius_mm=min(s.arc.radius for s in parts if s.arc.center),
                clearance=clearance,base_sha256=sha(a.BASEFILE),kernel_sha256=sha(Path(a.__file__)),
                board_sha256=sha256(json.dumps(data,separators=(',',':'),allow_nan=False).encode()).hexdigest(),
                lifts=0,same_plane_crossings=0)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    verify=parser.parse_args().check
    ref={r['route_id']:r for r in read(a.BASEFILE)['routes']}
    data=build(ref)
    if not verify:
        OUT.write_text(json.dumps(data,separators=(',',':'),allow_nan=False),encoding='utf-8')
    require(data==read(OUT),'subset mismatch')
    result=validate(read(OUT),ref)
    if verify:
        require(read(REPORT)==result,'audit mismatch')
    else:
        REPORT.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(result)
