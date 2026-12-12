"""Local endpoint test only. Does not place any of the 809 missing middle sections."""
import sys
sys.dont_write_bytecode=True
import argparse
from collections import defaultdict
from pathlib import Path
import json
import math
from direct import IN, HERE, OUT, REPORT, a, ports, read, require, sha

LEAD=.25
RESULT=HERE/'fan_validation.json'


def fan(r,k,z):
    """Orient both ends inward for the local clearance test."""
    p=ports(r)[k]
    d=IN[r['source_side' if k==0 else 'target_side']]
    h=r['start_z_mm']
    theta=math.acos(1-abs(z-h)/30)
    start=[u+LEAD*v for u,v in zip(p,d)]
    end=[u+30*math.sin(theta)*v for u,v in zip(start,d)]
    line=dict(kind='line',p0=p,p1=start)
    p0=dict(kind='flat',z_mm=h,primitives=[line])
    p1=dict(kind='transition',z0=h,z1=z,radius_mm=15.,start=start,end=end,direction=d,length_mm=30*theta)
    spans=list(a.expand(dict(route_id=r['route_id'],parts=[p0,p1])))
    last,tangent=(*p,h),(*d,0.)
    for s in spans:
        begin,finish,_=a.validate_piece(s)
        require(math.dist(last,s.arc.p)<1e-7 and math.dist(tangent,begin)<1e-7,'junction')
        require(all(-1e-7<=x<=150+1e-7 for x in s.arc.q[:2]),'board')
        last,tangent=s.arc.q,finish
    require(math.dist(tangent,(*d,0.))<1e-7 and math.dist(last,(*end,z))<1e-7,'final pose')
    return spans


def test():
    require(read(REPORT)['board_sha256']==sha(OUT),'direct reference')
    direct=read(OUT)['routes']
    ids={r['route_id'] for r in direct}
    other=[r for r in read(a.BASEFILE)['routes'] if r['route_id'] not in ids]
    require(len(other)==809,'complement')
    fixed=[s for r in direct for s in a.expand(r)]
    index=a.Index(fixed)
    selected=[]
    tested=0
    heights={}
    ends=defaultdict(list)
    for r in other:
        h=r['start_z_mm']
        require(h==r['end_z_mm'],'height')
        allowed=[z for z in sorted(a.LEVELS) if 1e-7<abs(h-z)<=.4500001]
        heights[str(h)]=allowed
        for k in (0,-1):
            pos=tuple(round(x*1000) for x in ports(r)[k])
            ends[pos].append(h)
            for z in allowed:
                spans=fan(r,k,z)
                require(not index.clashes(spans,margin=.05),('blocked',r['route_id'],k,z))
                tested+=1
                if z==(-.025 if h==.025 else .575):
                    selected.extend(spans)
    require(len(selected)==3*1618,'coverage')
    clearance=a.clearance(fixed+selected)
    require(clearance['pass_'],clearance)
    require(all(len(set(v))==len(v) for v in ends.values()),'duplicate port')
    return dict(scope='Local fan segments only. No connection between opposite ends of each unfinished route.',
                direct_sha256=sha(OUT),kernel_sha256=sha(Path(a.__file__)),
                remaining_routes=809,unused_ports=1618,shared_xy_pairs=sum(len(v)==2 for v in ends.values()),
                straight_lead_mm=LEAD,vertical_arc_radius_mm=15,allowed_levels_mm=heights,
                individual_fan_choices_against_215=tested,individual_obstructions=0,
                checks_against_direct=index.counts,
                simultaneous_example_heights_mm={'0.025':-.025,'0.525':.575},
                simultaneous_clearance=clearance)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    verify=parser.parse_args().check
    obj=test()
    if verify:
        require(read(RESULT)==obj,'fan report mismatch')
    else:
        RESULT.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf-8')
    print(obj)
