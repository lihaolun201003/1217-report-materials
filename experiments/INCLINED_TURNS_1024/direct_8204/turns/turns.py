"""Generate matched-window controls and genuine 3D-turn candidates.

The only input board is the supplied routes_spatial.json. No previous solved
layout, reference path library or G4 catalogue is used, even to read ports.
"""
import sys,math,json,time
from pathlib import Path
from collections import Counter,defaultdict

ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'optimize_1024'
sys.path[:0]=[str(P/'merge'),str(P/'finish')]
import merge as mg
from merge import master as M
import catalogue as cat
from catalogue import Frozen,require,read,sha,write,g,rp
from check_finish import convert
from select_moves import exact

CONTROL={'short','ramp','level','corner_short','corner_ramp','straight_bridge'}
FAMILIES={'control':CONTROL,'biarc':CONTROL|{'biarc'},'through':CONTROL|{'turn_bridge'},
          'open':CONTROL|{'turn_bridge','biarc'}}
EPS=1.e-7


def metrics(route,ref):
    return M.profile(route,list(M.expand(route)),ref)


def to_spans(rid,parts):
    return list(M.expand(dict(route_id=rid,parts=parts)))


def local_path(x):
    return to_spans(x['route_id'],x['parts'])


def flat(seq,z):
    prim=[]
    for p in seq:
        a,b=p['start'][:2],p['end'][:2]
        if p['kind']=='line3':
            prim.append(dict(kind='line',p0=a,p1=b))
        else:
            c=p['center'][:2]
            u,v=g.sub2(a,c),g.sub2(b,c)
            sign=u[0]*v[1]-u[1]*v[0]
            prim.append(dict(kind='arc',p0=a,p1=b,center=c,radius=p['radius_mm'],
                          start_angle=math.atan2(u[1],u[0]),sweep=math.copysign(p['sweep_rad'],sign)))
    return dict(kind='flat',z_mm=round(z,6),primitives=prim)


def supports(w,r):
    setback=w.setback_factor*r
    a=g.add(w.start,w.left-setback,w.d)
    b=g.add(w.end,setback-w.right,w.e)
    return a,b,w.left-setback,w.right-setback


def control_corner(index,key,w,radii,grid):
    """A planar fillet plus one long vertical-plane ramp on either straight."""
    tag=key[:2]
    dz=w.end[2]-w.start[2]
    width=math.sqrt(abs(dz)*(60-abs(dz)))
    for r in reversed(radii):
        a,b,left,right=supports(w,r)
        if min(left,right)<.025:continue
        for before in (True,False):
            if (left if before else right)<width+.051:continue
            arc=g.arc_data(g.add(a,dz if before else 0,g.K),w.d,w.e,r,'planar_arc')
            background=[arc,rp.line(b,w.end)] if before else [rp.line(w.start,a),arc]
            if index.clashes(list(g.spatial_pieces(background,tag))):continue
            d=w.d if before else w.e
            p,q=(w.start,g.add(a,dz,g.K)) if before else (g.add(b,-dz,g.K),w.end)
            inner0=g.add(p,.025,d);inner1=g.add(q,-.025,d)
            stubs=[rp.line(p,inner0),rp.line(inner1,q)]
            if index.clashes(list(g.spatial_pieces(stubs,tag))):continue
            seq=rp.try_one(index,key,inner0,inner1,d,grid=grid)
            if seq:
                out=[flat([stubs[0]] if before else background+[stubs[0]],w.start[2]),
                     dict(kind='long_ramp',pieces=seq),
                     flat([stubs[1]]+background if before else [stubs[1]],w.end[2])]
                return out


def corner_level(w,r):
    a,b,left,right=supports(w,r)
    if min(left,right)<.025:return None
    return [flat([rp.line(w.start,a),g.arc_data(a,w.d,w.e,r,'planar_arc'),
                  rp.line(b,w.end)],w.start[2])]


def flatten(parts,z):
    seq=[]
    for x in parts:
        if x['kind']=='transition':
            seq.append(dict(kind='line',p0=x['start'],p1=x['end']))
        else:seq.extend(x['primitives'])
    return [dict(kind='flat',z_mm=z,primitives=seq)]


def bridge(r,i,j):
    """Keep the exact horizontal projection, including multiple transitions."""
    ps=r['parts']
    intermediate=flatten(ps[i+1:j],ps[i]['z0'])
    proxy=dict(r,parts=[ps[i],*intermediate,ps[j]])
    w=mg.Bridge(proxy,0,2)
    w.i,w.j=i,j
    w.length=sum(map(g.length,ps[i:j+1]))
    w.turn=sum(2*math.acos(1-abs(x['z1']-x['z0'])/30) if x['kind']=='transition'
               else sum(abs(q.get('sweep',0)) for q in x['primitives']) for x in ps[i:j+1])
    return w


def blocked_strips(index,w,rmax):
    """Necessary condition on every family of positive-slope bridge profiles.

    Unfold the two tangent lines and retain crossings which are on the straight
    parts for *all* permitted slopes, end caps and fillet sizes. At each such
    point 50 micrometres of vertical exclusion are necessary. A greedy lower
    envelope gives a safe infeasibility test independent of the chosen slope.
    """
    if len(w.turns)>1:return False
    if w.H<=.05+1.e-9:return True
    cap=math.sqrt(w.H*(60-w.H))
    if w.turns:
        _,q,old=w.turns[0]
        # gamma <= pi/2, tan(gamma/2) <= q + 0.2 for pitch in [0,atan(.2)].
        # lambda=max(15*tan(gamma/2), r*q/max(c1,c2)), ci>=1/sqrt(1+.2^2).
        setback=max(15*(q+.2),1.021*max(old,rmax)*q)
        limits=(w.lines[0]+q*old-setback,w.lines[-1]+q*old-setback)
    else:limits=(w.D-cap,0)
    events=[]
    for end,(origin,d,max_run) in enumerate([(w.a,w.d,limits[0]),(w.b,g.scale(w.e,-1),limits[1])]):
        if max_run<=cap:continue
        for s,z,rid in mg.gates(index,origin,d,max_run):
            if rid!=w.rid and s>cap:
                events.append((w.D-s if end else s,w.sign*(z-w.a[2])))
    pos=cap;z=0.
    for x,level in sorted(events):
        z+=.0005*(x-pos);pos=x
        if z>level-.05+EPS:z=max(z,level+.05-EPS)
        if z+.0005*(w.D-cap-x)>w.H+EPS:return True
    return False


def regions(r,maximum):
    """Common window domain. Adjacent flat records and variable radii are allowed."""
    found={}
    ps=r['parts']
    for key,n,pose,w in cat.regions(r,maximum):
        found[key]=(pose,w)
    ids=[i for i,p in enumerate(ps) if p['kind']=='transition']
    for h,i in enumerate(ids):
        for j in ids[h+1:h+maximum]:
            a,b=ps[i],ps[j]
            if abs(a['z0']-b['z1'])>.450000001:continue
            key=r['route_id'],i,j
            if key in found:continue
            turns=[k for k in range(i+1,j) for x in ps[k].get('primitives',[]) if x['kind']=='arc']
            w=cat.turn_window(key[0],ps,i,j,turns[0]) if len(turns)==1 else None
            found[key]=(((*a['start'],a['z0']),(*b['end'],b['z1']),g.unit((*a['direction'],0.))),w)
    for key,(pose,w) in sorted(found.items()):
        _,i,j=key
        n=sum(x['kind']=='transition' for x in ps[i:j+1])
        k=sum(y['kind']=='arc' for x in ps[i:j+1] for y in x.get('primitives',[]))
        yield key,n,k,pose,w


def candidates(index,r,key,k,pose,w,settings,counts):
    rid,i,j=key
    ps=r['parts']
    a,b,d=pose
    h=abs(a[2]-b[2])
    direct=ps[i]['kind']==ps[j]['kind']=='transition'
    deep=settings['deep']
    grid=settings['grid']
    radii=[15.,15.1,15.3,15.7,16.,17.,18.,20.,21.,23.] if deep else [15.,15.3,15.7,17.,18.,21.]
    if h<1e-10:
        if w:
            for radius in reversed(radii):
                parts=corner_level(w,radius)
                if parts and not index.clashes(to_spans(rid,parts)):
                    yield 'level',parts
                    break
        if direct:yield 'level',flatten(ps[i:j+1],a[2])
        return
    if k==0:
        seq=rp.try_one(index,key,a,b,d,True,True)
        if seq:yield 'short',convert(dict(family='short',pieces=seq))
        seq=rp.try_one(index,key,a,b,d,grid=grid)
        if seq:yield 'ramp',[dict(kind='long_ramp',pieces=seq)]
    if w is not None:
        limit=min(w.left-.025,w.right-.025,25*w.setback_factor)
        if limit>=15*w.setback_factor-1.e-8:
            unavoidable=[rp.line(w.start,g.add(w.start,w.left-limit,w.d)),
                         rp.line(g.add(w.end,limit-w.right,w.e),w.end)]
            blocked=sum(index.clashes(list(g.spatial_pieces([seg],key[:2]))) for seg in unavoidable)
            if blocked<2:
                for radius in reversed(radii):
                    seq=cat.vertical(w,index,radius,prune=True,return_pieces=True)
                    if seq and sum(map(g.length,seq))<=w.old_length+1e-8:
                        yield 'corner_short',convert(dict(family='corner_short',pieces=seq))
                        break
                parts=control_corner(index,key,w,radii,grid)
                if parts:yield 'corner_ramp',parts
            if not blocked:
                angles=[90,60,45,35,30,24,20,15,12,10,8] if deep else [90,45,30,20,15,10]
                case=cat.propose(index,w,angles,radii,Counter())
                if case:yield 'biarc',[dict(kind='skew_turn',pieces=case['pieces'])]
    if direct:
        w=bridge(r,i,j)
        if blocked_strips(index,w,max(radii)):return
        ratios=[.25,4,.5,2] if not deep else [.125,8.,.25,4.,.5,2.,.75,1.5]
        rs=[x for x in radii if x!=15.]
        case=mg.search(index,w,settings['step'],rs,counts,2)
        if not case and k==1:
            case=mg.bend.fallback(index,w,settings['step'],rs,counts,2,mg.gates,ratios)
        if case:
            yield ('turn_bridge' if k else 'straight_bridge'),[dict(kind='through_ramp',pieces=case['pieces'])]


def apply(source,options,selection):
    changes={(options[k]['route_id'],options[k]['first']):options[k] for k in selection}
    data=[];used=0
    for r in source['routes']:
        i=0;parts=[];ps=r['parts']
        while i<len(ps):
            c=changes.get((r['route_id'],i))
            if c:
                parts.extend(c['parts']);used+=1;i=c['last']+1
            else:parts.append(ps[i]);i+=1
        data.append(dict(r,parts=parts))
    require(used==len(selection),'overlapping or missing window')
    return dict(schema='through_ramp_board_v1',units='mm',routes=data)


def measure(r,x,source_profile,index):
    cand=local_path(x)
    if index.clashes(cand):return None
    alt=apply(dict(routes=[r]),[x],[0])['routes'][0]
    after=metrics(alt,r)
    gain={key:source_profile[key]-after[key] for key in ('lifts','length_mm','total_abs_dz_mm','total_turning_rad')}
    if gain['lifts']<=0 or min(gain.values())<-EPS:return None
    curved=[q.arc for q in cand if q.tag[-1] in ('tilted_arc','inclined_arc')]
    height=sum(abs(p.q[2]-p.p[2]) for p in curved)
    only=bool(curved)
    require(only==(x['family'] not in CONTROL),'control leakage')
    return dict(lifts_saved=gain['lifts'],vertical_saved_um=round(1000*gain['total_abs_dz_mm']),
                length_saved_mm=gain['length_mm'],turn_saved_rad=gain['total_turning_rad'],
                turning_height_um=round(height*1000,6),turning_length_mm=sum(p.radius*p.angle for p in curved),
                angle_3d_deg=math.degrees(sum(p.angle for p in curved)),
                span_length_mm=sum(p.arc.radius*p.arc.angle if p.arc.center else math.dist(p.arc.p,p.arc.q)
                                   for p in cand),min_radius_mm=min((p.arc.radius for p in cand if p.arc.center),default=None))


def generate(board,index,settings):
    t=time.perf_counter()
    options=[];checks=[];counts=Counter()
    for r in board['routes']:
        rid=r['route_id']
        if rid%100==0:print(rid,len(checks),len(options),round(time.perf_counter()-t,1),'s',flush=True)
        initial=metrics(r,r)
        for key,n,k,pose,w in regions(r,settings['maximum']):
            _,i,j=key
            row=dict(route_id=rid,first=i,last=j,original_lifts=n,original_turns=k,
                     signed_dz_um=round(1000*(pose[1][2]-pose[0][2])))
            accepted=set()
            for family,parts in candidates(index,r,key,k,pose,w,settings,counts):
                if family in accepted:continue
                x=dict(id=len(options),route_id=rid,first=i,last=j,family=family,parts=parts)
                details=measure(r,x,initial,index)
                if not details:continue
                x.update(details)
                options.append(x);accepted.add(family)
            checks.append(dict(**row,control=int(bool(accepted&CONTROL)),open_turn=int(bool(accepted-CONTROL)),
                               families=' '.join(sorted(accepted))))
    return dict(settings=settings,windows=checks,options=options)
