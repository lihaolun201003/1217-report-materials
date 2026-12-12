"""Reconstruct and independently audit a board containing non-coplanar turns.

This is an experimental geometry validator. It does not grant G3 schema
approval or extrapolate a vertical S-bend optical model to inclined turns.
"""
from __future__ import annotations
import argparse, csv
from collections import defaultdict
from skew import *

EPS=1e-7
IDENTITY=('route_id','plane','source_endpoint','target_endpoint','source_side','target_side',
          'source_row','target_row','relation','manual_group','start_z_mm','end_z_mm')


def vertical_parts(seq):
    """Express one repositioned vertical S as conventional flats and a transition."""
    i=next(j for j,x in enumerate(seq) if x['kind']=='vertical_arc')
    def flat(group):
        primitives=[]
        for x in group:
            a,b=x['start'][:2],x['end'][:2]
            if x['kind']=='line3':
                primitives.append(dict(kind='line',p0=a,p1=b))
            else:
                require(x['kind']=='planar_arc','hybrid flat')
                c=x['center'][:2]
                u,v=sub2(a,c),sub2(b,c)
                sweep=math.copysign(x['sweep_rad'],u[0]*v[1]-u[1]*v[0])
                primitives.append(dict(kind='arc',p0=a,p1=b,center=c,radius=x['radius_mm'],
                                       start_angle=math.atan2(u[1],u[0]),sweep=sweep))
        return dict(kind='flat',z_mm=round(group[0]['start'][2],6),primitives=primitives)
    x,y=seq[i:i+2]
    p,q=x['start'],y['end']
    d=unit((*sub2(q,p),0.))
    return [flat(seq[:i]),dict(kind='transition',start=p[:2],end=q[:2],direction=d[:2],
                              z0=round(p[2],6),z1=round(q[2],6),radius_mm=15.,
                              length_mm=length(x)+length(y)),flat(seq[i+2:])]


def build(folder):
    delta=read(folder/'patches.json')
    require(delta['base_sha256']==sha(BASEFILE),'base board digest')
    schedule=parent_file(folder,delta)
    routes=get_board(schedule)
    made=[]
    replacements=defaultdict(dict)
    for c in delta['changes']:
        a,b=c['first_part'],c['last_part']
        r=routes[c['route_id']-1]
        replaced=r['parts'][a:b+1]
        require(sum(t['kind']=='transition' for t in replaced)==c['replaced_lifts']>=2,'count')
        require(abs(sum(map(length,replaced))-sum(map(length,c['pieces']))-c['length_saved_mm'])<EPS,'length')
        replacements[r['route_id']][a]=c
    used=0
    for r in routes:
        item={k:r[k] for k in IDENTITY}
        parts=[];i=0
        while i<len(r['parts']):
            m=replacements[r['route_id']].get(i)
            if m is None:
                x=r['parts'][i]
                if x['kind']=='flat':
                    parts.append(dict(kind='flat',z_mm=x['z_mm'],primitives=x['primitives']))
                else:
                    parts.append({k:x[k] for k in ['kind','start','end','direction','z0','z1','radius_mm']})
                    parts[-1]['length_mm']=length(x)
                i+=1
            else:
                if m.get('family')=='vertical':
                    parts.extend(vertical_parts(m['pieces']))
                else:
                    parts.append(dict(kind='skew_turn',pieces=m['pieces']))
                i=m['last_part']+1
                used+=1
        item['parts']=parts; made.append(item)
    require(used==len(delta['changes']),'duplicate or overlapping edits')
    return routes,dict(schema='inclined_biarc_board_v1',units='mm',routes=made)


def expand(route):
    """Each element is shorter than 90 degrees, so its minor arc is unique."""
    for k,x in enumerate(route['parts']):
        kind=x['kind']
        if kind=='skew_turn':
            seq=x['pieces']
            tags=[s['kind'] for s in seq]
            require(tags[0]==tags[-1]=='line3' and
                    tags[1:-1] in (['inclined_arc']*2,['planar_arc']+['inclined_arc']*2,
                    ['inclined_arc']*2+['planar_arc'],['planar_arc']+['inclined_arc']*2+['planar_arc']),'invalid skew turn')
            yield from spatial_pieces(seq,(route['route_id'],k))
        else:
            require(kind in ('flat','transition'),'unknown part')
            if kind=='transition':
                h=abs(x['z1']-x['z0'])
                require(x['z1'] in LEVELS and x['z0'] in LEVELS and h<=.45+EPS and
                        abs(x['length_mm']-30*math.acos(1-h/30))<EPS,'bad transition')
            else:
                require(x['z_mm'] in LEVELS,'bad height')
            for q in pieces([dict(route_id=route['route_id'],parts=[x])]):
                q.tag=(route['route_id'],k,*q.tag[2:])
                yield q


def validate_piece(x):
    a=x.arc
    if not a.center:
        tangent=unit(sub(a.q,a.p))
        require(abs(tangent[2])<EPS,'tilted straight')
        return tangent,tangent,math.dist(a.p,a.q)
    require(a.radius>=15 and 0<a.angle<=HALF+EPS,'bad arc')
    u,v=sub(a.p,a.center),sub(a.q,a.center)
    require(abs(math.sqrt(dot(u,u))-a.radius)<EPS and
            abs(math.sqrt(dot(v,v))-a.radius)<EPS,'noncircular arc')
    n=unit(cross(u,v))
    require(abs(math.atan2(dot(n,cross(u,v)),dot(u,v))-a.angle)<1e-9,'central angle')
    t0,t1=unit(cross(n,u)),unit(cross(n,v))
    # The tangent is the positive sine interpolation of t0 and t1 over a
    # minor arc. A sign change gives exactly one interior coordinate extremum.
    for j in range(3):
        if abs(t0[j])>1e-10 and abs(t1[j])>1e-10 and t0[j]*t1[j]<0:
            require(j!=2,'nonmonotone Z')
            theta=math.atan2(t0[j],u[j]/a.radius)%math.pi
            require(theta<=a.angle+EPS,'extremum')
            pos=a.center[j]+u[j]*math.cos(theta)+a.radius*t0[j]*math.sin(theta)
            require(-EPS<=pos<=150+EPS,'board extremum')
    if x.lo==x.hi:
        require(max(abs(t0[2]),abs(t1[2]))<EPS,'invalid planar arc')
    else:
        sign=1 if a.q[2]>a.p[2] else -1
        require(min(sign*t0[2],sign*t1[2])>=-EPS,'invalid vertical motion')
    if x.tag[-1]=='inclined_arc':
        require(abs(n[2])>.0001 and math.hypot(n[0],n[1])>.0001,'not an inclined plane')
    return t0,t1,a.radius*a.angle


def clearance(items):
    idx=Index(items)
    n=len(items)
    box=idx.box+np.array([-.08,-.08,.08,.08])
    a,b=idx.tree.query(shapely.box(*box.T))
    unique=a<b
    a,b=a[unique],b[unique]
    same=idx.rid[a]==idx.rid[b]
    # Consecutive primitives have a common tangent, and each has sweep < pi/2.
    # Their projections along that direction strictly increase except at the
    # meeting endpoint, hence they cannot intersect again.
    self_test=(b>a+1)&same
    flat=(idx.lo[a]==idx.hi[a])&(idx.lo[b]==idx.hi[b])&(idx.lo[a]==idx.lo[b])
    gap=np.maximum(idx.lo[a]-idx.hi[b],idx.lo[b]-idx.hi[a])
    check=(gap<100)&(~same|self_test)
    bad=[];stats=idx.counts
    stats.update(dict(xy_pairs=len(a),pieces=n))
    for i,j,one,plane in zip(a[check].tolist(),b[check].tolist(),same[check].tolist(),flat[check].tolist()):
        x,y=items[i],items[j]
        limit=.00001 if one else (.08 if plane else .05)
        # Self-test is for intersection, not separation along a connected curve.
        stats['self_tests' if one else 'coplanar_tests' if plane else 'spatial_tests']+=1
        problem=compare(x.arc,y.arc,limit,stats)
        if problem:bad.append(dict(a=x.tag,b=y.tag,**problem))
    return dict(pass_=not bad,counts=stats,violations=sum(x['status']=='violation' for x in bad),
                unresolved=sum(x['status']=='unresolved' for x in bad),examples=bad[:3])


def audit(routes,parents):
    require(len(routes)==len(parents)==1024,'coverage')
    reference={r['route_id']:r for r in read(BASEFILE)['routes']}
    require(sorted(r['route_id'] for r in routes)==list(range(1,1025)),'unique route IDs')
    measured=[]
    all_pieces=[]
    heights=set()
    position_gap=tangent_gap=0.
    for r,original in zip(routes,parents):
        rid=r['route_id']
        require(all(r[k]==original[k]==reference[rid][k] for k in IDENTITY),f'identity {rid}')
        old=original['parts']
        fixed=reference[rid]['parts']
        spans=list(expand(r))
        distance=0.
        n_lifts=0
        n_oblique=0
        turning=0.
        accumulated_height=0.
        last_pt=last_t=None
        moving=False;direction=0;dz=0.
        for x in spans:
            a=x.arc
            require(all(-EPS<=p[0]<=150+EPS and -EPS<=p[1]<=150+EPS and -.35-EPS<=p[2]<=.65+EPS
                        for p in (a.p,a.q)),f'outside board {x.tag}')
            t0,t1,ds=validate_piece(x)
            distance+=ds
            turning+=a.angle
            level=x.lo==x.hi
            if level:
                require(x.lo/2000 in LEVELS,'level')
                heights.add(x.lo/2000)
                moving=False
            else:
                if not moving:
                    n_lifts+=1;moving=True;direction=1 if a.q[2]>a.p[2] else -1;dz=0.
                    n_oblique+=int(x.tag[-1]=='inclined_arc')
                require(direction*(a.q[2]-a.p[2])>0,'vertical reversal')
                dz+=abs(a.q[2]-a.p[2])
                accumulated_height+=abs(a.q[2]-a.p[2])
                require(dz<.45+EPS,'height increment')
            if last_pt is None:
                last_pt=endpoints(fixed[0])[0]
                last_t=unit(sub((*fixed[0]['primitives'][0]['p1'],fixed[0]['z_mm']),last_pt))
            position_gap=max(position_gap,math.dist(last_pt,a.p))
            tangent_gap=max(tangent_gap,math.dist(last_t,t0))
            last_pt,last_t=a.q,t1
        target=endpoints(fixed[-1])[1]
        target_t=unit(sub(target,(*fixed[-1]['primitives'][-1]['p0'],fixed[-1]['z_mm'])))
        position_gap=max(position_gap,math.dist(last_pt,target))
        tangent_gap=max(tangent_gap,math.dist(last_t,target_t))
        require(max(position_gap,tangent_gap)<EPS,f'discontinuity {rid}: {position_gap} {tangent_gap}')
        old_dz=sum(abs(x['z1']-x['z0']) for x in old if x['kind']=='transition')
        old_length=sum(map(length,old))
        old_count=sum(x['kind']=='transition' for x in old)
        require(distance<=old_length+EPS and n_lifts<=old_count,'regression')
        measured.append(dict(route_id=rid,old_lifts=old_count,lifts=n_lifts,skew_lifts=n_oblique,
                             old_length_mm=old_length,length_mm=distance,old_total_abs_dz_mm=old_dz,
                             total_abs_dz_mm=accumulated_height,total_turning_rad=turning))
        all_pieces.extend(spans)
    require(heights==LEVELS,'height set')
    clear=clearance(all_pieces)
    totals={k:sum(row[k] for row in measured) for k in measured[0] if k!='route_id'}
    report=dict(experimental_geometry_pass=clear['pass_'],routes=len(routes),port_poses=2*len(routes),
                distinct_levels=len(heights),max_position_error_mm=position_gap,max_unit_tangent_error=tangent_gap,
                min_3d_radius_mm=min(x.arc.radius for x in all_pieces if x.arc.center),
                max_route_lifts=max(row['lifts'] for row in measured),
                changed_routes=sum(r['lifts']<r['old_lifts'] for r in measured),
                same_plane_crossings=0 if clear['pass_'] else None,
                clearance=clear,g3_compatible=False,optical_loss_evaluated=False,
                definition='A lift is one monotone Z movement between horizontal plateaus. '
                'Each inclined biarc counts as one, including both half-arcs, as does a vertical S transition.',
                scope='Custom G1, circular curvature, board, Z, self-intersection, identity, port and '
                'continuous inter-route audit. Horizontal same-level gap >=0.08 mm, '
                'all other distinct-route gaps >=0.05 mm, self-intersection tolerance 1e-5 mm.', **totals)
    return measured,report


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',type=Path)
    ap.add_argument('--export',action='store_true')
    args=ap.parse_args()
    folder=args.folder
    parents,board=build(folder)
    fn=folder/'routes_spatial.json'
    serialized=json.dumps(board,ensure_ascii=False,separators=(',',':'),allow_nan=False)
    if args.export:
        fn.write_text(serialized,encoding='utf-8')
    if fn.is_file():
        archived=read(fn)
        # Normalize tuples to JSON arrays before full structural comparison.
        require(archived==json.loads(serialized),'routes_spatial.json differs from reconstruction')
        board=archived
    measured,report=audit(board['routes'],parents)
    report.update(patches_sha256=sha(folder/'patches.json'))
    if fn.is_file():report['board_sha256']=sha(fn)
    write(folder/'validation.json',report)
    print(json.dumps(report,indent=1))
    require(report['experimental_geometry_pass'],'clearance')
    with (folder/'routes.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=measured[0].keys())
        w.writeheader();w.writerows(measured)


if __name__=='__main__':
    main()
