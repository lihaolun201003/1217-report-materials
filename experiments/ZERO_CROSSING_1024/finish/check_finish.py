"""Full geometric replay using the supplied board for all regression tests."""
from collections import Counter
from catalogue import au,rp,g,require,read,math


def line(seg,z):
    return dict(kind='flat',z_mm=z,primitives=[dict(kind='line',p0=seg['start'][:2],p1=seg['end'][:2])])


def convert(x):
    family=x['family']
    seq=x['pieces']
    if family=='level':return [line(seq[0],seq[0]['start'][2])]
    if family=='corner_short':return au.vertical_parts(seq)
    if family=='inclined':return [dict(kind='skew_turn',pieces=seq)]
    if family=='ramp':return [dict(kind='long_ramp',pieces=seq)]
    require(family=='short','family')
    start=next(i for i,t in enumerate(seq) if t['kind']=='vertical_arc')
    a,b=seq[start:start+2]
    p,q=a['start'],b['end']
    d=g.unit((*g.sub2(q,p),0.))
    z0,z1=round(p[2],6),round(q[2],6)
    out=[line(seq[0],z0)] if start else []
    out.append(dict(kind='transition',start=p[:2],end=q[:2],direction=d[:2],z0=z0,z1=z1,radius_mm=15.,
                    length_mm=g.length(a)+g.length(b)))
    if len(seq)>start+2:out.append(line(seq[-1],z1))
    return out


def apply(source,options,picked):
    changes={(options[k]['route_id'],options[k]['first']):options[k] for k in picked}
    result=[];used=0
    for original in source['routes']:
        r=dict(original)
        ps=r['parts']
        out=[];i=0
        while i<len(ps):
            c=changes.get((r['route_id'],i))
            if c:
                out.extend(convert(c));i=c['last']+1;used+=1
            else:out.append(ps[i]);i+=1
        r['parts']=out
        result.append(r)
    require(used==len(picked),'invalid chosen intervals')
    return dict(source,routes=result,schema='inclined_biarc_and_long_ramp_v1')


def expand(r):
    for i,x in enumerate(r['parts']):
        if x['kind']!='long_ramp':
            for p in au.expand(dict(route_id=r['route_id'],parts=[x])):
                p.tag=(r['route_id'],i,*p.tag[2:])
                yield p
            continue
        seq=x['pieces']
        tags=[p['kind'] for p in seq]
        core=['vertical_arc','line3','vertical_arc']
        require(tags in [core,['line3']+core,core+['line3'],['line3']+core+['line3']],'ramp grammar')
        start=tags.index('vertical_arc')
        a,b=seq[0]['start'],seq[-1]['end']
        d=g.unit((*g.sub2(b,a),0.))
        require(0<abs(a[2]-b[2])<=.450000001,'ramp height')
        for k,p in enumerate(rp.spans((r['route_id'],i,0),seq)):
            seg=p.arc
            delta=g.sub(seg.q,seg.p)
            require(abs(g.dot(g.cross(d,g.K),delta))<1.e-7 and g.dot(d,delta)>0,'ramp projection')
            if seg.center:
                require(seq[k]['radius_mm']==15 and abs(g.dot(g.cross(d,g.K),g.sub(seg.center,a)))<1.e-7,'ramp circle')
            if start<=k<=start+2:
                require((b[2]-a[2])*delta[2]>0,'ramp plateau or reversal')
                if k==start+1:p.tag=(*p.tag[:3],'slope')
            else:require(abs(delta[2])<1.e-8,'lead')
            yield p


def measure(r,frozen):
    rid=r['route_id']
    require(all(r[k]==frozen[k] for k in au.IDENTITY),'port identity')
    ref=frozen['parts']
    prev=g.endpoints(ref[0])[0]
    pt=g.unit(g.sub((*ref[0]['primitives'][0]['p1'],ref[0]['z_mm']),prev))
    spans=list(expand(r));levels=set()
    pos=tan=distance=height=turn=0.
    n=reversals=0;current=previous_height_motion=0.
    for p in spans:
        arc=p.arc
        require(all(-1e-7<=v[0]<=150+1e-7 and -1e-7<=v[1]<=150+1e-7 and -.35<=v[2]<=.65 for v in
                    (arc.p,arc.q)),'board')
        if p.tag[-1]=='slope':
            ti=to=g.unit(g.sub(arc.q,arc.p))
            ds=math.dist(arc.p,arc.q)
        else:ti,to,ds=au.validate_piece(p)
        pos=max(pos,math.dist(prev,arc.p));tan=max(tan,math.dist(pt,ti))
        distance+=ds;turn+=arc.angle
        if p.lo==p.hi:
            require(p.lo/2000 in g.LEVELS,'level')
            levels.add(p.lo);current=0.
        else:
            h=arc.q[2]-arc.p[2]
            if not current:
                n+=1
                reversals+=int(h*previous_height_motion<0)
                previous_height_motion=h
            require(h and h*current>=0,'height reversal')
            current+=h;have=abs(current)
            require(have<=.4500001,'lift amplitude')
            height+=abs(h)
        prev,pt=arc.q,to
    end=g.endpoints(ref[-1])[1]
    direction=g.unit(g.sub(end,(*ref[-1]['primitives'][-1]['p0'],ref[-1]['z_mm'])))
    pos=max(pos,math.dist(prev,end));tan=max(tan,math.dist(pt,direction))
    require(max(pos,tan)<1.e-7,f'continuity {rid}: {pos} {tan}')
    counts=Counter(x['kind'] for x in r['parts'])
    require(n==sum(counts[k] for k in ('skew_turn','transition','long_ramp')),'lift counting')
    return dict(lifts=n,reversals=reversals,length_mm=distance,total_abs_dz_mm=height,total_turning_rad=turn,
                skew_lifts=counts['skew_turn'],long_ramps=counts['long_ramp']),spans,levels,pos,tan


def audit(source,board,options,picked):
    frozen={r['route_id']:r for r in read(g.BASEFILE)['routes']}
    require(len(source['routes'])==len(board['routes'])==1024,'coverage')
    all_parts=[];rows=[];levels=set()
    pos=tan=0.
    for a,b in zip(source['routes'],board['routes']):
        rid=b['route_id']
        before=measure(a,frozen[rid])[0]
        after,spans,hs,dp,dt=measure(b,frozen[rid])
        all_parts.extend(spans);levels.update(hs)
        pos=max(pos,dp);tan=max(tan,dt)
        changes=[options[i] for i in picked if options[i]['route_id']==rid]
        for k,t in [('lifts','lifts_saved'),('length_mm','length_saved_mm'),('total_abs_dz_mm','vertical_saved_um')]:
            amount=sum(x[t] for x in changes)/(1000 if t=='vertical_saved_um' else 1)
            require(abs(before[k]-after[k]-amount)<1e-7 and amount>=-1e-7,f'measure {rid} {k}')
        rows.append(dict(route_id=rid,**{'old_'+k:v for k,v in before.items()},**after))
    require(len(levels)==20,'platforms')
    clear=au.clearance(all_parts)
    require(clear['pass_'],f'clearance {clear}')
    totals={k:sum(x[k] for x in rows) for k in rows[0] if k!='route_id'}
    report=dict(**totals,experimental_geometry_pass=True,g3_compatible=False,optical_loss_evaluated=False,
                changed_routes=sum(x['lifts']<x['old_lifts'] for x in rows),selected=len(picked),
                families=Counter(options[i]['family'] for i in picked),routes=1024,port_poses=2048,
                distinct_levels=len(levels),min_3d_radius_mm=min(p.arc.radius for p in all_parts if p.arc.center),
                max_route_lifts=max(x['lifts'] for x in rows),max_position_error_mm=pos,max_unit_tangent_error=tan,
                no_lift=sum(x['lifts']==0 for x in rows),at_most_two=sum(x['lifts']<=2 for x in rows),
                longer=sum(x['length_mm']>x['old_length_mm']+1e-7 for x in rows),
                more_lifts=sum(x['lifts']>x['old_lifts'] for x in rows),
                same_plane_crossings=0,clearance=clear)
    return rows,report
