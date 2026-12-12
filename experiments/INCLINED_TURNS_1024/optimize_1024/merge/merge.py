"""One monotone ramp through the old plateau, with optional inclined turn."""
import argparse,csv,json,time
from collections import Counter
from kernel import *
import bend
sys.path.insert(0,str(PROJECT/'master'))
import solve as master


def gates(index,origin,d,max_run):
    # The projection of each straight is fixed. Exact horizontal line crossings
    # where the new height would be too close are cheap rejection witnesses.
    a=origin;b=add(a,max_run,d)
    rect=g.shapely.box(min(a[0],b[0]),min(a[1],b[1]),max(a[0],b[0]),max(a[1],b[1]))
    for j in index.tree.query(rect):
        x=index.parts[j]
        if x.lo!=x.hi or x.arc.center:continue
        p=x.arc.p
        f=sub(x.arc.q,p)
        den=cross(d,f)[2]
        if abs(den)<1e-8:continue
        v=sub(p,a)
        s=cross(v,f)[2]/den
        u=cross(v,d)[2]/den
        if 0<s<max_run and 0<u<1:yield s,p[2],x.tag[0]


def search(index,w,step,radii,counts,max_peaks):
    lo=round(1000*w.H)
    total=[]
    allowed=max(.05,.25*w.H)
    for i in range(0,lo,step):
        for j in range(0,lo-i,step):
            if (lo-i-j)/1000<=allowed:break
            if int(i>0)+int(j>0)>max_peaks:continue
            total.append((i,j))
    total.sort(key=lambda z:(int(z[0]>0 and z[1]>0),sum(z),abs(z[0]-z[1])))
    back=g.scale(w.e,-1.)
    left=[(s,z) for s,z,r in gates(index,w.a,w.d,w.lines[0]) if r!=w.rid]
    right=[(s,z) for s,z,r in gates(index,w.b,back,w.lines[-1]) if r!=w.rid] if w.turns else []
    for i,j in total:
        p=vertical_profile(w.D,w.H,i/1000,j/1000)
        if not p:continue
        c,s,_,_,a,b,inner=p
        h0=w.a[2]+w.sign*(i/1000+15*(1-c))
        h1=w.b[2]-w.sign*(j/1000+15*(1-c))
        slope=w.sign*s/c
        for radius in ([None]+radii if len(w.turns)==1 else [None]):
            dx=0. if radius is None else (radius-w.turns[0][2])*w.turns[0][1]
            if dx<0:continue
            last=w.lines[0]-dx if w.turns else w.lines[0]-b
            if (any(a<d<last and abs(z-h0-slope*(d-a))<.05-EPS for d,z in left) or
                any(b<d<w.lines[-1]-dx and abs(z-h1+slope*(d-b))<.05-EPS for d,z in right)):
                counts['line_culling']+=1
                continue
            x=w.make(i/1000,j/1000,radius,p)
            if not x:continue
            counts['tested']+=1
            pieces=list(through_spans(w.rid,w.i,x['pieces']))
            if index.clashes(pieces,margin=.05):continue
            return x


def select(routes,step,radii,max_peaks,ratios):
    idx=g.Index(p for r in routes for p in master.expand(r))
    start=time.perf_counter()
    opts=[];counts=Counter()
    regions=[w for r in routes for w in windows(r)]
    for k,w in enumerate(regions):
        if k%25==0:print(k,len(regions),len(opts),round(time.perf_counter()-start,2),flush=True)
        counts['windows']+=1
        counts['turn_windows']+=int(bool(w.turns))
        c=search(idx,w,step,radii,counts,max_peaks)
        if ratios and not c:
            c=bend.fallback(idx,w,step,radii,counts,max_peaks,gates,ratios)
        if c:opts.append(c)
    chosen=[];used=set();extra=None;all_new=[]
    for c in sorted(opts,key=lambda x:(x['peaks'],-x['bridge_height_mm'],-x['turn_saved_rad'])):
        rid=c['route_id']
        slot={(rid,k) for k in range(c['first'],c['last']+1)}
        if slot&used:continue
        parts=list(through_spans(rid,c['first'],c['pieces']))
        if extra and extra.clashes(parts,margin=.05):continue
        all_new.extend(parts);extra=g.Index(all_new);used.update(slot)
        chosen.append(c)
    counts.update(feasible=len(opts),selected=len(chosen))
    print(counts,round(time.perf_counter()-start,2),flush=True)
    return dict(counts=counts,step_um=step,radii_mm=radii,max_peaks=max_peaks,ratios=ratios,changes=chosen)


def apply(board,edits):
    by={(c['route_id'],c['first']):c for c in edits}
    data=[];used=0
    for r in board['routes']:
        ps=r['parts'];out=[];i=0
        choices={(w.i,w.j):w for w in windows(r)}
        while i<len(ps):
            c=by.get((r['route_id'],i))
            if c:
                w=choices[i,c['last']]
                obj=(bend.make(w,*c['cap_excess_mm'],c['ratio'],c['setback_radius_mm']) if 'ratio' in c else
                     w.make(*c['cap_excess_mm'],c['setback_radius_mm']))
                require(json.loads(json.dumps(obj))==c,'reconstruct changed window')
                out.append(dict(kind='through_ramp',pieces=c['pieces']))
                used+=1;i=c['last']+1
            else:out.append(ps[i]);i+=1
        data.append(dict(r,parts=out))
    require(used==len(edits),'overlap')
    return dict(board,schema='through_ramp_board_v1',routes=data)


def audit(board,result,records):
    ref={r['route_id']:r for r in read(g.BASEFILE)['routes']}
    require(len(result['routes'])==1024,'count')
    rows=[];all_parts=[];edits=records['changes']
    for rid,(a,b) in enumerate(zip(board['routes'],result['routes']),1):
        initial=master.profile(a,list(master.expand(a)),ref[rid])
        pieces=list(master.expand(b))
        after=master.profile(b,pieces,ref[rid])
        local=[x for x in edits if x['route_id']==rid]
        require(initial['lifts']-after['lifts']==len(local),'lift count')
        for k in ('length_mm','total_abs_dz_mm','total_turning_rad'):
            require(after[k]<=initial[k]+EPS,'regression')
        for key,item in [('length_mm','length_saved_mm'),('total_turning_rad','turn_saved_rad')]:
            require(abs(initial[key]-after[key]-sum(x[item] for x in local))<EPS,'effect')
        all_parts.extend(pieces)
        rows.append(dict(**after,old_lifts=initial['lifts'],old_length_mm=initial['length_mm'],
                         old_total_turning_rad=initial['total_turning_rad'],old_total_abs_dz_mm=initial['total_abs_dz_mm'],
                         through_ramps=sum(p['kind']=='through_ramp' for p in b['parts'])))
    require({x.lo/2000 for x in all_parts if x.lo==x.hi}==g.LEVELS,'height set')
    clear=au.clearance(all_parts)
    require(clear['pass_'],clear['examples'])
    stats={k:sum(r[k] for r in rows) for k in rows[0] if k not in ('route_id','max_position_error_mm','max_unit_tangent_error')}
    report=dict(**stats,experimental_geometry_pass=True,clearance=clear,distinct_levels=20,same_plane_crossings=0,
                min_3d_radius_mm=min(x.arc.radius for x in all_parts if x.arc.center),port_poses=2048,routes=len(rows),
                max_position_error_mm=max(x['max_position_error_mm'] for x in rows),
                max_unit_tangent_error=max(x['max_unit_tangent_error'] for x in rows),
                changed_routes=sum(x['old_lifts']>x['lifts'] for x in rows),max_route_lifts=max(x['lifts'] for x in rows),
                three_to_two=sum(x['old_lifts']==3 and x['lifts']==2 for x in rows),
                at_most_two=sum(x['lifts']<=2 for x in rows),no_lift=sum(x['lifts']==0 for x in rows),
                with_turn=sum(x['corner_count']>0 for x in edits),two_peak=sum(x['peaks']==2 for x in edits),
                min_bridge_height_mm=min((x['bridge_height_mm'] for x in edits),default=None),
                min_bridge_fraction=min((x['bridge_height_mm']/x['height_mm'] for x in edits),default=None),
                min_bridge_slope=min((x['bridge_slope'] for x in edits),default=None),
                g3_compatible=False,optical_loss_evaluated=False)
    return rows,report


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,default=PROJECT/'runs/epsilon')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--step',type=int,default=10)
    ap.add_argument('--max-peaks',type=int,choices=[0,1,2],default=2)
    ap.add_argument('--ratios',type=float,nargs='+',default=[])
    ap.add_argument('--radii',type=float,nargs='*',default=[15.1,15.3,16.,18.,21.])
    ap.add_argument('--verify',action='store_true')
    args=ap.parse_args()
    source=next(p for p in [args.source/f for f in ('routes_spatial.json','routes_finish.json','routes_ramp.json')] if p.is_file())
    info=read(source.parent/'validation.json')
    require(info['experimental_geometry_pass'] and sha(source)==info['board_sha256'],'source')
    board=read(source);out=args.out
    require(source.parent.resolve()!=out.resolve(),'distinct output')
    if not args.verify:
        out.mkdir(exist_ok=True,parents=True)
        rec=select(board['routes'],args.step,args.radii,args.max_peaks,args.ratios)
        rec.update(source_sha256=sha(source))
        write(out/'patches.json',rec)
    patches=read(out/'patches.json')
    require(patches['source_sha256']==sha(source),'stale source')
    result=apply(board,patches['changes'])
    raw=json.dumps(result,separators=(',',':'),ensure_ascii=False,allow_nan=False)
    fn=out/'routes_ramp.json'
    if not args.verify:fn.write_text(raw,encoding='utf8')
    require(read(fn)==json.loads(raw),'archive')
    rows,v=audit(board,read(fn),patches)
    v.update(source_sha256=sha(source),patches_sha256=sha(out/'patches.json'),board_sha256=sha(fn))
    if not args.verify:
        write(out/'validation.json',v)
        with (out/'routes.csv').open('w',encoding='utf-8-sig',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    else:require(v==read(out/'validation.json'),'report')
    print(v,flush=True)


if __name__=='__main__':main()
