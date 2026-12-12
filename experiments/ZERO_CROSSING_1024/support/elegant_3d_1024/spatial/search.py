"""Greedy local substitution of true three-dimensional inclined turns."""
from __future__ import annotations
from skew import *
import argparse, time


def shapes(w, angles, radius):
    for angle in angles:
        if angle==90:
            yield 0,w.turn_deg,radius
            continue
        if angle>=w.turn_deg-1e-8:continue
        n=math.ceil((w.turn_deg-angle)/8)
        for k in sorted(range(n+1),key=lambda k:abs(k/n-.5)):
            yield (w.turn_deg-angle)*k/n,angle,radius


def moves(w):
    return (w.turn-w.lo+1)//2+(w.hi-w.turn+1)//2


def propose(index,win,angles,radii,stats):
    # Shared mandatory straight intervals can reject many whole groups.
    tag=(win.rid,win.turn)
    if min(win.left,win.right)>16.5:
        limit=min(win.left-.025,win.right-.025,25*win.setback_factor)
        shared=[dict(kind='line3',start=win.start,end=add(win.start,win.left-limit,win.d)),
                dict(kind='line3',start=add(win.end,limit-win.right,win.e),end=win.end)]
        if index.clashes(list(spatial_pieces(shared,tag))):
            stats['early_line_rejections']+=1
            return
    for radius in radii:
        for pos,ang,r in shapes(win,angles,radius):
            reff,_=skew_params(ang,round((win.end[2]-win.start[2])*1000),r)
            if reff>25: continue
            curve=win.make(pos,ang,r)
            if not curve:continue
            delta=win.old_length-sum(length(t) for t in curve)
            if delta<-1e-8:continue
            stats['tested']+=1
            items=list(spatial_pieces(curve,tag))
            if index.clashes(items):continue
            stats['feasible']+=1
            return dict(route_id=win.rid,first_part=win.lo,last_part=win.hi,old_turn_part=win.turn,
                        replaced_lifts=moves(win),start_angle_deg=pos,angular_span_deg=ang,
                        setback_radius_mm=reff,biarc_radius_mm=r,old_length_mm=win.old_length,
                        length_saved_mm=delta,pieces=curve)


def best(routes,angles,radii,minimum,maximum):
    index=Index(pieces(routes))
    stats=Counter()
    blocked=set()
    chosen=[]
    items=[]
    by=None
    t=time.perf_counter()
    ws=sorted((w for r in routes for w in windows(r,minimum,maximum)),key=lambda w:-moves(w))
    for j,w in enumerate(ws):
        if j%750==0:print(j,len(ws),len(chosen),dict(stats),round(time.perf_counter()-t,2),flush=True)
        if any((w.rid,i) in blocked for i in range(w.lo,w.hi+1)):continue
        stats['windows']+=1
        c=propose(index,w,angles,radii,stats)
        if not c:continue
        ps=list(spatial_pieces(c['pieces'],(w.rid,w.turn)))
        if by and by.clashes(ps):continue
        chosen.append(c)
        items.extend(ps)
        by=Index(items)
        blocked.update((w.rid,i) for i in range(w.lo,w.hi+1))
    return sorted(chosen,key=lambda x:(x['route_id'],x['first_part'])),stats


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    ap.add_argument('--schedule',type=Path)
    ap.add_argument('--minimum',type=int,default=2)
    ap.add_argument('--maximum',type=int,default=5)
    ap.add_argument('--angles',nargs='+',type=int,default=[90,60,45,30,20])
    ap.add_argument('--radii',nargs='+',type=float,default=[15.])
    args=ap.parse_args()
    routes=get_board(args.schedule)
    cs,stats=best(routes,args.angles,args.radii,args.minimum,args.maximum)
    stats['selected']=len(cs)
    stats['changed_routes']=len({c['route_id'] for c in cs})
    stats['saved_lifts']=sum(c['replaced_lifts']-1 for c in cs)
    stats['saved_mm']=sum(c['length_saved_mm'] for c in cs)
    print(dict(stats))
    print(Counter(c['replaced_lifts'] for c in cs))
    args.output.mkdir(exist_ok=True,parents=True)
    xy={}
    if args.schedule and xy_mode(args.schedule.parent):
        mode=xy_mode(args.schedule.parent)
        subdir=archive_path(args.output,mode)
        subdir.mkdir(exist_ok=True)
        for name in ['schedule.txt','choices.txt']:
            if (args.schedule.parent/name).is_file():
                (subdir/name).write_bytes((args.schedule.parent/name).read_bytes())
            else:
                require(not (subdir/name).exists(),'use a clean output directory')
        xy=dict(xy_mode=mode,choices_sha256=sha(subdir/'choices.txt') if (subdir/'choices.txt').is_file() else None)
    elif args.schedule:
        (args.output/'parent_schedule.txt').write_bytes(args.schedule.read_bytes())
    write(args.output/'patches.json',dict(base_sha256=sha(BASEFILE),
          schedule_sha256=sha(args.schedule) if args.schedule else None,
          search=dict(minimum=args.minimum,maximum=args.maximum,angles=args.angles,radii=args.radii),
          stats=stats,changes=cs,**xy))


if __name__=='__main__':
    main()
