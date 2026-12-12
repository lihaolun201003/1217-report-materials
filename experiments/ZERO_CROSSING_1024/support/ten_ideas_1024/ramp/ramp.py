"""Replace consecutive collinear transitions by one circular–linear–circular ramp."""
import sys,csv,time
from pathlib import Path
RAMP_DIR=Path(__file__).resolve().parent
SPATIAL=RAMP_DIR.parents[1]/'elegant_3d_1024/spatial'
sys.path.insert(0,str(SPATIAL))
from audit import *
SRC=SPATIAL/'hybrid_blong/routes_spatial.json'


def target():
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--pool',action='store_true',help='Use the pool input and store the result in ../combined')
    cli.add_argument('--source',type=Path,help='Input routes_spatial.json with validation.json alongside')
    cli.add_argument('--out',type=Path,help='Output directory for the new experiment')
    cli.add_argument('--mixed',action='store_true',help='Also consider a refined grid of ordinary short lifts')
    cli.add_argument('--grid',type=int,default=8,help='Long-ramp subdivisions in width and position')
    opt=cli.parse_args()
    if opt.pool and opt.source:cli.error('--pool and --source are mutually exclusive')
    if (opt.source or opt.mixed or opt.grid!=8) and not opt.out:cli.error('custom experiments require --out DIR')
    if opt.grid<1:cli.error('--grid must be positive')
    source=opt.source or (RAMP_DIR.parent/'pool/routes_spatial.json' if opt.pool else SRC)
    folder=opt.out or (RAMP_DIR.parent/'combined' if opt.pool else RAMP_DIR)
    require(source.resolve().parent!=folder.resolve(),'input and output must be distinct')
    folder.mkdir(exist_ok=True,parents=True)
    return source,folder,opt


def windows(r):
    ps=r['parts']
    for i,x in enumerate(ps):
        if x['kind']!='transition':continue
        for j in range(i+2,min(i+9,len(ps)),2):
            y=ps[j]
            if (y['kind']!='transition' or ps[j-1]['kind']!='flat' or
                any(p['kind']!='line' for p in ps[j-1]['primitives'])):break
            if not 0<abs(y['z1']-x['z0'])<.450000001:continue
            a,b=(*x['start'],x['z0']),(*y['end'],y['z1'])
            d=unit((*sub2(b,a),0.))
            require(all(math.dist(d,(*z['direction'],0.))<1e-8 for z in ps[i:j+1:2]),'non-collinear')
            yield (r['route_id'],i,j),a,b,d


def line(a,b):
    return dict(kind='line3',start=a,end=b)


def build_ramp(a,b,d,f,u):
    h=abs(a[2]-b[2])
    L=math.dist(a[:2],b[:2])
    w0=math.sqrt(h*(60-h))
    w=w0+(L-w0)*f
    t=h/(w+math.sqrt(max(0,w*w-w0*w0)))
    theta=2*math.atan(t)
    slope=add(scale(d,math.cos(theta)),math.copysign(math.sin(theta),b[2]-a[2]),K)
    p=add(a,u*(L-w),d)
    first=arc_data(p,d,slope,15.,'vertical_arc')
    seq=([line(a,p)] if math.dist(a,p)>1e-9 else [])+[first]
    q=first['end']
    if f>0:
        center_len=(w-30*math.sin(theta))/math.cos(theta)
        require(center_len>1e-5,'short incline')
        seq.append(line(q,add(q,center_len,slope)))
        q=seq[-1]['end']
    seq.append(arc_data(q,slope,d,15.,'vertical_arc'))
    require(math.dist(seq[-1]['end'],add(b,-(1-u)*(L-w),d))<1e-7,'closure')
    if math.dist(seq[-1]['end'],b)>1e-9:seq.append(line(seq[-1]['end'],b))
    return seq


def spans(key,seq):
    rid,i,j=key
    for k,x in enumerate(seq):
        p,q=x['start'],x['end']
        arc=Span(p,q,tuple(x['center']),15.,x['sweep_rad']) if 'center' in x else Span(p,q)
        if abs(p[2]-q[2])<1e-10:
            lo=hi=round(2000*p[2])
        else:
            # Enclose off-grid incline endpoints outward in half-micron units.
            lo=math.floor(min(p[2],q[2])*2000)-1
            hi=math.ceil(max(p[2],q[2])*2000)+1
        yield Piece((rid,i,k,x['kind']),arc,lo,hi)


def try_one(idx,key,a,b,d,control=False,refine=False,grid=8):
    for f in ([0.] if control else [j/grid for j in range(grid,0,-1)]):
        h=abs(a[2]-b[2])
        free=math.dist(a[:2],b[:2])-math.sqrt(h*(60-h))
        n=grid if not refine else max(1,math.ceil(free/.125))
        if f==1:n=0
        def positions(lo,hi):
            if refine and hi-lo>8:
                # The initial and final horizontal stubs occur in every candidate of this interval.
                shared=[]
                if lo:shared.append(line(a,add(a,lo*free/n,d)))
                if hi<n:shared.append(line(add(b,-(n-hi)*free/n,d),b))
                if shared and idx.clashes(list(spans(key,shared)),margin=.05):return
                mid=(lo+hi)//2
                yield from positions(lo,mid)
                yield from positions(mid+1,hi)
            else:yield from sorted(range(lo,hi+1),key=lambda j:abs(j-n/2))
        for j in positions(0,n):
            seq=build_ramp(a,b,d,f,j/n if n else 0)
            if not idx.clashes(list(spans(key,seq)),margin=.05):return seq
    return None


def run():
    SRC,RAMP_DIR,opt=target()
    start=time.perf_counter()
    validation=read(SRC.parent/'validation.json')
    require(validation['experimental_geometry_pass'] and sha(SRC)==validation['board_sha256'],'input digest')
    board=read(SRC)
    idx=Index(x for r in board['routes'] for x in expand(r))
    todo=[w for r in board['routes'] for w in windows(r)]
    rows=[];solutions=[]
    for i,(key,a,b,d) in enumerate(todo):
        if i%200==0:print(i,len(todo),len(solutions),time.perf_counter()-start,flush=True)
        candidate=try_one(idx,key,a,b,d,grid=opt.grid)
        control=try_one(idx,key,a,b,d,True,grid=opt.grid)
        rid,lo,hi=key
        row=dict(route_id=rid,first=lo,last=hi,old_lifts=1+(hi-lo)//2,ramp=bool(candidate),short=bool(control))
        if candidate or opt.mixed:
            refined=control or try_one(idx,key,a,b,d,True,True)
            row['short_with_refinement']=bool(refined)
            old=board['routes'][rid-1]['parts'][lo:hi+1]
            for seq in (candidate,refined if opt.mixed else None):
                if seq:
                    saved=sum(map(length,old))-sum(map(length,seq))
                    if saved<-EPS:continue
                    extra={'family':'ramp' if seq is candidate else 'short'} if opt.mixed else {}
                    solutions.append(dict(**row,pieces=seq,length_saved_mm=saved,**extra))
        rows.append(row)
    selected=[];locked=set();all_new=[];extra=None
    for c in sorted(solutions,key=lambda x:(-x['old_lifts'],x['short_with_refinement'],-x['length_saved_mm'])):
        key=(c['route_id'],c['first'],c['last'])
        used={(key[0],j) for j in range(key[1],key[2]+1)}
        if used&locked:continue
        proposed=list(spans(key,c['pieces']))
        if extra and extra.clashes(proposed,margin=.05):continue
        all_new.extend(proposed)
        extra=Index(all_new)
        locked.update(used)
        selected.append(c)
    with (RAMP_DIR/'paired.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames='route_id first last old_lifts ramp short short_with_refinement'.split())
        writer.writeheader();writer.writerows(rows)
    stats=dict(input_sha256=sha(SRC),windows=len(rows),ramp=sum(x['ramp'] for x in rows),
               short=sum(x['short'] for x in rows),both=sum(x['short'] and x['ramp'] for x in rows),
               ramp_only_after_refining_short=sum(not x['short_with_refinement'] for x in solutions),
               selected=len(selected),selected_ramp_only=sum(not x['short_with_refinement'] for x in selected),
               saved_lifts=sum(x['old_lifts']-1 for x in selected),saved_mm=sum(x['length_saved_mm'] for x in selected))
    if opt.mixed:
        stats.update(short_refined=sum(r['short_with_refinement'] for r in rows),
                     overlaps_refined=sum(r['ramp'] and r['short_with_refinement'] for r in rows),
                     accepted_ramps=sum(c['family']=='ramp' for c in selected),
                     accepted_short=sum(c['family']=='short' for c in selected),mixed=True)
    if opt.grid!=8:stats.update(grid=opt.grid)
    print(stats,flush=True)
    write(RAMP_DIR/'patches.json',dict(stats=stats,changes=selected))


if __name__=='__main__':run()
