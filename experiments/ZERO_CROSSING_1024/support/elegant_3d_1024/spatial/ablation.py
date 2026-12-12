"""Same-pose controls on the individual accepted windows, all other routes frozen."""
from __future__ import annotations
from skew import *
import argparse, csv


def vertical(w,idx,radius,prune=False,return_pieces=False):
    """One ordinary R15 S-lift, positioned before or after a planar arc."""
    dz=w.end[2]-w.start[2]
    theta=math.acos(1-abs(dz)/30)
    width=30*math.sin(theta)
    setback=radius*w.setback_factor
    a=add(w.start,w.left-setback,w.d)
    b=add(w.end,setback-w.right,w.e)
    if w.left-setback<.025 or w.right-setback<.025:return False
    tag=(w.rid,w.turn)
    for before in [True,False]:
        outgoing=arc_data(add(a,dz if before else 0,K),w.d,w.e,radius,'planar_arc')
        other=(b,w.end) if before else (w.start,a)
        fixed=[outgoing,dict(kind='line3',start=other[0],end=other[1])]
        if idx.clashes(list(spatial_pieces(fixed,tag))):continue
        d=w.d if before else w.e
        p,q=(w.start,add(a,dz,K)) if before else (add(b,-dz,K),w.end)
        remaining=dot(sub(q,p),d)-width
        if remaining<.05:continue
        m=add(scale(d,math.cos(theta)),math.copysign(math.sin(theta),dz),K)
        n=max(1,math.ceil((remaining-.05)/.125))
        def positions(first,last):
            # All moves in [first,last] contain the same prefix and suffix.
            # A clash there excludes the whole interval at once.
            if prune and last-first>=6:
                a=add(p,.025+(remaining-.05)*first/n,d)
                b=add(q,-.025-(remaining-.05)*(n-last)/n,d)
                stubs=[dict(kind='line3',start=p,end=a),dict(kind='line3',start=b,end=q)]
                if idx.clashes(list(spatial_pieces(stubs,tag))):return
                middle=(first+last)//2
                yield from positions(first,middle)
                yield from positions(middle+1,last)
            else:
                yield from range(first,last+1)
        for j in positions(0,n):
            start=add(p,.025+(remaining-.05)*j/n,d)
            up=arc_data(start,d,m,R,'vertical_arc')
            down=arc_data(up['end'],m,d,R,'vertical_arc')
            trial=[dict(kind='line3',start=p,end=start),up,down,dict(kind='line3',start=down['end'],end=q)]
            if not idx.clashes(list(spatial_pieces(trial,tag))):
                if return_pieces:return trial+fixed if before else list(reversed(fixed))+trial
                return True
    return False


def run(folder):
    records=read(folder/'patches.json')
    parents=get_board(parent_file(folder,records))
    index=Index(pieces(parents))
    rows=[]
    for c in records['changes']:
        rid=c['route_id']
        win=Window.from_parts(parents[rid-1],c['first_part'],c['old_turn_part'],c['last_part'])
        tag=(rid,win.turn)
        def feasible(x):
            return x is not None and not index.clashes(list(spatial_pieces(x,tag)))
        require(feasible(c['pieces']),f'candidate collision {rid}')
        rows.append(dict(route_id=rid,first=win.lo,last=win.hi,
                         old_lifts=c['replaced_lifts'],
                         vertical_r15=vertical(win,index,15.),
                         vertical_matched_setback=vertical(win,index,c['setback_radius_mm']),
                         inclined_full_turn=feasible(win.make(0,win.turn_deg,c['biarc_radius_mm'])),
                         inclined_subturn=True,span_deg=c['angular_span_deg'],
                         selected_entire_turn=abs(c['angular_span_deg']-win.turn_deg)<1e-8,
                         skew_radius=c['biarc_radius_mm'],new_lifts=1,
                         delta_length_mm=-c['length_saved_mm']))
    with (folder/'ablation.csv').open('w',encoding='utf-8-sig',newline='') as f:
        fields='route_id first last old_lifts vertical_r15 vertical_matched_setback inclined_full_turn inclined_subturn span_deg selected_entire_turn skew_radius new_lifts delta_length_mm'.split()
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    result=dict(scope='Only accepted windows, individually checked against the original unmodified board. '
                'The vertical alternatives sample all available positions with gaps <=0.125 mm and '
                '0.025 mm end pads on either straight. Negative is not a proof of impossibility. '
                'inclined_subturn counts the variable-span search, including selected_entire_turn full spans.',
                selected_windows=len(rows),vertical_either=sum(r['vertical_r15'] or r['vertical_matched_setback'] for r in rows),
                **{k:sum(r[k] for r in rows) for k in ('old_lifts','vertical_r15','vertical_matched_setback',
                'inclined_full_turn','inclined_subturn','selected_entire_turn','new_lifts')})
    write(folder/'ablation.json',result)
    print(folder,result,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folders',type=Path,nargs='+')
    for folder in parser.parse_args().folders:
        run(folder)
