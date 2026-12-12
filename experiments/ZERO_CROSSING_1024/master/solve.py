"""Exact whole-route assignment from multiple validated 1024-route archives.

python -B solve.py OUT BOARD_DIR [BOARD_DIR ...]
python -B solve.py OUT --verify
"""
import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
EXP = HERE.parent/'support'
sys.path.insert(0,str(EXP/'ten_ideas_1024/ramp'))
import ramp as g
from ramp import np, shapely, read, write, sha, require

EPS = 1.e-7


def through_spans(rid,part,seq):
    """Independently decode monotone ramps with turns between vertical end arcs."""
    code={'vertical_arc':'v','line3':'l','tilted_arc':'t'}
    pattern=''.join(code[x['kind']] for x in seq)
    require(re.fullmatch(r'v{1,2}l(?:t{1,2}l)*v{1,2}',pattern),'through ramp sequence')
    a,b=seq[0]['start'],seq[-1]['end']
    dz=b[2]-a[2]
    require(0<abs(dz)<=.45+EPS,'through ramp height')
    middle=seq[pattern.rindex('l')]['end'][2]-seq[pattern.index('l')]['start'][2]
    require(abs(middle)>=max(.05,.25*abs(dz))-EPS,'through ramp central height')
    for k,x in enumerate(seq):
        tag=rid,part,k,x['kind']
        p,q=tuple(x['start']),tuple(x['end'])
        require((q[2]-p[2])*dz>0,'nonmonotone through ramp')
        if x['kind']=='line3':
            horizontal=math.dist(p[:2],q[:2])
            require(horizontal>0 and abs(q[2]-p[2])/horizontal>=.0005-EPS,'through ramp slope')
            segment=g.Span(p,q)
        else:
            c=tuple(x['center'])
            segment=g.Span(p,q,c,x['radius_mm'],x['sweep_rad'])
            n=g.unit(g.cross(g.sub(p,c),g.sub(q,c)))
            if x['kind']=='vertical_arc':
                require(segment.radius==15. and abs(n[2])<EPS,'through ramp vertical arc')
            else:
                require(abs(n[2])>1e-10 and math.hypot(*n[:2])>1e-10,'through ramp tilted arc')
            # Check the original circle, its extrema and Z monotonicity
            # before using bisected chords for the continuous clearance test.
            g.validate_piece(g.Piece(tag,segment,math.floor(2000*min(p[2],q[2])),
                                      math.ceil(2000*max(p[2],q[2]))))
        stack=[segment]
        while stack:
            s=stack.pop()
            if s.angle>math.pi/15:
                stack.extend(reversed(s.split()))
            else:
                lo=math.floor(2000*min(s.p[2],s.q[2]))
                hi=math.ceil(2000*max(s.p[2],s.q[2]))
                yield g.Piece(tag,s,lo,hi)


def expand(route):
    for i,x in enumerate(route['parts']):
        rid = route['route_id']
        if x['kind'] == 'through_ramp':
            yield from through_spans(rid,i,x['pieces'])
        elif x['kind'] == 'long_ramp':
            seq = x['pieces']
            pattern = ''.join(p['kind'][0] for p in seq)
            require(pattern in ('vlv','lvlv','vlvl','lvlvl'),'ramp sequence')
            u = pattern.index('v')
            a,b = seq[0]['start'],seq[-1]['end']
            d = g.unit((*g.sub2(b,a),0.))
            require(0 < abs(a[2]-b[2]) <= .45+EPS,'ramp height')
            for k,xp in enumerate(g.spans((rid,i,i),seq)):
                obj = seq[k]
                if k in (u,u+2):
                    require(obj['kind']=='vertical_arc' and obj['radius_mm']==15. and xp.arc.center,'ramp arcs')
                else:
                    require(obj['kind']=='line3' and xp.arc.center is None,'ramp lines')
                dv = xp.arc.q[2]-xp.arc.p[2]
                require(dv*(b[2]-a[2])>0 if u<=k<=u+2 else abs(dv)<1e-10,'monotonic ramp')
                delta = g.unit(g.sub(xp.arc.q,xp.arc.p))
                require(g.dot(delta,d)>0 and abs(g.dot(delta,g.cross(g.K,d)))<EPS,'ramp direction')
                if xp.arc.center:
                    v,w,_ = g.validate_piece(xp)
                    require(all(g.dot(z,d)>0 and abs(g.dot(z,g.cross(g.K,d)))<EPS for z in (v,w)),
                            'ramp arc plane')
                yield xp
        else:
            for xp in g.expand(dict(route_id=rid,parts=[x])):
                xp.tag=(rid,i,*xp.tag[2:])
                yield xp


def profile(route,spans,ref):
    rid = route['route_id']
    require(all(route[k]==ref[k] for k in g.IDENTITY),'net identity')
    start,end = ref['parts'][0],ref['parts'][-1]
    prev = g.endpoints(start)[0]
    tangent = g.unit(g.sub((*start['primitives'][0]['p1'],start['z_mm']),prev))
    steps = []
    length=height=turn=gap=dt=0.
    levels=set()
    moving=False
    for x in spans:
        a=x.arc
        require(all(-EPS<=p[0]<=150+EPS and -EPS<=p[1]<=150+EPS and -.35-EPS<=p[2]<=.65+EPS
                    for p in (a.p,a.q)),'outside board')
        if a.center is None and x.lo!=x.hi:
            require(route['parts'][x.tag[1]]['kind'] in ('long_ramp','through_ramp'),'unclassified incline')
            v=w=g.unit(g.sub(a.q,a.p))
            ds=math.dist(a.p,a.q)
        else:
            v,w,ds=g.validate_piece(x)
        gap=max(gap,math.dist(prev,a.p))
        dt=max(dt,math.dist(tangent,v))
        prev,tangent=a.q,w
        length+=ds
        turn+=a.angle
        if x.lo==x.hi:
            require(x.lo/2000 in g.LEVELS and abs(a.p[2]-x.lo/2000)<EPS,'invalid level')
            levels.add(x.lo)
            moving=False
        else:
            dz=a.q[2]-a.p[2]
            if not moving:
                steps.append(0.)
                moving=True
            require(dz!=0 and steps[-1]*dz>=0,'height reversal')
            steps[-1]+=dz
            height+=abs(dz)
            require(abs(steps[-1])<=.45+EPS,'oversize transition')
    target=g.endpoints(end)[1]
    vec=g.unit(g.sub(target,(*end['primitives'][-1]['p0'],end['z_mm'])))
    gap=max(gap,math.dist(prev,target))
    dt=max(dt,math.dist(tangent,vec))
    require(max(gap,dt)<EPS,f'gap on {rid}')
    require(len(steps)==sum(p['kind']!='flat' for p in route['parts']),'ambiguous lift count')
    return dict(route_id=rid,lifts=len(steps),length_mm=length,total_abs_dz_mm=height,
                total_turning_rad=turn,max_position_error_mm=gap,max_unit_tangent_error=dt,
                long_ramps=sum(p['kind']=='long_ramp' for p in route['parts']),
                skew_lifts=sum(p['kind']=='skew_turn' for p in route['parts']),
                turnbacks=sum(x*y<0 for x,y in zip(steps,steps[1:])))


@dataclass
class Option:
    sources:list
    route:dict
    spans:list
    stats:dict
    hash:str

    def order(self):
        return (self.stats['lifts'],round(self.stats['total_abs_dz_mm']*1000),
                round(self.stats['length_mm'],9),self.sources[0])


def library(inputs,out):
    original={r['route_id']:r for r in read(g.BASEFILE)['routes']}
    by=[{} for _ in range(1024)]
    records=[]
    for k,source in enumerate(inputs):
        files=[source/f for f in ('routes_finish.json','routes_ramp.json','routes_spatial.json') if (source/f).is_file()]
        require(len(files)==1,f'Expected one route archive in {source}')
        fn=files[0]
        v=read(source/'validation.json')
        h=sha(fn)
        require(v['experimental_geometry_pass'] and v['board_sha256']==h,f'Source evidence {fn}')
        routes=sorted(read(fn)['routes'],key=lambda r:r['route_id'])
        require([r['route_id'] for r in routes]==list(range(1,1025)),'coverage')
        n=0
        for i,r in enumerate(routes):
            digest=hashlib.sha256(json.dumps(r,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
            if digest not in by[i]:
                ps=list(expand(r))
                s=profile(r,ps,original[i+1])
                by[i][digest]=Option([],r,ps,s,digest)
            item=by[i][digest]
            item.sources.append(k)
            n+=item.stats['lifts']
        require(n==v['lifts'],f'Lift mismatch {source} {n}')
        records.append(dict(directory=Path(os.path.relpath(source,out)).as_posix(),
                            file=fn.name,board_sha256=h,lifts=n))
    return [sorted(row.values(),key=Option.order) for row in by],records


def clashes(lib,sel):
    """Only witnessed violations may constrain the mathematical relaxation."""
    selected=[row[j] for row,j in zip(lib,sel)]
    offset_of=[]
    position=0
    for option in selected:
        offset_of.append(position)
        position+=len(option.spans)
    part=[x for item in selected for x in item.spans]
    idx=g.Index(part)
    conflicts={}
    for offset in range(0,len(part),512):
        box=idx.box[offset:offset+512]+np.array([-.08,-.08,.08,.08])
        i,j=idx.tree.query(shapely.box(*box.T))
        i+=offset
        keep=(idx.rid[i]<idx.rid[j]) & (np.maximum(idx.lo[i]-idx.hi[j],idx.lo[j]-idx.hi[i])<100)
        for a,b in zip(i[keep].tolist(),j[keep].tolist()):
            x,y=part[a],part[b]
            m,n=x.tag[0]-1,y.tag[0]-1
            key=(m,sel[m],n,sel[n])
            if key in conflicts:continue
            if set(selected[m].sources).intersection(selected[n].sources):continue
            lim=.08 if x.lo==x.hi==y.lo==y.hi else .05
            hit=g.compare(x.arc,y.arc,lim,idx.counts)
            if hit and hit['status']=='violation':
                conflicts[key]=dict(route_a=m+1,index_a=sel[m],piece_a=a-offset_of[m],
                                    route_b=n+1,index_b=sel[n],piece_b=b-offset_of[n],**hit)
    return conflicts


def minimum(lib,edges):
    """Exact integer lower bound under known conflicts, separated by component."""
    sel=[0]*len(lib)
    calls=0
    graph=defaultdict(set)
    for i,x,j,y in edges:
        graph[i].add(j)
        graph[j].add(i)
    todo=set(graph)
    while todo:
        comp={min(todo)}
        stack=list(comp)
        while stack:
            more=graph[stack.pop()]-comp
            comp.update(more)
            stack.extend(more)
        todo-=comp
        ids=sorted(comp)
        local={r:i for i,r in enumerate(ids)}
        pairs=[(local[i],x,local[j],y) for i,x,j,y in edges if i in comp]
        weights=[[o.stats['lifts'] for o in lib[i]] for i in ids]
        visited=set()
        best_cost=math.inf
        best=None

        def search(key):
            nonlocal best_cost,best,calls
            if key in visited:return
            visited.add(key)
            calls+=1
            cost=sum(ws[k] for ws,k in zip(weights,key))
            if cost>=best_cost:return
            bad=Counter()
            for a,i,b,j in pairs:
                if key[a]==i and key[b]==j:
                    if i+1==len(weights[a]) and j+1==len(weights[b]):return
                    if i+1==len(weights[a]) or j+1==len(weights[b]):
                        k=b if i+1==len(weights[a]) else a
                        search(key[:k]+(key[k]+1,)+key[k+1:])
                        return
                    bad[a]+=1
                    bad[b]+=1
            if not bad:
                best_cost,best=cost,key
                return
            # Every completion must advance at least one of these two sorted
            # domains. Both branches retain all later options, even costlier ones.
            a,b=max(((a,b) for a,i,b,j in pairs if key[a]==i and key[b]==j),
                    key=lambda p:bad[p[0]]+bad[p[1]])
            for k in sorted((a,b),key=lambda k:(weights[k][key[k]+1]-weights[k][key[k]],-bad[k])):
                search(key[:k]+(key[k]+1,)+key[k+1:])

        search((0,)*len(ids))
        require(best is not None,'Inconsistent witnesses')
        for i,k in zip(ids,best):sel[i]=k
    return sel,calls


def solve(out,inputs,verify):
    out=out.resolve()
    if verify and not inputs:
        inputs=[out/item['directory'] for item in read(out/'proof.json')['inputs']]
    require(inputs and all(x.resolve()!=out for x in inputs),'Pass separate sources and output')
    lib,records=library(inputs,out)
    first=sum(row[0].stats['lifts'] for row in lib)
    proof=dict(inputs=records,routewise_lower_bound=first,unique_routes=sum(map(len,lib)),
               indices='Route IDs start at 1. Source, variant and per-route span indices start at 0.',
               method='Minimum integer lifts over all whole-route assignments. '
                      'Only observed strict geometric violations add conflict edges. '
                      'Exact branching excludes one current endpoint of each conflict. '
                      'A fully verified selection matching the relaxed bound closes the proof.',
               domains=[[dict(sources=o.sources,sha256=o.hash,lifts=o.stats['lifts']) for o in row]
                        for row in lib],rounds=[])
    edges={}
    while True:
        sel,calls=minimum(lib,edges)
        chosen=[row[i] for row,i in zip(lib,sel)]
        lb=sum(o.stats['lifts'] for o in chosen)
        added=clashes(lib,sel)
        print('bound',lb,'branches',calls,'new conflicts',len(added),flush=True)
        require(not edges.keys() & added.keys(),'Unresolved known edge')
        proof['rounds'].append(dict(lower_bound=lb,states=calls,witnesses=list(added.values())))
        if not added:break
        edges.update(added)
    proof.update(selected_indices=sel,lower_bound=lb)
    save_result(out,inputs,verify,lib,records,proof,len(edges))


def save_result(out,inputs,verify,lib,records,proof,n_edges):
    first=proof['routewise_lower_bound']
    sel=proof['selected_indices']
    chosen=[row[i] for row,i in zip(lib,sel)]
    lb=proof['lower_bound']
    through=sum(p['kind']=='through_ramp' for item in chosen for p in item.route['parts'])
    schema='through_ramp_board_v1' if through else 'inclined_biarc_and_long_ramp_v1'
    board=dict(schema=schema,units='mm',routes=[x.route for x in chosen])
    fn=out/'routes_ramp.json'
    if not verify:
        out.mkdir(exist_ok=True,parents=True)
        fn.write_text(json.dumps(board,separators=(',',':'),allow_nan=False),encoding='utf-8')
    archived=read(fn)
    require(board==archived,'Board differs from optimal replay')
    spans=[x for r in archived['routes'] for x in expand(r)]
    clear=g.clearance(spans)
    require(clear['pass_'],f"Continuous clearance failed: {clear['examples']}")
    levels={x.lo for x in spans if x.lo==x.hi}
    require({x/2000 for x in levels}==g.LEVELS,'level coverage')
    rows=[]
    for row,o in zip(lib,chosen):
        base=next(z for z in row if 0 in z.sources)
        rows.append(dict(**o.stats,old_lifts=base.stats['lifts'],old_length_mm=base.stats['length_mm'],
                         old_total_abs_dz_mm=base.stats['total_abs_dz_mm'],
                         changed=base.hash!=o.hash,source_index=o.sources[0],variant_index=row.index(o),
                         independent_lower_bound=row[0].stats['lifts']))
    def total(k):return sum(r[k] for r in rows)
    def worst(k):return max(r[k] for r in rows)
    proof['board_sha256']=sha(fn)
    proof['upper_bound']=total('lifts')
    require(proof['upper_bound']==lb,'Bound mismatch')
    if not verify:write(out/'proof.json',proof)
    require(read(out/'proof.json')==json.loads(json.dumps(proof)),'Proof mismatch')
    report=dict(experimental_geometry_pass=True,board_sha256=sha(fn),proof_sha256=sha(out/'proof.json'),
                exact_library_optimum=True,objective='lift count over these input whole routes only',
                routewise_lower_bound=first,lower_bound=lb,upper_bound=lb,witnessed_conflicts=n_edges,
                input_boards=len(inputs),unique_variants=proof['unique_routes'],routes=len(rows),
                port_poses=2048,distinct_levels=len(levels),same_plane_crossings=0,clearance=clear,
                min_radius_mm=min(x.arc.radius for x in spans if x.arc.center),
                max_position_error_mm=worst('max_position_error_mm'),max_unit_tangent_error=worst('max_unit_tangent_error'),
                max_route_lifts=worst('lifts'),changed_routes=total('changed'),long_ramps=total('long_ramps'),
                skew_lifts=total('skew_lifts'),turnbacks=total('turnbacks'),reversals=total('turnbacks'),
                no_lift=sum(r['lifts']==0 for r in rows),at_most_two=sum(r['lifts']<=2 for r in rows),
                min_3d_radius_mm=min(x.arc.radius for x in spans if x.arc.center),g3_compatible=False,
                optical_loss_evaluated=False,reference_sha256=records[0]['board_sha256'],
                routes_with_more_lifts=sum(r['lifts']>r['old_lifts'] for r in rows),
                routes_with_more_length=sum(r['length_mm']>r['old_length_mm']+EPS for r in rows),
                routes_with_more_travel=sum(r['total_abs_dz_mm']>r['old_total_abs_dz_mm']+EPS for r in rows),
                **{k:total(k) for k in ('old_lifts','lifts','old_length_mm','length_mm','old_total_abs_dz_mm',
                                         'total_abs_dz_mm','total_turning_rad')})
    if through:
        report['through_ramps']=through
    if not verify:
        write(out/'validation.json',report)
        with (out/'routes.csv').open('w',encoding='utf-8-sig',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    require(report==read(out/'validation.json'),'Validation mismatch')
    print('optimum',lb,'source',report['old_lifts'],'changed',total('changed'),'length',total('length_mm'))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    parser.add_argument('inputs',type=Path,nargs='*')
    parser.add_argument('--verify',action='store_true')
    opt=parser.parse_args()
    solve(opt.out,opt.inputs,opt.verify)
