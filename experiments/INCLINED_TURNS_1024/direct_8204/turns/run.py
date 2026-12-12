"""Final geometry and paired ablation for one new 1024-route input.

python -B turns/run.py --source BOARD --out CHECKPOINT [--deep]
python -B turns/run.py --source BOARD --out CHECKPOINT --verify
"""
import argparse,csv,io
from turns import *


def bracket(index,spans):
    """Min 3D centerline gap to any other route, certified to 0.1 um.

    Exclude far pairs with outward XY and Z bounds. Adaptive arc-to-chord tests
    prove the lower bound; a point on each curve supplies the upper bound.
    The caller already established >= 0.05 mm by continuous clearance tests.
    """
    rid=spans[0].tag[0]
    lo=.05;hi=math.inf;radius=.1001;other=None
    while not math.isfinite(hi):
        pairs=[]
        for q in spans:
            a,b,c,d=g.bounds(q)
            query=g.shapely.box(a-radius,b-radius,c+radius,d+radius)
            for j in index.tree.query(query):
                p=index.parts[j]
                if p.tag[0]==rid or max(p.lo-q.hi,q.lo-p.hi)>radius*2000:continue
                pairs.append((q.arc,p.arc,p.tag[0]))
        for a,b,k in pairs:
            hit=g.compare(a,b,min(radius,hi),index.counts)
            if hit and hit['witness_upper_mm']<hi:hi,other=hit['witness_upper_mm'],k
        if hi>radius:hi=math.inf;radius*=2
        require(radius<500,'no nearest route')
    for _ in range(26):
        if hi-lo<.0001:break
        mid=(hi+lo)/2
        for a,b,k in pairs:
            hit=g.compare(a,b,mid,index.counts)
            if hit:
                if hit['witness_upper_mm']<hi:hi,other=hit['witness_upper_mm'],k
                break
        else:lo=mid
    require(lo<=hi and hi-lo<.0001,'unresolved nearest distance')
    return dict(lower_um=math.floor(lo*1.e7)/1.e4,upper_um=math.ceil(hi*1.e7)/1.e4,
                witness_route=other)


def graph(options):
    pieces=[local_path(x) for x in options]
    cross=[];overlap=[]
    for i,a in enumerate(options):
        require(a['id']==i,'candidate indexes')
        idx=Frozen(pieces[i])
        for j in range(i+1,len(options)):
            b=options[j]
            if a['route_id']==b['route_id']:
                if a['first']<=b['last'] and b['first']<=a['last']:overlap.append((i,j))
            elif idx.clashes(pieces[j]):cross.append((i,j))
    arms={mode:exact(options,cross,families) for mode,families in FAMILIES.items()}
    return dict(cross_edges=cross,overlapping_intervals=overlap,groups=arms)


def compare_text(path,text,verify):
    if not verify:path.write_text(text,encoding='utf-8',newline='')
    require(path.read_bytes().decode('utf-8')==text,'mismatch '+str(path))


def save(path,obj,verify,pretty=False):
    text=json.dumps(obj,indent=1 if pretty else None,ensure_ascii=False,
                    separators=(',',': ' if pretty else ':'),allow_nan=False)
    compare_text(path,text,verify)


def table(path,rows,verify,default_fields=()):
    out=io.StringIO()
    writer=csv.DictWriter(out,fieldnames=list(rows[0]) if rows else default_fields,lineterminator='\n')
    writer.writeheader();writer.writerows(rows)
    compare_text(path,'\ufeff'+out.getvalue(),verify)


def validate(source,folder,options,picked,sig,verify):
    if not verify:folder.mkdir(exist_ok=True,parents=True)
    path=folder/'routes_ramp.json'
    save(path,apply(source,options,picked),verify)
    result=read(path)
    require(len(result['routes'])==1024,'route count')
    parts=[];rows=[]
    by=defaultdict(list)
    for i in picked:by[options[i]['route_id']].append(options[i])
    for a,b in zip(source['routes'],result['routes']):
        rid=a['route_id']
        before=metrics(a,a)
        spans=list(M.expand(b));parts.extend(spans)
        after=M.profile(b,spans,a)
        local=by[rid]
        curved=[q.arc for q in spans if q.tag[-1] in ('tilted_arc','inclined_arc')]
        for metric,key,scale in [('lifts','lifts_saved',1),('total_abs_dz_mm','vertical_saved_um',1000),
                                 ('length_mm','length_saved_mm',1),('total_turning_rad','turn_saved_rad',1)]:
            require(abs(before[metric]-after[metric]-sum(x[key] for x in local)/scale)<EPS,'metric '+metric)
        n_turns=len({q.tag[1] for q in spans if q.tag[-1] in ('tilted_arc','inclined_arc')})
        require(n_turns==sum(o['family'] not in CONTROL for o in local),'turn accounting')
        rows.append(dict(**after,through_ramps=sum(p['kind']=='through_ramp' for p in b['parts']),
                         simultaneous_turns=n_turns,turning_height_um=1000*sum(abs(x.q[2]-x.p[2]) for x in curved),
                         old_lifts=before['lifts'],old_length_mm=before['length_mm'],
                         old_total_abs_dz_mm=before['total_abs_dz_mm'],old_turning_rad=before['total_turning_rad']))
    require({x.lo/2000 for x in parts if x.lo==x.hi}==g.LEVELS,'20 heights')
    clear=M.g.clearance(parts)
    require(clear['pass_'],clear['examples'])
    fields={k:sum(r[k] for r in rows) for k in rows[0] if k not in ('route_id','max_position_error_mm','max_unit_tangent_error')}
    result=dict(**fields,experimental_geometry_pass=True,g3_compatible=False,optical_loss_evaluated=False,
                routes=len(rows),port_poses=2*len(rows),same_plane_crossings=0,distinct_levels=20,
                min_3d_radius_mm=min(q.arc.radius for q in parts if q.arc.center),
                max_position_error_mm=max(x['max_position_error_mm'] for x in rows),
                max_unit_tangent_error=max(x['max_unit_tangent_error'] for x in rows),
                max_route_lifts=max(r['lifts'] for r in rows),no_lift=sum(r['lifts']==0 for r in rows),
                at_most_two=sum(r['lifts']<=2 for r in rows),three_to_two=sum(r['lifts']==2 and r['old_lifts']==3 for r in rows),
                changed_routes=sum(r['lifts']<r['old_lifts'] for r in rows),
                clearance=clear,source_sha256=sig,board_sha256=sha(path),selected=list(picked))
    save(folder/'validation.json',result,verify,True)
    table(folder/'routes.csv',rows,verify)
    return result,Frozen(parts)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--verify',action='store_true')
    ap.add_argument('--reuse',action='store_true')
    ap.add_argument('--deep',action='store_true')
    ap.add_argument('--step',type=int,default=None)
    ap.add_argument('--grid',type=int,default=None)
    args=ap.parse_args()
    out=args.out;verify=args.verify;start=time.perf_counter()
    source=args.source/'routes_spatial.json' if args.source.is_dir() else args.source
    require(out.resolve()!=source.parent.resolve(),'separate source and output')
    report=read(source.parent/'validation.json')
    sig=sha(source)
    require(report['experimental_geometry_pass'] and report['board_sha256']==sig,'source verification')
    board=read(source)
    routes=board['routes']
    require([x['route_id'] for x in routes]==list(range(1,1025)),'expected sorted IDs 1..1024')
    require(all(p['kind'] in ('flat','transition') for r in routes for p in r['parts']),'require ordinary input')
    index=Frozen(q for r in routes for q in M.expand(r))
    cfg=dict(grid=args.grid or (16 if args.deep else 8),step=args.step or (5 if args.deep else 10),
             deep=args.deep,maximum=max(sum(x['kind']=='transition' for x in r['parts']) for r in routes))
    require(cfg['step']>=1 and cfg['grid']>=1,'positive grid sizes')
    manifest=out/'catalogue.json'
    if not verify and not args.reuse:
        bank=generate(board,index,cfg)
        bank['source_sha256']=sig
        out.mkdir(exist_ok=True,parents=True)
        save(manifest,bank,False)
    bank=read(manifest)
    require(bank['source_sha256']==sig,'source changed')
    options=bank['options']
    for o in options:
        r=routes[o['route_id']-1]
        measures=measure(r,o,metrics(r,r),index)
        require(measures and all(o[k]==v for k,v in measures.items()),'candidate changed')
    proof=graph(options);arms=proof['groups']
    proof['catalogue_sha256']=sha(manifest)
    save(out/'selection.json',proof,verify,True)
    results={};idx={}
    for mode in ('control','open'):
        target=out/'control' if mode=='control' else out
        results[mode],idx[mode]=validate(board,target,options,arms[mode]['picked'],sig,verify)
        require(results[mode]['old_lifts']==report['lifts'],'source lift count')
    stats=[]
    for k,x in enumerate(options):
        row={a:b for a,b in x.items() if a!='parts'}
        row.update({mode:int(k in arms[mode]['picked']) for mode in arms})
        for mode,tree in [('frozen',index),*idx.items()]:
            hit=bracket(tree,local_path(x)) if mode=='frozen' or row[mode] else {}
            for field in ['lower_um','upper_um','witness_route']:
                row[mode+'_'+field]=hit.get(field,'')
        stats.append(row)
    windows=bank['windows']
    table(out/'windows.csv',windows,verify,['route_id','first','last'])
    table(out/'options.csv',stats,verify,['id','route_id','first','last','family'])
    by_arm={name:dict(saved_lifts=value['score'][0],lifts=report['lifts']-value['score'][0],
                      selected=len(value['picked']),families=Counter(options[k]['family'] for k in value['picked']))
            for name,value in arms.items()}
    old=results['control'];new=results['open']
    require(old['simultaneous_turns']==0 and old['lifts']>=new['lifts'],'bad control')
    delta=dict(source_sha256=sig,settings=bank['settings'],initial_lifts=report['lifts'],arms=by_arm,
               incremental_lifts_saved=old['lifts']-new['lifts'],selected_turn_lifts=new['simultaneous_turns'],
               selected_turn_travel_um=new['turning_height_um'],incremental_length_saved_mm=old['length_mm']-new['length_mm'],
               incremental_dz_saved_mm=old['total_abs_dz_mm']-new['total_abs_dz_mm'],
               windows=len(windows),candidates=len(options),
               window_eligibility=Counter(('both' if r['control'] and r['open_turn'] else
                              'control_only' if r['control'] else 'turn_only' if r['open_turn'] else 'neither')
                                             for r in windows),
               selection_sha256=sha(out/'selection.json'),control_sha256=old['board_sha256'],open_sha256=new['board_sha256'],
               scope='Same frozen input. Exact selection on the recorded discrete candidates only. '
                     'Control permits slope changes on straight projections, including long ramps. '
                     'Treatment also permits inclined arcs. Only control and open boards are exported and audited.')
    save(out/'ablation.json',delta,verify,True)
    print(delta,'elapsed',round(time.perf_counter()-start,2),'s',flush=True)


if __name__=='__main__':main()
