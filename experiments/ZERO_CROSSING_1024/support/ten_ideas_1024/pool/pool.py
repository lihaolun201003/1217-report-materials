"""Whole-route replacement from independently validated layouts.

Run python -B pool.py to reproduce the archive or add --verify to check it
without writing files. Only hybrid_blong routes whose replacement is strictly
better in lift count and no longer in 3D may move. The optimization is exact
over this restricted, frozen-neighbor pool only.
"""
import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
E = ROOT.parents[1]/'elegant_3d_1024'
REF = E/'spatial/hybrid_blong'
BASE = E/'runs/cold2blong'
DONORS = ('cold2b170 cold2low cold2bfew cold2long cold2short cold2b cold2bsmooth '
          'cold2a170 cold2a cold2balance cold2few cold2gentle cold2light cold2smooth '
          'hybrid_few short slant_min').split()
sys.path.insert(0,str(E/'spatial'))
import audit as a
from skew import require, read, sha, Index, write


def load(name):
    spatial = name in ('hybrid_blong','hybrid_few','short','slant_min')
    d = E/('spatial' if spatial else 'runs')/name
    report = read(d/'validation.json')
    file = d/('routes_spatial.json' if spatial else 'routes_l3d.json')
    digest = sha(file)
    require(report['board_sha256' if spatial else 'geometry_sha256']==digest, name)
    require(report['experimental_geometry_pass' if spatial else 'zero_crossing_pass'],name)
    routes = sorted(read(file)['routes'],key=lambda r:r['route_id'])
    require([r['route_id'] for r in routes]==list(range(1,1025)),name)
    return routes, digest


def metrics(route):
    n=0
    length=0.
    dz=0.
    for p in route['parts']:
        if p['kind']=='skew_turn':
            length+=sum(map(a.length,p['pieces']))
            dz+=abs(p['pieces'][-1]['end'][2]-p['pieces'][0]['start'][2])
            n+=1
        else:
            length+=a.length(p)
            if p['kind']=='transition':
                dz+=abs(p['z1']-p['z0'])
                n+=1
    return n,length,round(dz*1000)


def canonical(r):
    out={k:r[k] for k in a.IDENTITY}
    keys={'flat':('kind','z_mm','primitives'),
          'transition':('kind','start','end','direction','z0','z1','radius_mm','length_mm'),
          'skew_turn':('kind','pieces')}
    out['parts']=[{k:p[k] for k in keys[p['kind']]} for p in r['parts']]
    return out


def search(ref):
    index=Index(x for r in ref for x in a.expand(r))
    old=[metrics(r) for r in ref]
    stats={}
    options=[]
    seen=set()
    for name in DONORS:
        routes,h=load(name)
        s=dict(geometry_sha256=h,lower_lifts=0,clear_against_frozen=0,clear_and_no_longer=0,added=0)
        stats[name]=s
        for r,o,(n0,l0,d0) in zip(routes,ref,old):
            require(all(r[k]==o[k] for k in a.IDENTITY),'Identity')
            n,l,d=metrics(r)
            if n>=n0:continue
            s['lower_lifts']+=1
            geom=canonical(r)
            spans=list(a.expand(geom))
            if index.clashes(spans,margin=.05):continue
            s['clear_against_frozen']+=1
            if l>l0+1e-9:continue
            s['clear_and_no_longer']+=1
            key=json.dumps(geom,sort_keys=True)
            if key in seen:continue
            seen.add(key)
            s['added']+=1
            record=dict(route_id=r['route_id'],source=name,lifts_before=n0,lifts_after=n,
                        saved_lifts=n0-n,saved_length_mm=l0-l,saved_abs_dz_um=d0-d)
            options.append((record,geom,spans))
    # Either two variants represent the same net or the two new geometries
    # must clear each other. Each has already cleared all untouched routes.
    conflicts=[]
    for i,(info,_,ps) in enumerate(options):
        idx=Index(ps)
        for j,(other,_,qs) in enumerate(options[:i]):
            if info['route_id']==other['route_id'] or idx.clashes(qs,margin=.05):
                conflicts.append([j,i])
    def score(ids):
        return tuple(sum(options[i][0][k] for i in ids)
                     for k in ('saved_lifts','saved_abs_dz_um','saved_length_mm'))
    best=[]
    def branch(i,chosen):
        nonlocal best
        if i==len(options):
            if score(chosen)>score(best):best=chosen
            return
        branch(i+1,chosen)
        if not any(j in chosen and k==i for j,k in conflicts):
            branch(i+1,chosen+[i])
    branch(0,[])
    board=ref.copy()
    for i in best:
        info,r,_=options[i]
        board[info['route_id']-1]=r
    summary=dict(sources=stats,candidates=[x[0] for x in options],conflicts=conflicts,
                 selected_indices=best,selected=[options[i][0] for i in best],
                 saved_lifts=score(best)[0],saved_abs_dz_um=score(best)[1],saved_length_mm=score(best)[2])
    return dict(schema='inclined_biarc_board_v1',units='mm',routes=board),summary


def main(verify):
    ref,h=load('hybrid_blong')
    base,h0=load('cold2blong')
    board,summary=search(ref)
    path=ROOT/'routes_spatial.json'
    if not verify:
        path.write_text(json.dumps(board,separators=(',',':'),ensure_ascii=False,allow_nan=False),encoding='utf-8')
    require(read(path)==board,'Board differs from deterministic reconstruction')
    # Original audit counts only ordinary transitions on the reference side.
    # Use the unchanged conventional ancestor here. Separately compare against
    # the actual mixed board below, including its inclined arcs in both totals.
    rows,v=a.audit(read(path)['routes'],base)
    require(v['experimental_geometry_pass'],'clearance')
    v.update(board_sha256=sha(path),audit_parent='runs/cold2blong',audit_parent_sha256=h0,
             audit_sha256=sha(E/'spatial/audit.py'))
    for r,row in zip(ref,rows):
        n,l,d=metrics(r)
        require(row['lifts']<=n and row['length_mm']<=l+1e-7,'Per-route regression from hybrid_blong')
        row.update(hybrid_lifts=n,hybrid_length_mm=l,hybrid_abs_dz_mm=d/1000)
    summary.update(parent='spatial/hybrid_blong',parent_sha256=h,geometry_sha256=sha(path),
                   before=sum(r['hybrid_lifts'] for r in rows),after=v['lifts'],
                   before_length_mm=sum(r['hybrid_length_mm'] for r in rows),after_length_mm=v['length_mm'],
                   before_abs_dz_mm=round(sum(r['hybrid_abs_dz_mm'] for r in rows),6),
                   after_abs_dz_mm=round(v['total_abs_dz_mm'],6),crossings=v['same_plane_crossings'],
                   total_screened=sum(x['lower_lifts'] for x in summary['sources'].values()),
                   total_frozen_clear=sum(x['clear_against_frozen'] for x in summary['sources'].values()))
    require(summary['before']-summary['after']==summary['saved_lifts'],'Count')
    require(abs(summary['before_length_mm']-v['length_mm']-summary['saved_length_mm'])<1e-6,'Length')
    require(round((summary['before_abs_dz_mm']-summary['after_abs_dz_mm'])*1000)==summary['saved_abs_dz_um'],'Travel')
    if verify:
        require(read(ROOT/'summary.json')==summary and read(ROOT/'validation.json')==v,'Reports changed')
    else:
        write(ROOT/'summary.json',summary)
        write(ROOT/'validation.json',v)
        with (ROOT/'routes.csv').open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    print({k:x for k,x in summary.items() if k not in ('sources','candidates')})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    main(parser.parse_args().verify)
