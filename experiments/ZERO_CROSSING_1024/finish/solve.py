"""Optimize verified routes_spatial.json input and check every exported segment."""
import argparse,csv,json,time
from catalogue import EX,Path,load_source,run,require,write,read,sha,Frozen,geometry,au
from select_moves import optimize
from check_finish import audit,apply,measure,g
import optimality


def save_or_verify(path,data,verify):
    serial=json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False)
    if not verify:path.write_text(serial,encoding='utf-8')
    require(read(path)==json.loads(serial),'replay mismatch '+str(path))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,default=EX/'ten_ideas_1024/corridor/narrow')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--grid',type=int,default=8)
    ap.add_argument('--deep',action='store_true')
    ap.add_argument('--maximum',type=int,default=8)
    ap.add_argument('--reuse',action='store_true',help='Use previously built catalogue')
    ap.add_argument('--verify',action='store_true',help='Read-only exact selection, geometry, continuous clearance replay')
    args=ap.parse_args()
    source=args.source
    out=args.out
    start=time.perf_counter()
    board,sig=load_source(source)
    require(out.resolve()!=(source if source.is_dir() else source.parent).resolve(),'distinct output')
    require(args.grid>0 and args.maximum>=2,'parameters')
    if not args.reuse and not args.verify:run(source,out,args.grid,args.deep,args.maximum)
    bank=read(out/'catalogue.json')
    require(sig==bank['source_sha256'],'catalogue input')
    options=bank['options']
    idx=Frozen(p for r in board['routes'] for p in au.expand(r))
    by={r['route_id']:r for r in board['routes']}
    frozen={r['route_id']:r for r in read(g.BASEFILE)['routes']}
    for x in options:
        key=x['route_id'],x['first'],x['last']
        require(not idx.clashes(geometry(x['pieces'],key,x['family'])),'candidate conflict')
        r=by[x['route_id']]
        alt=apply(dict(routes=[r]),options,[x['id']])['routes'][0]
        a,b=[measure(row,frozen[key[0]])[0] for row in (r,alt)]
        for metric,weight in [('lifts','lifts_saved'),('length_mm','length_saved_mm'),
                              ('total_abs_dz_mm','vertical_saved_um')]:
            gain=x[weight]/(1000 if metric=='total_abs_dz_mm' else 1)
            require(gain>=-1e-8 and abs(a[metric]-b[metric]-gain)<1e-7,'candidate weight')
    proof=optimize(options)
    proof.update(catalogue_sha256=sha(out/'catalogue.json'))
    save_or_verify(out/'certificate.json',proof,args.verify)
    if args.verify and not (out/'upper.json').exists():
        optimality.verify(options,proof,optimality.issue(options,proof))
    else:
        optimality.validate(out,not args.verify)
    picked=proof['arms']['all']['picked']
    result=apply(board,options,picked)
    fn=out/'routes_finish.json'
    save_or_verify(fn,result,args.verify)
    rows,report=audit(board,read(fn),options,picked)
    report.update(source_sha256=sig,board_sha256=sha(fn),certificate_sha256=sha(out/'certificate.json'),
                  options=len(options),locally_optimal_saved_lifts=proof['arms']['all']['score'][0])
    if args.verify and 'reversals' not in read(out/'validation.json'):
        for field in ['reversals','old_reversals','longer','more_lifts','no_lift','at_most_two']:
            report.pop(field)
    save_or_verify(out/'validation.json',report,args.verify)
    if not args.verify:
        write(out/'validation.json',report)
        with (out/'routes.csv').open('w',encoding='utf-8-sig',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader();writer.writerows(rows)
    print(report,flush=True)
    print({k:m['score'] for k,m in proof['arms'].items()},round(time.perf_counter()-start,2),'s')


if __name__=='__main__':main()
