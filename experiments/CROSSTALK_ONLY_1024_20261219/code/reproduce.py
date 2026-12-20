"""Offline-by-default entry point. No solver invocation without --run-native.
Set XT_SCRATCH to an isolated work directory for a clean, from-source rebuild."""
from paths_xt import *
import argparse,subprocess,concurrent.futures
def sources_and_controls(run_native,workers):
    import sources,fields,shallow,bridge,crossing,proximity
    sources.prep()
    for key in crossing.OLD_REPLAY:
        p=CACHE/(key+'.pair.json')
        if not p.exists() or obj(p)['code']!=fields.CODEHASH:fields.pair(key)
    def cpu():
        import cpu_checks
        # Reuse all completed controls. The FEM solver can request its own internal team.
        cpu_checks.main([],True)
    def gpu():
        import native
        native.runplan([],True,5400)
        require(all((CACHE/(item[0]+'.pair.json')).exists() for item in native.PLAN),'inspect control_log.jsonl')
    def model():
        plan=shallow.DEST/'plan.json';projected=shallow.DEST/'projected.json'
        valid=False
        if plan.is_file() and projected.is_file():
            meta=obj(plan)
            valid=(meta['code']==shallow.HASH and quick_check(meta['inputs']) and
                   len(obj(projected)['rows'])==2*sum(len(g['members']) for g in meta['groups']))
        if not valid:shallow.batch([],workers)
        check=all((shallow.DEST/f"g{g['idx']:02d}_{t}.json").exists() and
                  obj(shallow.DEST/f"g{g['idx']:02d}_{t}.json")['code']==shallow.HASH
                  for g in bridge.controls() for t in ['M','F'])
        if not check:bridge.run()
    def priority_checks():
        import hotspots
        from cpu_checks import execute
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(execute,hotspots.create()))
    if run_native:
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as t:
            compute=t.submit(model);controls=t.submit(gpu);ports=t.submit(cpu)
            compute.result();priority_checks()
            controls.result();ports.result()
    else:
        model()
    proximity.nativeread(complete=True)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--from-fields',action='store_true',help='Rebuild SQLite and directed arrays from original source and existing native receipts')
    parser.add_argument('--run-native',action='store_true',help='Only with --from-fields: launch missing paired controls on a licensed local installation')
    parser.add_argument('--verify-only',action='store_true',help='No regeneration. Verify existing portable files')
    parser.add_argument('--workers',type=int,default=2,choices=(1,2,3,4))
    parser.add_argument('--no-render',action='store_true',help='Skip proof PNG export only')
    opts=parser.parse_args()
    if opts.run_native and not opts.from_fields:parser.error('--run-native requires --from-fields')
    if opts.verify_only and opts.from_fields:parser.error('--verify-only cannot rebuild the data')
    if opts.from_fields:
        sources_and_controls(opts.run_native,opts.workers)
        import database
        database.build(full=True,rebuild_board=True)
    import results,verify
    d=results.Data()
    if not opts.verify_only:
        import summary_csv,figures,report
        summary_csv.build(d)
        figures.build(d)
        report.build(d)
    verify.run(d,render=not opts.no_render)
if __name__=='__main__':main()
