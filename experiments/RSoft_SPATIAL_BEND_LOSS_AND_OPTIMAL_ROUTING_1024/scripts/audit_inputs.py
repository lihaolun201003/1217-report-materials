"""Index every frozen input tree and every historical job once, independently of raw local storage."""
from common import *
import collections, gzip
O=ROOT/'00_baseline_audit'
def run():
    p=EX.parent
    head=subprocess.check_output(['git','rev-parse',BASE],cwd=p,text=True).strip()
    names=['ZERO_CROSSING_1024','INCLINED_TURNS_1024','RSoft_FINAL','RSoft_CROSSING_ANGLE_CONVERGENCE','LOSS_AWARE_NATIVE_3D_ROUTING_1024','variable_bend_radius_1024','RSoft_OPTICAL_VALIDATION_1024',*['RSoft_OPTICAL_VALIDATION_PHASE'+str(n) for n in range(2,6)]]
    tree=subprocess.check_output(['git','ls-tree','-rlz',head,'--',*['experiments/'+n for n in names]],cwd=p).split(b'\0')
    rows=[]
    for rec in tree:
        if not rec:continue
        meta,f=rec.decode('utf8').split('\t',1)
        _,k,obj,size=meta.split()
        file=Path('\\\\?\\'+str(p/f)) if os.name=='nt' else p/f
        assert k=='blob',f
        rows.append(dict(file=f,git_blob=obj,git_bytes=int(size),bytes=file.stat().st_size,sha256=sha(file)))
    cwrite(O/'file_index.csv',rows)
    jwrite(O/'baseline.json',dict(git_commit=head,root='experiments',per_tree={n:dict(count=sum(x['file'].split('/')[1]==n for x in rows),bytes=sum(x['bytes'] for x in rows if x['file'].split('/')[1]==n)) for n in names},file_count=len(rows),worktree_bytes=sum(r['bytes'] for r in rows),distinct_content=len(set(r['sha256'] for r in rows))))
    ledger=[]
    for fn,identity,solver,status,inputid in [(RF/'evidence/native_run_ledger.csv','attempt_identity','solver','status','input_sha256'),
        (V/'archive/native_attempt_index.csv','attempt','solver','final_state','input_key'),
        (RC/'03_fullwave_angle_sweep/finalization/native_jobs_ledger.csv','identity',None,'status','input_sha256')]:
        for i,r in enumerate(cread(fn)):
            ledger.append(dict(evidence=fn.relative_to(EX).as_posix(),row_1_based_data=i+1,stage=r.get('stage',r.get('phase')),id=r[identity],solver=r[solver] if solver else 'FullWAVE',state=r[status],key_type=inputid,hash=r[inputid],role=r.get('kind',r.get('case',r.get('case_id')))))
    cwrite(O/'historical_jobs.csv',ledger)
    refs=[]
    for f in [RF/'evidence/cross_phase_reuse.csv',V/'archive/reuse_and_derived_index.csv',V/'OPTICAL_EVIDENCE_LEDGER.csv',RC/'EXPERIMENT_STATUS.csv',RF/'optical_database/s_bend_loss_final.csv',RF/'optical_database/planar_bending_loss.csv',RF/'optical_database/interlayer_coupling.csv',RC/'11_board_evaluation/route_budgets.csv.gz',V/'B_planar_single_arc/planar_single_arc_loss.csv',V/'D_curvature_transition',V/'L_interlayer_proximity']:
        if f.is_dir():
            files=sorted(f.glob('*.csv'))
        else:files=[f]
        for q in files:
            assert q.is_file(),q
            with (gzip.open(q,'rt',encoding='utf-8-sig') if q.suffix=='.gz' else q.open(encoding='utf-8-sig')) as h: n=sum(1 for _ in csv.reader(h))-1
            refs.append(dict(path=q.relative_to(EX).as_posix(),sha256=sha(q),data_rows=n))
    cwrite(O/'reuse_register.csv',refs)
    jwrite(O/'historical_summary.json',dict(rows_by_solver_state=collections.Counter(str((r['stage'],r['solver'],r['state'])) for r in ledger),
        project_files=collections.Counter(r['file'].split('/')[1] for r in rows if r['file'].endswith('.ind')),
        note='Records remain separate by ledger. A stage entry need not be an independent job. No addition across ledgers.'))
    print(len(rows),len(ledger),len(refs))
if __name__=='__main__':run()
