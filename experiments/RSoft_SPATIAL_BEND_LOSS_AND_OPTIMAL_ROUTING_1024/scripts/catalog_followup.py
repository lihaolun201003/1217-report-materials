"""Detect misses of the forecast-based X/Z allocation from measured M,F,U.

Selection rules use the two recorded power definitions. They do not choose
between physical models and do not change a label or suppress bad responses.
The prior selection.csv is never edited. Each new native batch is registered.
"""
from catalog_refine import decision,OUT,TIERS,PROT,NR,SCOPES,selection
from study_jobs import *
import native_queue as nq
LOG=OUT/'followup'
PREFIX='catalog_add_'
def additions(final=False):
    orig={r['id']:r for r in decision()}
    assert jread(PROT)['spec']['expanded_decision']==uid(list(orig.values()))
    beam={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    out=[];plan=[];db,_=selection()
    refmax={r['tier']:r['settings']['length_um'] for r in jread(PROT)['spec']['jobs'] if r['ref']}
    missing_ref={}
    for h,row in orig.items():
        existing=''.join(t for t in TIERS if (h,t) in beam)
        if not set('MFU')<=set(existing):
            if final:raise ValueError(h)
            continue
        def contrast(tiers):
            return max(float(np.ptp([float(beam[h,t][s+'_db']) for t in tiers])) for s in SCOPES)
        span=contrast('MFU');fine=contrast('UX') if 'X' in existing else None
        need=row['expanded_plan']
        x=('X' in need or span>.005)
        z=('Z' in need or span>.01 or fine is not None and fine>.01)
        if z:assert x
        new=('X' if x and 'X' not in need else '')+('Z' if z and 'Z' not in need else '')
        todo=''.join(t for t in new if t not in existing)
        data=dict(id=h,planned=need,observed=existing,observed_MFU_span_db=span,
             UX_delta_abs_max_db=fine,supplement=new,outstanding_extra=todo,
             **{f'monitor_{t}':beam[h,t]['monitor_sha256'] for t in existing})
        out.append(data)
        for t in todo:
            a=job(h,db[h]['sequence'],t,kind='measured_followup')
            path=nq.folder(a)
            # Do not start a second solver while the exported table is stale.
            if (path/'success.json').exists():continue
            plan.append(a)
            if a['settings']['length_um']>refmax[t]:
                missing_ref[t]=max(missing_ref.get(t,0.),a['settings']['length_um'])
    for t,L in sorted(missing_ref.items()):
        # Register one long universal straight if even the catalogue
        # reference is too short. The longest observed part is <76 mm.
        assert L<76200
        a=job('A_supplement',[[76000.,0,0]],t,ref=True,kind='reference')
        if not nq.complete(a):plan.insert(0,a)
    if final:
        assert len(out)==184 and not plan
        assert all(set(r['planned']+r['supplement'])<=set(r['observed']) for r in out)
        cwrite(LOG/'measured_decisions.csv',out)
        # Audit every registered design individually, including any extra
        # straight reference, even if it did not appear in a paired row.
        for p in LOG.glob('batch*.json'):
            for a in jread(p)['jobs']:
                d=S/'beam_mode'/a['id']/a['tier']/a['key'][:16]
                r=jread(d/'success.json');x=jread(d/r['attempt']/'execution.json')
                assert r['key']==a['key'] and x['design_sha256']==a['deck_sha256']
                assert x['start_utc']>=jread(p)['utc'] and x['success']
    else:cwrite(S/'partial/catalogue/measured_decisions.csv',out)
    print('measured',len(out),'supplement',Counter(r['supplement'] for r in out),
          'not yet started',[(a['name'],a['tier']) for a in plan],flush=True)
    return out,plan
def run(rows,tasks):
    if not tasks:return
    label=PREFIX+uid(tasks)[:10]
    q=S/'queues'/label;q.mkdir(exist_ok=True,parents=True)
    if not (q/'limit.txt').exists():(q/'limit.txt').write_text('1')
    path=LOG/('batch_'+uid(tasks)[:10]+'.json')
    if not path.exists():
        used={a['name'] for a in tasks}
        jwrite(path,dict(utc=utc(),rule='MFU > .005 adds X, MFU or UX > .010 adds Z. Either scope. Reuse matching straight.',
             sensor=[r for r in rows if r['id'] in used],
             jobs=[dict(id=a['name'],tier=a['tier'],ref=a['ref'],key=jobcode(a),
                    deck_sha256=sha(a['design'].encode())) for a in tasks]))
    def extended(*args,**kw):
        if kw['data']['tier']=='Z':kw['timeout']=43200
        return launch(*args,**kw)
    with (q.parent/'catalog_add.lock').open('a+b') as fp:
        if not fp.tell():fp.write(b'X');fp.flush()
        fp.seek(0);msvcrt.locking(fp.fileno(),msvcrt.LK_NBLCK,1)
        nq.launch=extended
        try:nq.run(tasks,label,15)
        finally:nq.launch=launch
    assert all(nq.complete(a) for a in tasks)
if __name__=='__main__':
    limits=additions('--final' in sys.argv)
    if '--run' in sys.argv:run(*limits)
