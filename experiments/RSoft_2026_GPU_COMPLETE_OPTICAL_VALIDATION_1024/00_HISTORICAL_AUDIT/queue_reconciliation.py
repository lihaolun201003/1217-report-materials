"""Inventory pre-freeze and frozen drivers independently, with no optical launch.
A historical input collision never closes a missing measurement/field.
"""
from audit_common import *
Q=RAW/'queues'
for n in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[n]='1'
sys.path.insert(0,str(S/'scripts'))
import beam
def old_designs(q,plan,match,native,orig):
    out=[]
    for n,x in enumerate(plan):
        v=x['design'].encode('ascii')
        h=sha(v);k=h
        if k not in match and k not in orig and b'launch_field 1\n' in v:
            k=sha(beam.exact_source(v))
        p=match.get(k,[]);o=orig.get(k,[])
        issue='exact_input'if k==h else 'subsequent_global_file_launch'
        if p:issue+='_legacy_receipt'
        elif o:issue+='_frozen_plan'
        else:issue='unresolved'
        out.append(dict(queue=q.name,row_zero_based=n,case=x['name'],tier=x['tier'],kind=x['kind'],
             planned_design_sha256=h,original_monitor_options=x.get('args',[]),original_expected=x.get('expected',[]),
             original_attempts=[r['attempt_dir']for r in native.get(h,[])],original_receipts=[r['disposition']for r in native.get(h,[])],
             relation=issue,linked_design_sha256=k,linked_legacy_attempts=[t['attempt_dir']for t in p],
             linked_receipts=[t['disposition']for t in p],linked_frozen_job_keys=[t['job_key']for t in o],
             linked_frozen_states=[t['legacy_state']for t in o],
             same_recorded_args_in_frozen=any(json.loads(t['old_args'])==x.get('args',[])for t in o)if o else None,
             proof='input lineage only'))
    return out
def encoded_length(a):
    if isinstance(a,list):return len(a)
    for k in ['total','count','seq_keys','keys','tasks','jobs','cases','target','targets','sequence_keys']:
        if k in a:
            if isinstance(a[k],(list,dict)):return len(a[k])
            if isinstance(a[k],int):return a[k]
def trace_current(d,identity,ledger):
    key=identity.get('started')
    if not key:return []
    return [t['attempt_dir']for t in ledger if t['attempt_dir'].endswith('/'+str(key))]
def inventory():
    frozen={r['queue']:r for r in rows(D/'stopped_queues_rechecked.csv')}
    native=defaultdict(list);match=defaultdict(list);orig=defaultdict(list)
    ledger=cread(S/'native_simulation_ledger.csv')
    for r in ledger:
        h=r['design_sha256']
        if h:
            native[h].append(r)
            if asbool(r['launcher_success'])or r['disposition']=='rechecked_vector_payload':match[h].append(r)
    for r in rows(D/'frozen_1577_audit.csv'):orig[r['design_sha256']].append(r)
    files=[];overview=[];links=[]
    for d in sorted(Q.iterdir()):
        sub=[d]if d.is_file()else sorted(p for p in d.iterdir()if p.is_file())
        for p in sub:
            files.append(dict(source=p.relative_to(Q).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
        if d.is_file():continue
        root=d.name
        def obj(fn):
            return jread(d/fn) if (d/fn).exists() else {}
        a=obj('plan.json');c=obj('checkpoint.json');u=obj('current.json');j=d/'journal.jsonl'
        f=frozen.get(root,{})
        t=c.get('total');i=c.get('completed',c.get('last'))
        count=encoded_length(a)
        notes=[]
        if j.is_file():
            s=j.read_text(encoding='utf-8-sig').splitlines()
            for k,x in enumerate(s,1):
                if not x:continue
                try:json.loads(x)
                except Exception:notes.append(k)
        else:s=[]
        if root in frozen:
            if f['plan_sha256']:assert sha(f['plan_path'])==f['plan_sha256']
            kind=('frozen_explicit_targets'if int(f['explicit_leaves'])else 'frozen_additional_plan'if a else 'frozen_serial_or_protocol')
        elif isinstance(a,list)and a and isinstance(a[0],dict)and 'design'in a[0]:
            kind='early_or_alternate_native_plan'
            links.extend(old_designs(d,a,match,native,orig))
        elif a:
            kind='other_plan_terminal_counter' if t==i and t is not None and not c.get('failed')else 'other_plan_requires_review'
        elif c:kind='checkpoint_only'
        elif s:kind='journal_only'
        else:kind='other_receipt_or_resource_only'
        rec=dict(queue=root,scope=kind,plan=bool(a),plan_length_if_direct=count,
           plan_sha256=sha(d/'plan.json') if a else None,checkpoint=bool(c),checkpoint_total=t,checkpoint_counter=i,
           checkpoint_counter_field=('completed'if 'completed'in c else 'last'if 'last'in c else None),
           checkpoint_utc=c.get('utc'),checkpoint_new=c.get('new'),checkpoint_failed=c.get('failed'),checkpoint_active=c.get('active'),
           checkpoint_sha256=sha(d/'checkpoint.json') if c else None,current_id=u.get('started'),current_case=u.get('name'),current_receipt_match=trace_current(d,u,ledger),
           journal_present=j.exists(),journal_lines=len(s),journal_format_exceptions=notes,journal_sha256=sha(j) if j.exists() else None,
           pause_or_stop_markers=[p.name for p in sub if re.search('stop|pause|suspend',p.name,re.I)],
           archived_metadata_files=len(sub),frozen_plan_or_protocol=f.get('plan_path'),frozen_references=f.get('explicit_leaves'),cancelled_references=f.get('cancelled_leaves'),
           counter_scope='driver bookkeeping, see source and quantities separately')
        overview.append(rec)
    cwrite('source/queue_metadata_files.csv',files)
    cwrite('source/queue_inventory.csv',overview)
    cwrite('source/other_queue_crosswalk.csv',links)
    summary=[]
    for name in sorted(set(r['queue']for r in links)):
        xx=[r for r in links if r['queue']==name];conf=next(t for t in overview if t['queue']==name)
        summary.append(dict(queue=name,rows=len(xx),checkpoint_counter=conf['checkpoint_counter'],checkpoint_failures=conf['checkpoint_failed'],
            exact_inputs=len(set(r['planned_design_sha256']for r in xx)),**Counter(t['relation']for t in xx)))
    cwrite('source/other_native_plan_summary.csv',summary)
    return dict(utc=utc(),queue_root=Q,stored_files=len(files),queue_dirs=len(overview),
        top_level_non_directories=sum(p.is_file()for p in Q.iterdir()),plans=sum(t['plan']for t in overview),
        checkpoints=sum(t['checkpoint']for t in overview),journals=sum(t['journal_present']for t in overview),
        scope=Counter(t['scope']for t in overview),nonfreeze_inventory=len(overview)-len(frozen),
        nonfreeze_plans=sum(t['plan']for t in overview if t['queue']not in frozen),
        other_explicit_designs=len(links),unique_design_hashes=len(set(t['planned_design_sha256']for t in links)),
        native_design_lineage=Counter(t['relation']for t in links),
        early_driver_failures=[t['queue']for t in overview if t['checkpoint_failed'] and t['queue']not in frozen],
        prior_source_transform=dict(script=S/'scripts/beam.py',sha256=sha(S/'scripts/beam.py'),function='exact_source',default_basis=0),
        caution='Plans are not additive. A terminal counter verifies a driver stop point only. Exact input means matching .ind bytes. The global-source replacement changes the launch and is explicitly nonidentical. Consult the frozen map and observables before reuse.')
if __name__=='__main__':
    z=inventory();jwrite('QUEUE_REVIEW.json',z)
    print({k:v for k,v in z.items() if k not in ('prior_source_transform','caution')})
