"""Complete all four tiers of the measured catalogue. Long-plateau follow-up.

The thresholds trigger *additional* cases. They cannot suppress any C/M/F/U
comparison. The modal prediction is used solely for allocating X and Z here.
"""
from study_jobs import *
from postbeam import CV, NR
import native_queue as nq

OUT=CV/'catalogue'
P=ROOT/'07_loss_model_fitting/propagator/full_route/variable_reference/parts.csv'
AD=CV/'adaptive/disagreements.csv'
PR=CV/'refinement/grid_selection.csv'
QNAME='catalog_refine'
PROT=OUT/'protocol.json'
SOURCES=[P,AD,PR,G/'centerlines.json',G/'matched_endpoints.csv']
TIERS='CMFUXZ'
SCOPES=['fund','guided']

def decision():
    db,priority=selection()
    f={r['id']:r for r in cread(P) if r['id'] in db}
    assert db.keys()==f.keys()
    previous={r['id']:r for r in cread(AD)}
    four=set(priority)|{k for k,r in previous.items() if r['check_C_U']=='True'}
    xtier=set(priority[:5])|{k for k,r in previous.items() if r['check_X_wide']=='True'}
    xtier.update(v['id'] for v in cread(PR) if v['add_X']=='True')
    assert len(four)==53 and len(xtier)==17
    compare=set(priority[:5])
    compare.update(r[col] for r in cread(G/'matched_endpoints.csv') if r['route_id']=='139' for col in ('new_id','control_id'))
    assert len(compare)==7
    out=[]
    for h,d in db.items():
        vals={sc:float(np.ptp([float(f[h][g+'_'+sc+'_db']) for g in 'MFU'])) for sc in SCOPES}
        span=max(vals.values())
        old=''.join(g for g in TIERS if g in 'MF' or (g in 'CU' and h in four) or (g=='X' and h in xtier))
        required='CMFU'+('X' if span>.005 or h in xtier or h in compare else '')+('Z' if span>.01 or h in compare else '')
        out.append(dict(id=h,kind=d['kind'],priority=h in priority,length_mm=d['stats']['length_mm'],
             predicted_fund_span_db=vals['fund'],predicted_guided_span_db=vals['guided'],
             max_span_db=span,paired_or_anchor=h in compare,earlier_plan=old,
             expanded_plan=required,increment=''.join(g for g in required if g not in old)))
    assert len(out)==184
    return sorted(out,key=lambda r:(-r['max_span_db'],r['id']))

def panels(rows):
    db,_=selection()
    references=[]; group={}
    for t in 'CUXZ':
        seq={r['id']:db[r['id']]['sequence'] for r in rows if t in r['increment']}
        if t=='X':seq['V450']=vertical(450)
        if t=='Z':seq.update(V50=vertical(50),V450=vertical(450),P45=[[15000*math.pi/4,1./15000,0]])
        ref,*cases=matched_panel(seq,t,kind='catalogue',refname='A_catalogue')
        references.append(ref)
        group[t]=cases
    # Schedule the pilot and longest references early, then visit the
    # remaining panels in descending cost, giving each tier a head start.
    pilot=next(a for a in group['Z'] if a['name']=='V50')
    group['Z'].remove(pilot)
    work=[pilot,*references]
    def cost(a):
        r=a['settings']
        return (.25/r['dx']*r['pad']/24)**2*r['length_um']/r['dz']
    for v in group.values():v.sort(key=cost,reverse=True)
    for _ in range(3):
        for t in 'ZUXC':work.append(group[t].pop(0))
    work.extend(sorted(sum(group.values(),[]),key=cost,reverse=True))
    assert len(set((a['tier'],a['name']) for a in work))==len(work)
    print(Counter(a['tier'] for a in work),len(work),'M-equivalent m',round(sum(map(cost,work))/1e6,3))
    return work

def register(rows,work):
    spec=dict(rules=['all 184 including 11 D -> C/M/F/U','max M/F/U predicted span (fund or guided) > .005 dB adds X',
        '> .010 dB adds Z','X & Z anchors 637 and 897 incl both controls, 741, 139 incl D, V50 V450 P45'],
        purpose='adaptive post-diagnostic, not blind; mandatory lower levels retained',
        source_sha256={p.relative_to(ROOT).as_posix():sha(p) for p in SOURCES},
        expanded_decision=uid(rows),jobs=[dict(id=a['name'],tier=a['tier'],ref=a['ref'],settings=a['settings'],
        design_sha256=sha(a['design'].encode('ascii'))) for a in work])
    if PROT.exists():assert jread(PROT)['spec']==spec
    else:
        cwrite(OUT/'selection.csv',rows)
        jwrite(PROT,dict(frozen_utc=utc(),selection_sha256=sha(OUT/'selection.csv'),spec=spec))
    assert sha(OUT/'selection.csv')==jread(PROT)['selection_sha256']
    q=S/'queues'/QNAME;q.mkdir(parents=True,exist_ok=True)
    if not (q/'limit.txt').exists():(q/'limit.txt').write_text('1')
    return q

def run(q,work):
    planned={(a['name'],a['tier']) for a in work}
    for earlier in ['beam_mode','joint_controls','extension','refine_numerics']:
        p=q.parent/earlier/'plan.json'
        if p.exists():assert planned.isdisjoint({(a['name'],a['tier']) for a in jread(p)}),earlier
    # Allow time for the 385 by 385, quarter-micron longitudinal solves.
    # No change to optical settings, deck, process count, or acceptance tests.
    def protected_launch(*args,**kw):
        if kw['data']['tier']=='Z':kw['timeout']=43200
        return launch(*args,**kw)
    with (q/'lock').open('a+b') as fp:
        if not fp.tell():fp.write(b'X');fp.flush()
        fp.seek(0);msvcrt.locking(fp.fileno(),msvcrt.LK_NBLCK,1)
        nq.launch=protected_launch
        try:nq.run(work,QNAME,15)
        finally:nq.launch=launch
    assert all(nq.complete(a) for a in work)

if __name__=='__main__':
    rows=decision()
    work=panels(rows)
    q=register(rows,work)
    if '--run' in sys.argv:run(q,work)

