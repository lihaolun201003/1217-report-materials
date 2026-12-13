"""Extra native resolution for large disagreements (pre-routing trigger).

The rule is set before seeing any of these upper levels. Always solve the
original piece, all the way through the long plateau, with calibrated files.
"""
from study_jobs import *
from native_controls import serial
from postbeam import CV,NR
from collections import Counter
TEST=CV/'adaptive'
def choose():
    db,pri=selection()
    fft={r['id']:r for r in cread(NR/'scalar_pairs.csv') if r['tier']=='F'}
    bp={r['id']:r for r in cread(NR/'beam_pairs.csv') if r['tier']=='M'}
    assert db.keys()<=bp.keys() and db.keys()<=fft.keys()
    groups=[]
    for h,v in db.items():
        f=float(bp[h]['fund_db']);g=float(bp[h]['guided_db'])
        ff=float(fft[h]['fund_db']);gg=float(fft[h]['guided_db'])
        b=max(abs(f-ff),abs(g-gg))
        lines=[a for a in v['analytic'] if a['radius_mm'] is None]
        max_mm=max([a['s1_mm']-a['s0_mm'] for a in lines],default=0)
        groups.append(dict(id=h,kind=v['kind'],in_priority=h in pri,longest_line_mm=max_mm,bp_M=f,fft_F=ff,
                   bp_guided_M=g,fft_guided_F=gg,delta_fund=f-ff,delta_guided=g-gg,score=b,
                   input_sha=bp[h]['monitor_sha256'],fft_sha=fft[h]['result_sha256']))
    g=sorted(groups,key=lambda r:-r['score'])
    cand=[q for q in g if not q['in_priority'] and q['score']>.05]
    for q in g:
        rank=next((i+1 for i,v in enumerate(cand) if v['id']==q['id']),None)
        q.update(large_error_rank=rank,check_C_U=bool(rank and rank<=4),check_X_wide=bool(rank and rank<=2))
    cwrite(TEST/'disagreements.csv',g)
    assert len(cand)>=2
    return g
def tasks(g):
    db,pri=selection()
    todo=[]
    for tier in ['C','U','wide','X']:
        flag='check_X_wide' if tier in ['wide','X'] else 'check_C_U'
        selected=[r['id'] for r in g if r[flag]]
        seq={i:db[i]['sequence'] for i in selected}
        ref,*targets=matched_panel(seq,tier,kind='adaptive_controls',refname='A_long')
        if tier in ('C','U'):
            core=sequence_batch('coarse' if tier=='C' else 'ultra')[0]
            assert core['tier']==tier and core['ref'] and core['settings']['length_um']>=ref['settings']['length_um']
        else:todo.append(ref)
        todo+=targets
    return todo
if __name__=='__main__':
    g=choose()
    a=tasks(g)
    print('large disagreements',[(q['id'],round(q['score'],5)) for q in g[:4]],flush=True)
    print('selected',len(a),round(sum(r['settings']['length_um']*(.25/r['settings']['dx']*r['settings']['pad']/24)**2/r['settings']['dz'] for r in a)),flush=True)
    if '--run' in sys.argv:serial(a,'adaptive_controls',slot=6,solver_cap=12)

