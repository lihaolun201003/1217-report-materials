"""Adaptive PML-domain test for V450 prompted by the measured 2026 0.048 dB spread."""
from bpm_plan import *
def settings():
    for pad,labels in [(24,['pml24explicit']),(30,['ftbc30','pml30thin','pmlWide5']),
          (36,['W36','ftbc36','pml36thin','pml36mid','pml36']),(48,['W48','ftbc48','pml48thin','pml48mid','pml48'])]:
        for tag in labels:
            kw=dict(CC['M'],pad=pad)
            if tag.startswith('ftbc'):kw['bc']='BC_FTBC'
            elif tag.startswith('pml'):
                w=2.5 if tag.endswith(('thin','explicit')) else 5. if tag.endswith(('mid','5')) else 7.5
                kw.update(bc='BC_PML',pml_width_x=w,pml_width_y=w)
            if tag in CC:assert CC[tag]==kw
            CC[tag]=kw
            yield tag,kw
def make():
    observed={q['tier']:q for q in cread(P/'native_2026.csv') if q['name']=='V450' and q['group']=='device'}
    assert all(t in observed for t in ('M','ftbc','pml','pml5','pml75'))
    assert abs(float(observed['pml75']['fund_db'])-float(observed['pml']['fund_db']))>.04
    d0={a['design_sha256']:a['id'] for f in P.glob('*_index.csv') if f.name!='58_pml_domain_index.csv' for a in cread(f)}
    cases=[];seq=sj.vertical(450)
    for i,(t,c) in enumerate(settings()):
        primary=21.61 if t in ('pml24explicit','pmlWide5','W36','pml36') else 27.82 if c['pad']<=36 else 34.2
        pri=primary+.011*i
        for ref in (True,False):
            raw=frame('V450',seq,t,ref)
            assert digest(raw['design']) not in d0,t
            if not ref:
                # The added curvature profile covers the entire absorbing extension.
                assert 'begin.width = '+str(2*c['pad']+16) in raw['design']
                assert c.get('pml_width_x',0)<8
            item=normal_case(P,'ruler' if ref else 'device','V450',t,seq,pri+(0. if ref else .005),as_ref=ref,
                refid=None if ref else prev,details=dict(study='adaptive boundary sensitivity',selection='2026 default vs 7.5 um PML >0.04 dB'),
                raw=raw)
            if ref:prev=item['id']
            item.update(group='v450bc',limit=2)
            cases.append(item)
    archive_panel(P,'58_pml_domain',cases)
    f=P/'58_pml_domain.pending.jsonl'
    if f.exists() and '--activate' in sys.argv:f.replace(P/'58_pml_domain.queue.jsonl')
if __name__=='__main__':make()
