"""Optionally perform a disjoint long-running subset before the extension panel.
The regular extension panel is authoritative and skips every validated cache hit.
Stop launching this helper while the primary queue still has substantial headroom.
"""
from native_controls import panel,serial,jread,S
import sys
def prime(key):
    q=S/'queues'
    plan=panel(['polarization','symmetries','reference_check','sensitivity'] if key=='controls' else [key])
    assert key in ['routeF','extra','sweepF','controls']
    tasks={(a['tier'],a['name']) for a in plan}
    for tag in ['beam_mode','adaptive_controls','site_alternatives','history_checks','controlled_D','peak_checks']:
        path=q/tag/'plan.json'
        if not path.exists():continue
        assert not tasks.intersection((r['tier'],r['name']) for r in jread(path))
    assert not (q/'extension'/'plan.json').exists()
    # No change to solver, deck, arguments, reference or resolution.
    slot,limit,cpu={'routeF':(12,13,86),'extra':(4,14,83),'sweepF':(1,15,81),'controls':(14,15,82)}[key]
    serial(plan,'early_'+key,slot=slot,solver_cap=limit,cpu_threshold=cpu,preload=True)
if __name__=='__main__':prime(sys.argv[1])

