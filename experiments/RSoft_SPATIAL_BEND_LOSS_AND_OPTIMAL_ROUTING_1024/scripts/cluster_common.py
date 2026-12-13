"""Reuse and verify the one shared case in the two adjacent-pair panels."""
from common import *
from cluster_check import Q as EARLY,HOME as SHORT,OUT
from cluster_tail import Q,HOME
def main():
    plan=jread(Q/'plan.json')
    early=jread(EARLY/'plan.json')
    expected={tuple(map(str,r[:5])):r[-1] for r in plan['jobs']}
    keys=['tier','board','source','first','second']
    checks=[]
    for r in cread(OUT/'paired_controls.csv'):
        key=tuple(r[k] for k in keys)
        if key not in expected or float(r['extra_um'])!=0:continue
        orig=SHORT/('_'.join((key[1],key[2],key[0],'0'))+'.json')
        src=jread(orig)
        assert src['signature']==early['code']
        x=src['result']
        for k in x:
            if isinstance(x[k],str):assert x[k]==r[k]
            else:assert float(r[k])==x[k]
        p=HOME/('_'.join(key)+'.json')
        if not p.exists():
            # Same pair, same solver, same entry and exit planes. No second solve.
            jwrite(p,dict(utc=utc(),seconds=0.,signature=plan['signature'],
                reuse_source=orig.relative_to(S).as_posix(),source_sha256=sha(orig),
                result=dict(x,selection=expected[key])))
        d=jread(p)
        assert d['signature']==plan['signature']
        y=d['result'];assert all(y[k]==x[k] for k in x)
        checks.append(dict(**{k:r[k] for k in keys},initial_sha256=sha(orig),next_sha256=sha(p),
              verdict='cached' if 'reuse_source' in d else 'independent_repeat',max_difference=max(abs(y[k]-x[k]) for k in x if k.endswith(('_db','_power')))))
    assert len(checks)==2
    cwrite(OUT/'overlap_audit.csv',checks)
    print([(r['tier'],r['source'],r['verdict']) for r in checks])
if __name__=='__main__':main()

