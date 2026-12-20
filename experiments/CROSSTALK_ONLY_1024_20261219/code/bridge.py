"""Two existing low-angle straight coupons plus the tangent control to G4#581.
Check the largest observed model discrepancy before transferring a catalogue."""
from sources import *
import shallow,concurrent.futures,argparse
def controls():
    ev=src('event_map',"board='G4' AND event=581 and source=723").iloc[0]
    return [dict(idx=101+i,k1=0.,k2=0.,angle=a,members=[]) for i,a in enumerate([5.,10.,float(ev.angle_deg)])]
def run():
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
        fs=[pool.submit(shallow.solve,g,t) for g in controls() for t in ('M','F')]
        for q in fs:
            z=q.result()[0];print(z['key'],round(z['xt_db'],4),z['local_screen'],flush=True)
def result(book):
    rows=[]
    for c in controls():
        for tier in ('M','F'):
            name=f"g{c['idx']:02d}_{tier}.json"
            t=json.loads(tracked(shallow.DEST/name,book))
            require(t['geometry']==c and t['code']==shallow.HASH,'geometry consistency')
            v=t['summary'];require(abs(v[0]['xt_db']-v[1]['xt_db'])<1.e-6,'straight arm symmetry')
            rows.append(v[0])
    return pd.DataFrame(rows)
if __name__=='__main__':run()

