"""Local vector supermodes for the actual stress-test windows.
Signed transverse separation from the three-dimensional board geometry."""
from fem_precision import *
from xt_incident import WORK
IDS=[('Z1778',178,391),('Z2177',367,196),('Z1778',323,197)]
def select(tag,i,j):
    rows=cread(WORK/'incident'/(tag+'_h28w_events.csv'))
    groups=[v for v in rows if int(v['source'])==i and int(v['victim'])==j and float(v['shared_mm'])>5.]
    assert len(groups)==1 and groups[0]['aligned']=='True'
    return groups[0]
def jobs():
    for t,h,pad,res in [('C',.35,21.,.65),('W',.35,28.,.97),('M',.25,21.,1.37)]:
        for tag,i,j in IDS[1:]:
            r=select(tag,i,j);off=float(r['dx_um']);sep=round(float(r['dy_um']),10)
            assert abs(sep)==50. and abs(np.hypot(off,sep)-float(r['gap_um']))<1e-6
            yield dict(name=f'site_{i}_{t}',dx=off,dy=sep,h=h,pad=pad,n=12,tol=1e-11,reserve=res,win=True)
if __name__=='__main__':
    for job in jobs():
        if '--run' in sys.argv:
            d,status=calc(**job)
            assert status['success'] and check(d)['verified_fields']==12
        else:print(job)

