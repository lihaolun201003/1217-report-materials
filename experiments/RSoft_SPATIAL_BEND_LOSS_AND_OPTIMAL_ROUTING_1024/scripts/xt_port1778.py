"""Through to the receiving port on the risk-selected Z1778 pair 323 -> 197.

The short overlap was not separable from background using the three-mode
sum alone. Include the actual incoming neighbour straight, the departing
source arc, the 68 mm receiver continuation, its quarter turn and final facet.
"""
from xt_turnpair import build as make_pair,index,solve,DEST,settings,load_routes,match,cut,assemble
from common import *
import argparse
from functools import lru_cache
OUT=DEST/'port_1778'
@lru_cache(maxsize=1)
def geometry():
    tag='Z1778'
    hit,arm,L=settings(tag)
    assert int(hit['source'])==323 and int(hit['victim'])==197
    ref=cread(DEST/(tag+'_sections.csv'))[int(hit['section'])]
    a=load_routes(tag);g,h=[assemble(a[int(ref[w])-1]) for w in ['i','j']]
    q=match(g,h,ref)
    assert q['frame_error']<1.e-8 and ref['i']=='197'
    _,rx=cut(g,q,'i');_,tx=cut(h,q,'j')
    dx,dy=float(hit['dx_um']),float(hit['dy_um'])
    assert dx<0 and dy>0 and len(rx)==3 and len(tx)>1
    assert max(map(abs,rx[0][1:]))+max(map(abs,rx[2][1:]))<1.e-10
    assert max(abs(a[2]) for a in [arm[-2],rx[1],tx[0]])<1.e-11
    before=sum(e[0] for e in arm[:-1]);after=before+L
    Ri,Rtx,Ro=1./arm[-2][1],1./tx[0][1],1./rx[1][1]
    r=Ro+dx;angle=rx[1][0]/Ro
    assert abs(angle-.5*math.pi)<1.e-9 and min(Ri,Rtx,Ro,r)>14999.
    shift=rx[0][0]
    assert shift>68000 and abs(L-6250)<1.e-4
    seq=arm+[rx[0],[r*angle,1./r,0.],rx[2]]
    p=h['analytic'][q['piece_j']];b=g['analytic'][q['piece_i']]
    t=np.asarray(p['t']);ex=np.asarray(p['frame_x']);ey=np.asarray(p['frame_y'])
    assert abs(q['sj']-p['s0_mm'])<1.e-8
    foot=np.array(p['p'])*1000.+t*(L+shift)
    actual=1000.*np.asarray(b['q'])
    gap1=np.linalg.norm(foot+ex*dx+ey*dy-actual)
    exitpoint=foot+r*(t+ex)-dx*t+dy*ey+ex*rx[2][0]
    gap2=np.linalg.norm(exitpoint-1000.*np.asarray(g['stats']['end_mm']))
    assert max(gap1,gap2)<1.e-5 and math.dist(ex,g['stats']['t_out'])<1.e-8
    return dict(source=323,victim=197,board=tag,dx=dx,dy=dy,prefix_um=before,overlap_um=L,peel_um=after,exit_radius_um=r,entrance_radius_um=Ri,
          physical_exit_um=Ro,departing_arc_um=Rtx,exit_direction_deg=math.degrees(angle),
          receiver_s_um=sum(a[0] for a in rx),length_um=sum(a[0] for a in seq),seq=seq,
          entrance_available_um=1000*(q['si']-b['s0_mm']),exit_available_um=tx[0][0],
          extra_stations=[['after_separation',after+5000],['before_last_turn',after+shift]],
          extra_cuts=[after+5000,after+shift+.5*r*angle],endpoint_error_um=gap2,receiver_arc_entry_error_um=gap1)
def build(tier,on):return make_pair(tier,on,geometry)
def run(a):
    rows=[]
    for t in a.tiers:
        if a.inputs or a.indices:
            for on in [True,False]:
                raw,m,cuts,_=build(t,on)
                print(t,on,sha(raw)[:16],m['length_um'],m['max_profile_error_um'],m['endpoint_error_um'],flush=True)
                if a.indices:print(t,on,len(index(t,on,a.run,False,build,geometry,OUT)),flush=True)
            continue
        r=solve(t,a.run,build,geometry,OUT)
        if r:
            rows.extend(r)
            cwrite(OUT/'continuous_checks.csv',rows)
        elif a.final:raise ValueError(t)
    if a.final:assert len(rows)==4*len(a.tiers)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tiers',nargs='+',default=['C','M','W','F'])
    for k in ('inputs','indices','run','final'):p.add_argument('--'+k,action='store_true')
    run(p.parse_args())

