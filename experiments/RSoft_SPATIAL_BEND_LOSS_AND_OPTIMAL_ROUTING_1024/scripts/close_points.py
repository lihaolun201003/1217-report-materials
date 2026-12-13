"""Resolve closest points back to their actual internal primitives.

A spatial part includes its own landing straights. Distinguish contacts there
from contacts located on an inclined turn. Distances refer to centrelines.
"""
from xt_native import *
from functools import lru_cache
from collections import defaultdict,Counter

@lru_cache(maxsize=2000)
def items(tag,r,part):
    return measure(unpack(board(tag)[r-1]['parts'][part]))['analytic']
def station(a,x):
    start=np.array(a['p']);L=a['s1_mm']-a['s0_mm']
    if not a['radius_mm']:
        s=np.clip((x-start)@a['t'],0,L)
        t=np.array(a['t']);p=start+s*t
    else:
        c=np.array(a['center']);u=start-c
        v=x-c;n=np.array(a['normal'])
        theta=np.arctan2(n@np.cross(u,v),u@v)
        if theta<0. and a['angle_rad']-theta>math.pi:theta+=2*math.pi
        th=np.clip(theta,0.,a['angle_rad']);s=th*a['radius_mm']
        R=Rotation.from_rotvec(th*n)
        t=R.apply(a['t']);p=c+R.apply(u)
    return dict(id=a['i'],kind=a['kind'],error_mm=math.dist(p,x),left_um=s*1000.,
                 right_um=(L-s)*1000.,slope=t[2]/np.linalg.norm(t[:2]),t=t,travel_um=1000*abs(a['p'][2]-a['q'][2]),
                 simultaneous=bool(a['radius_mm'] is not None and abs(a['p'][2]-a['q'][2])>1.e-10 and abs(a['xy_signed_rad'])>1.e-10))
def touch(tag,r,part,p):
    tests=[station(a,p) for a in items(tag,r,part)]
    answer=min(tests,key=lambda t:t['error_mm'])
    assert answer['error_mm']<1.e-6,(answer,r,part,p)
    answer['near_join']=min(answer['left_um'],answer['right_um'])<.02
    answer['matching_pieces']=sum(t['error_mm']<1.e-6 for t in tests)
    return answer
def events(tag):
    out=[]
    for q in cread(X/(tag+'_spatial_neighbours.csv')):
        a,b=[np.array(json.loads(q['pt_'+s+'_mm'])) for s in 'ab']
        i,j=[int(q['route_'+s]) for s in 'ab']
        ii,jj=[int(q['part_'+s]) for s in 'ab']
        A,B=touch(tag,i,ii,a),touch(tag,j,jj,b)
        if abs(angle(A['t'],B['t'])-float(q['directed_angle_deg']))>.0001:raise ValueError((A,B,q))
        out.append(dict(board=tag,i=i,j=j,pi=ii,pj=jj,kind_i=q['kind_a'],kind_j=q['kind_b'],
           low_um=float(q['lower_um']),high_um=float(q['upper_um']),xy_um=float(np.linalg.norm(a[:2]-b[:2]))*1.e3,
           z_um=abs(a[2]-b[2])*1.e3,angle_deg=float(q['directed_angle_deg']),p=a,q=b,with_turn=A['simultaneous'] or B['simultaneous'],
           with_slope=bool(abs(A['slope'])+abs(B['slope'])>1.e-6),min_span_um=min(A['left_um'],A['right_um'],B['left_um'],B['right_um']),
           **{'a_'+k:t for k,t in A.items()},**{'b_'+k:t for k,t in B.items()}))
    return sorted(out,key=lambda r:r['high_um'])
def record(tag):
    ev=events(tag);cwrite(X/f'{tag}_primitive_contact.csv',ev)
    for k in ['with_slope','with_turn']:
        sub=[z for z in ev if z[k]]
        print(tag,k,len(sub),Counter((q['a_kind'],q['b_kind']) for q in sub),flush=True)
        for q in [z for z in sub if z['min_span_um']>50][:5]:
            print('  ',q['i'],q['j'],q['pi'],q['pj'],q['a_kind'],q['b_kind'],q['a_id'],q['b_id'],*(round(q[t],3) for t in ('high_um','angle_deg','min_span_um')),flush=True)
if __name__=='__main__':
    for tag in ['Z1778','Z2177']:record(tag)

