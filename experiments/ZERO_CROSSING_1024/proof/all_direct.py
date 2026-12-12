"""Build all 32 x 4 maximal planar subsets. Each interface is checked independently.
python -B all_direct.py [--check]
python -B all_direct.py --choice 2 1 --out variant_2_1.json
"""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import sys
sys.dont_write_bytecode=True
from direct import (HERE,IN,LEAD,PathBuilder,a,read,sha,require,ports,make_route,validate)

RESULT=HERE/'all_direct_validation.json'


def shifted(r):
    p,q=ports(r)
    dx,dy=IN[r['source_side']]
    toward=math.copysign(1,dx*(75-p[1])-dy*(75-p[0]))
    # The first two lanes turn tightly near the corner. The other two use a larger radius.
    rp,rq=[15.005 if min(abs(dx*v[1]-dy*v[0]),150-abs(dx*v[1]-dy*v[0]))<10 else 18.2 for v in (p,q)]
    theta=math.pi/3
    path=PathBuilder(p,(dx,dy))
    path.line(LEAD)
    path.turn(rp,toward*theta)
    path.turn(rp,-toward*theta)
    remaining=150-2*LEAD-2*(rp+rq)*math.sin(theta)
    off=dx*(q[1]-p[1])-dy*(q[0]-p[0])+toward*(rq-rp)
    if abs(off)<1e-7:
        path.line(remaining)
    else:
        angle=math.copysign(2*math.atan(abs(off)/remaining),off)
        inner=(remaining**2+off**2)/(4*abs(off))
        path.turn(inner,angle)
        path.turn(inner,-angle)
    path.turn(rq,-toward*theta)
    path.turn(rq,toward*theta)
    path.line(LEAD)
    require(math.dist(path.p,q)<1e-7,('end',r['route_id'],path.p,q))
    return {**{k:r[k] for k in a.IDENTITY},
            'parts':[dict(kind='flat',z_mm=r['start_z_mm'],primitives=path.ps)]}


def layer(ref,ids):
    banks=defaultdict(dict)
    for i in ids:
        r=ref[i]
        if r['relation']=='same':
            k=int(r['source_side'] in ['E','W'])
            banks[r['source_side']][i]=sorted(p[k] for p in ports(r))
    rank={i:sum(a<c<d<b for c,d in bank.values()) for bank in banks.values() for i,(a,b) in bank.items()}
    return [shifted(ref[i]) if ref[i]['relation']=='opposite' else make_route(ref[i],rank) for i in sorted(ids)]


def variant(ref,cert,i,j):
    return dict(schema='direct_subset_v1',units='mm',
        routes=layer(ref,cert['z25']['choices'][i])+layer(ref,cert['z525']['choices'][j]))


def test(ref,cert):
    result={}
    for k,z in enumerate(('z25','z525')):
        rec=[]
        for ix in range(len(cert[z]['choices'])):
            board=variant(ref,cert,ix if k==0 else 0,ix if k==1 else 0)
            audit=validate(board,ref)
            rec.append(dict(index=ix,length_mm=sum(a.validate_piece(s)[2] for r in board['routes']
                    if r['start_z_mm']==(.025 if k==0 else .525) for s in a.expand(r)),
                min_radius_mm=audit['min_radius_mm'],max_position_error_mm=audit['max_position_error_mm'],
                max_unit_tangent_error=audit['max_unit_tangent_error'],clearance=audit['clearance']))
        result[z]=rec
    return dict(scope='Individual layer layouts. Every cross-layer pair is separated by 0.5 mm.',
                certificate_sha256=sha(HERE/'certificate.json'),kernel_sha256=sha(Path(a.__file__)),
                base_sha256=sha(a.BASEFILE),planar_sets=len(result['z25'])*len(result['z525']),**result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--choice',nargs=2,type=int)
    p.add_argument('--out',type=Path)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    ref={r['route_id']:r for r in read(a.BASEFILE)['routes']}
    cert=read(HERE/'certificate.json')
    if args.choice:
        require(args.out and not args.out.exists(),'give an unused --out filename')
        board=variant(ref,cert,*args.choice)
        print(validate(board,ref)['clearance'])
        args.out.write_text(json.dumps(board,separators=(',',':'),allow_nan=False),encoding='utf-8')
    else:
        result=test(ref,cert)
        if args.check:
            require(read(RESULT)==result,'report mismatch')
        else:
            RESULT.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
        print('PASS',result['planar_sets'])
