"""Second geometry audit, independent of extraction, recipe generator and ray tracer.

Invert the transported curvature data by the homogeneous matrix exponential on
SE(3). Compare to the source JSON (not the resampled curve). Also compute the
reference length from chord geometry and search for *interior* z extrema.
"""
from common import *
from collections import Counter,defaultdict
from scipy.linalg import expm
G=ROOT/'01_geometry_extraction'
AUD=ROOT/'evidence'/'audit'

def length(p):
    typ=p['kind']
    if typ=='transition':
        # Two equal chords with a shared midpoint, independent of projection.
        d=math.dist([*p['start'],p['z0']],[*p['end'],p['z1']])
        R=p['radius_mm']
        L=4*R*math.asin(d/(4*R))
        if 'length_mm' in p:assert abs(p['length_mm']-L)<1.e-6
        return L
    if typ=='flat':
        return math.fsum(math.dist(w['p0'],w['p1']) if w['kind']=='line' else
                         abs(w['sweep'])*w['radius'] for w in p['primitives'])
    assert typ in ('long_ramp','through_ramp','skew_turn')
    L=0.
    for piece in p['pieces']:
        d=math.dist(piece['start'],piece['end'])
        if 'center' in piece:
            rad=piece['radius_mm']
            assert 0<piece['sweep_rad']<math.pi
            d=2*rad*math.asin(d/(2*rad))
        L+=d
    return L
def original_vertices(parts):
    for p in parts:
        if p['kind']=='flat':
            for w in p['primitives']:
                yield [*w['p0'],p['z_mm']],[*w['p1'],p['z_mm']],([*w['center'],p['z_mm']] if w['kind']=='arc' else None)
        elif p['kind']=='transition':
            a=np.array([*p['start'],p['z0']]); b=np.array([*p['end'],p['z1']]); d=(a+b)/2
            c=np.array([0.,0.,math.copysign(p['radius_mm'],p['z1']-p['z0'])])
            yield a,d,a+c
            yield d,b,b-c
        else:
            for piece in p['pieces']:yield piece['start'],piece['end'],piece.get('center')
def integrate(h,raw,ref):
    stats=ref['stats'];seq=ref['sequence'];pts=ref['analytic']
    T=np.array(stats['t_in'])
    xy=np.array([-T[1],T[0],0.]);xy/=np.linalg.norm(xy)
    B=np.eye(4)
    B[:3,:3]=np.column_stack((xy,np.cross(T,xy),T))
    B[:3,3]=stats['start_mm']
    dest=list(original_vertices(raw))
    assert len(seq)==len(pts)==len(dest)
    err=pitch=frame=ctr=ortho=angle=proj=trav=0.
    nturn=0
    for (L,kx,ky),s,(p,q,c) in zip(seq,pts,dest):
        L/=1000.;kx*=1000;ky*=1000
        A=np.array([[0.,0.,kx,0.],[0.,0.,ky,0.],[-kx,-ky,0.,1.],[0.,0.,0.,0.]])
        nextframe=B@expm(A*L);R=B[:3,:3]
        err=max(err,math.dist(B[:3,3],p),math.dist(nextframe[:3,3],q))
        frame=max(frame,math.dist(B[:3,2],s['t']),math.dist(nextframe[:3,2],s['v']),
                 math.dist(B[:3,0],s['frame_x']),math.dist(B[:3,1],s['frame_y']))
        ortho=max(ortho,np.linalg.norm(R.T@R-np.eye(3)),abs(np.linalg.det(R)-1))
        rad=math.hypot(kx,ky)
        assert rad<=1/15+1.e-10
        assert (c is None)==(rad==0.)
        u=B[:3,2]; v=nextframe[:3,2]
        pitch=max(pitch,abs(u[2]),abs(v[2]))
        proj+=math.degrees(math.atan2(np.linalg.det([u[:2],v[:2]]),np.dot(u[:2],v[:2])))
        ys=[B[2,3]]
        if c is not None:
            g=R@np.array([kx,ky,0.])
            ctr=max(ctr,math.dist(B[:3,3]+g/(rad**2),c))
            alpha=L*rad
            angle+=math.degrees(alpha)
            a,b=u[2],g[2]/rad
            # dz/ds = a cos(v) + b sin(v). Its zeros split vertical travel.
            for j in range(-2,3):
                x=math.atan2(-a,b)+j*math.pi
                if 1.e-10<x<alpha-1.e-10 and abs(a)+abs(b)>1.e-12:
                    nturn+=1
                    ys.append((B@expm(A*x/rad))[2,3])
                z=math.atan2(b,a)+j*math.pi
                if 0<z<alpha:pitch=max(pitch,abs(a*math.cos(z)+b*math.sin(z)))
        ys.append(nextframe[2,3])
        trav+=1000*sum(abs(np.diff(ys)))
        B=nextframe
    q=B[:3,2]
    e=np.array([-q[1],q[0],0.]);e/=np.linalg.norm(e)
    twist=math.degrees(math.atan2(-e@B[:3,1],e@B[:3,0]))
    out=dict(id=h,kind=ref['kind'],primitives=len(seq),max_xyz_error_um=err*1000,
         max_center_error_um=ctr*1000,max_frame_error=frame,max_orthogonality=ortho,
         chord_length_error_um=abs(math.fsum(length(r) for r in raw)-stats['length_mm'])*1000,
         slope_error=abs(pitch/math.sqrt(1-pitch**2)-stats['max_abs_slope']),
         internal_z_turns=nturn,travel_error_um=abs(trav-stats['travel_um']),
         space_angle_error_deg=abs(angle-stats['angle_3d_deg']),xy_angle_error_deg=abs(proj-stats['theta_xy_net_deg']),
         roll_deg=twist,roll_error_deg=abs(twist-stats['twist_to_board_deg']))
    assert max(out[k] for k in out if 'error_um' in k)<.001,out
    assert max(out[k] for k in out if 'error_deg' in k)<1.e-6,out
    assert max(frame,ortho,out['slope_error'])<1.e-7,out
    return out


def inspect():
    db=jread(G/'centerlines.json')
    hist=jread(Z/'result/proof.json')
    lib=cread(G/'route_library.csv')
    occurrences={(r['board'],int(r['route_id']),int(r['part'])):r for r in cread(ROOT/'geometry_inventory.csv')}
    assert len(occurrences)==317
    raw={};witness={};board=[];seen=set()
    for cfg in cread(G/'input_boards.csv'):
        tag=cfg['board'];f=EX/cfg['file']
        assert f.resolve().is_relative_to(EX.resolve()) and sha(f)==cfg['sha256']
        rr=jread(f)['routes']
        assert sorted(r['route_id'] for r in rr)==list(range(1,1025))
        counts=Counter();arcs=0;inclined=set();total=0.
        for r in rr:
            i=r['route_id'];witness[tag,i]=uid(r)
            for j,p in enumerate(r['parts']):
                counts[p['kind']]+=1
                total+=length(p)
                if p['kind'] in ('flat','transition'):continue
                h=uid(p)[:20]
                e=occurrences[tag,i,j];assert e['id']==h and e['kind']==p['kind']
                assert float(e['lower_um'])<=float(e['upper_um'])<=float(e['lower_um'])+.040001
                assert abs(1000*math.dist(json.loads(e['point_mm']),json.loads(e['neighbour_mm']))-float(e['upper_um']))<.00001
                seen.add((tag,i,j))
                if h in raw:assert raw[h][0]==p
                raw[h]=[p]
                for piece in p['pieces']:
                    if piece['kind'] in ('tilted_arc','inclined_arc'):
                        inclined.add(i);arcs+=1
        assert all(int(cfg[k])==v for k,v in counts.items())
        assert len(inclined)==int(cfg['simultaneous_routes']) and arcs==int(cfg['inclined_arcs'])
        assert sum(counts.values())-counts['flat']==int(cfg['lifts'])
        d=1000*abs(total-float(cfg['length_mm']))
        assert d<.01,(tag,d)
        board.append(dict(board=tag,route_hashes=len(rr),length_mm=total,abs_replay_difference_um=d,same_inventory=True))
        if tag=='Z2188':
            lookup={r['route_id']:r['parts'] for r in rr}
            for pair in cread(G/'matched_endpoints.csv'):
                rr0=lookup[int(pair['route_id'])]
                group=rr0[int(pair['control_first']):int(pair['control_last'])+1]
                assert pair['control_id']=='D'+uid(group)[:20]
                raw[pair['control_id']]=group
    assert seen==set(occurrences) and set(raw)==set(db)
    poses=[integrate(k,raw[k],db[k]) for k in sorted(raw)]
    offset=0;lift=0;total=0;paths=set()
    for i,group in enumerate(hist['domains'],1):
        for j,q in enumerate(group):
            h=q['sha256'];pick=hist['selected_indices'][i-1]==j
            assert (i,h) not in paths
            paths.add((i,h))
            item=lib[offset]
            assert int(item['route_id'])==i and int(item['variant'])==j and int(item['index'])==offset
            assert int(item['selected_1778'])==pick and item['route_hash']==h
            for src in q['sources']:
                assert witness[f'L{src:02}',i]==h
                total+=1
            if pick:
                assert witness['Z1778',i]==h
                lift+=q['lifts']
            offset+=1
    assert lift==1778 and offset==len(lib)==9427 and total==24*1024
    cwrite(AUD/'pose_replay.csv',poses)
    cwrite(AUD/'route_replay.csv',board)
    fields={k:max(r[k] for r in poses) for k in poses[0] if 'error' in k or 'orthogonality' in k}
    summary=dict(inputs=len(board),instances=len(seen),distinct=len(poses),historical_routes=total,candidates=offset,
           matched_Z1778=1024,logical_lifts=lift,interior_z_reversals=sum(q['internal_z_turns'] for q in poses),
           max_roll_deg=max(abs(q['roll_deg']) for q in poses),maxima=fields)
    jwrite(AUD/'geometry.json',summary)
    print(summary)
if __name__=='__main__':inspect()

