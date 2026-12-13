"""Analytic centreline extraction, parallel transport, same-endpoint pairing.
Length in mm in geometry, um at the propagator interface. Route IDs start at 1,
part and primitive IDs at 0. A raw ID never identifies a transformed symmetry.
"""
from common import *
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import groupby
from scipy.spatial.transform import Rotation
G=ROOT/'01_geometry_extraction'
BOARDS={'Z1778':Z/'result/routes_ramp.json',
        'Z2177':I/'study/A/target/routes_ramp.json',
        'Z2188':I/'study/A/result/control/routes_ramp.json',
        'Z2015':I/'study/B80/result/routes_ramp.json',
        'Z2170':I/'study/A/result/routes_ramp.json',
        'Z2993':Z/'support/ten_ideas_1024/result/routes_ramp.json',
        'Z8204':Z/'support/zero_crossing_1024/result/routes_l3d.json'}
def catalog():
    return {f'L{k:02d}':(Z/'result'/s['directory']/s['file']).resolve() for k,s in enumerate(jread(Z/'result/proof.json')['inputs'])}
def routes(file):
    rr=sorted(jread(file)['routes'],key=lambda r:r['route_id'])
    assert [r['route_id'] for r in rr]==list(range(1,1025))
    return rr
def unit(t):return t/np.linalg.norm(t)
def angle(a,b):
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a,b)),np.dot(a,b)))
def unpack(part):
    k=part['kind']
    if k=='flat':
        z=part['z_mm']
        for prim in part['primitives']:
            val=dict(start=[*prim['p0'],z],end=[*prim['p1'],z],kind='line3')
            if prim['kind']=='arc':
                val.update(center=[*prim['center'],z],radius_mm=prim['radius'],sweep_rad=abs(prim['sweep']),
                           axis=[0,0,int(np.sign(prim['sweep']))],kind='planar_arc')
            else:assert prim['kind']=='line'
            yield val
    elif k=='transition':
        a=np.array([*part['start'],part['z0']]); b=np.array([*part['end'],part['z1']])
        r=part['radius_mm']; th=math.acos(1-abs(b[2]-a[2])/(2*r))
        ez=np.array([0,0,r*np.sign(b[2]-a[2])])
        for p,q,c in [(a,(a+b)/2,a+ez),((a+b)/2,b,b-ez)]:
            yield dict(start=p.tolist(),end=q.tolist(),center=c.tolist(),radius_mm=r,sweep_rad=th,kind='vertical_arc')
    else:
        assert k in ('skew_turn','long_ramp','through_ramp')
        yield from part['pieces']
def measure(items):
    prev=None; nprev=None; slopes=[]; arcs=0; plane=[]; rows=[]; seq=[]; s=0.
    flips=0
    for item in items:
        p=np.array(item['start']); q=np.array(item['end'])
        if 'center' in item:
            c=np.array(item['center']); r=item['radius_mm']; a=item['sweep_rad']
            u=unit(p-c)
            n=np.array(item['axis']) if 'axis' in item else unit(np.cross(u,q-c))
            t=unit(np.cross(n,u)); v=unit(np.cross(n,q-c))
            e=Rotation.from_rotvec(n*a)
            assert abs(np.linalg.norm(p-c)-r)<1e-7 and math.dist(q,c+e.apply(p-c))<1e-7
            L=r*a; arcs+=1
            if nprev is not None:
                plane.append(angle(nprev,n))
                flips+=int(nprev@n<0)
            nprev=n
            st=[abs(t[2]),abs(v[2])]
            for j in range(-2,3):
                b=math.atan2(-u[2],t[2])+math.pi*j
                if 0<b<a:st.append(abs(t[2]*math.cos(b)-u[2]*math.sin(b)))
            inn=-u/r
        else:
            r=None; a=0.; n=None; v=t=unit(q-p); e=None; L=math.dist(q,p); st=[abs(t[2])];inn=np.zeros(3)
        if prev is None:
            start=p; t0=t; ex=unit(np.cross([0.,0.,1.],t)); ey=np.cross(t,ex)
        else:
            assert math.dist(prev,p)<1e-7 and math.dist(tv,t)<1e-7,(prev,p,tv,t)
        slopes.extend(st)
        kx=inn@ex;ky=inn@ey
        assert abs(math.hypot(kx,ky)-(1/r if r else 0))<1e-9
        xy=math.atan2(t[0]*v[1]-t[1]*v[0],t[:2]@v[:2])
        if n is not None and abs(a-math.pi)<1e-9:xy=math.copysign(math.pi,n[2])
        rows.append(dict(i=len(rows),kind=item['kind'],s0_mm=s,s1_mm=s+L,p=p.tolist(),q=q.tolist(),
                         t=t.tolist(),v=v.tolist(),center=c.tolist() if r else None,normal=n.tolist() if r else None,
                         radius_mm=r,angle_rad=a,kx_mm_inv=kx,ky_mm_inv=ky,xy_signed_rad=xy,
                         frame_x=ex.tolist(),frame_y=ey.tolist()))
        seq.append([L*1000,kx/1000,ky/1000])
        s+=L; prev=q; tv=v
        if e is not None:ex=e.apply(ex);ey=e.apply(ey)
    perp=unit(np.cross([0.,0.,1.],v))
    twist=math.degrees(math.atan2(ex@np.cross(v,perp),ex@perp))
    sinmax=max(slopes)
    K=np.vstack(([0.,0.],np.asarray(seq)[:,1:]*1000,[0.,0.]))
    jumps=np.linalg.norm(np.diff(K,axis=0),axis=1)
    def grad(t):return t[2]/np.linalg.norm(t[:2])
    stats=dict(length_mm=s,dz_um=1000*(q[2]-start[2]),travel_um=sum(abs(x['q'][2]-x['p'][2])*1000 for x in rows),
        start_mm=start.tolist(),end_mm=q.tolist(),t_in=t0.tolist(),t_out=v.tolist(),slope_in=grad(t0),slope_out=grad(v),
        max_abs_slope=sinmax/math.sqrt(1-sinmax**2),theta_xy_abs_deg=math.degrees(sum(abs(x['xy_signed_rad']) for x in rows)),
        theta_xy_net_deg=math.degrees(sum(x['xy_signed_rad'] for x in rows)),angle_3d_deg=math.degrees(sum(x['angle_rad'] for x in rows)),
        curvature_max_mm_inv=float(np.linalg.norm(K,axis=1).max()),r_min_mm=min((x['radius_mm'] for x in rows if x['radius_mm']),default=None),
        jump_sum_mm_inv=sum(jumps),jump_sq_sum_mm_inv2=jumps@jumps,max_jump_mm_inv=max(jumps),
        plane_rotations_deg=plane,max_plane_change_unoriented_deg=max([min(x,180-x) for x in plane],default=0.),
        opposite_sense=flips,twist_to_board_deg=twist,n_arcs=arcs,n_lines=len(rows)-arcs,
        n_inclined_arcs=sum(x['kind'] in ('tilted_arc','inclined_arc') for x in rows),
        turn_rise_um=sum(abs(x['q'][2]-x['p'][2])*1000 for x in rows if x['kind'] in ('tilted_arc','inclined_arc')))
    return dict(stats=stats,sequence=seq,analytic=rows)
def derive(parts):
    return measure(t for p in parts for t in unpack(p))
def key(p):return uid(p)[:20]
def lib():
    by=[{} for _ in range(1024)]
    for name,f in catalog().items():
        for d,r in zip(by,routes(f)):
            digest=uid(r)
            if digest not in d:d[digest]=[r,[]]
            d[digest][1].append(name)
    def order(pair):
        r,sources=pair
        n=h=l=0.
        for t in r['parts']:
            if t['kind']!='flat':
                n+=1
                h+=abs(t['z1']-t['z0']) if t['kind']=='transition' else abs(t['pieces'][-1]['end'][2]-t['pieces'][0]['start'][2])
            l+=part_length(t)
        return n,round(h*1000),round(l,9),sources[0]
    return [sorted(d.values(),key=order) for d in by]
def part_length(p):
    if p['kind']=='transition':
        return 2*p['radius_mm']*math.acos(1-abs(p['z1']-p['z0'])/(2*p['radius_mm']))
    if p['kind']=='flat':
        return sum(t['radius']*abs(t['sweep']) if t['kind']=='arc' else math.dist(t['p0'],t['p1']) for t in p['primitives'])
    return sum(t['radius_mm']*t['sweep_rad'] if 'center' in t else math.dist(t['start'],t['end']) for t in p['pieces'])
def paired(record,db):
    old=routes(BOARDS['Z2188'])
    children=[]
    for line in cread(I/'bends.csv'):
        rid=int(line['route_id'])
        which=[r for r in record if r['board']=='Z2177' and r['route_id']==rid and db[r['id']]['stats']['n_inclined_arcs']]
        u,=which; new=db[u['id']]['stats']
        ref=old[rid-1]['parts']
        matches=[]
        for i,t in enumerate(ref):
            if t['kind']!='transition':continue
            if math.dist([*t['start'],t['z0']],new['start_mm'])>1e-7:continue
            for j in range(i+1,len(ref)):
                v=ref[j]
                if v['kind']=='transition' and math.dist([*v['end'],v['z1']],new['end_mm'])<1e-7:matches.append((i,j))
        (i,j),=matches
        patch=ref[i:j+1]; d=derive(patch); h='D'+key(patch)
        score=d['stats']
        gaps={f'error_{item}':math.dist(score[item],new[item]) for item in ('start_mm','end_mm','t_in','t_out')}
        assert max(gaps.values())<1e-7 and sum(t['kind']=='transition' for t in patch)==2
        db[h]=dict(kind='traditional',**d)
        children.append(dict(route_id=rid,control_first=i,control_last=j,control_id=h,new_part=u['part'],new_id=u['id'],
                        control_length_mm=score['length_mm'],new_length_mm=new['length_mm'],control_dz_um=score['dz_um'],new_dz_um=new['dz_um'],
                        **gaps))
    assert len(children)==11
    return children
def extract():
    cases={}; seen={}; record=[]; provenance=[]; coverage=[]
    for name,p in {**BOARDS,**catalog()}.items():
        rr=routes(p); counts=Counter(); arc=0; ids=set()
        for r in rr:
            for i,t in enumerate(r['parts']):
                k=t['kind'];counts[k]+=1
                if k in ('flat','transition'):continue
                h=key(t)
                if h not in cases:
                    cases[h]=dict(kind=k,**derive([t]))
                    seen[h]=t
                else:assert seen[h]==t
                spec=cases[h]['stats']
                if spec['n_inclined_arcs']:ids.add(r['route_id'])
                arc+=spec['n_inclined_arcs']
                record.append(dict(board=name,route_id=r['route_id'],part=i,id=h,kind=k))
        provenance.append(dict(board=name,file=p.relative_to(EX).as_posix(),sha256=sha(p),length_mm=sum(part_length(t) for r in rr for t in r['parts']),
                    routes=1024,lifts=sum(counts.values())-counts['flat'],**{t:counts[t] for t in ('flat','transition','skew_turn','long_ramp','through_ramp')},
                    simultaneous_routes=len(ids),inclined_arcs=arc))
        if name.startswith('Z'):
            assert int(name[1:])==provenance[-1]['lifts']
            print(name,counts,len(ids),arc,provenance[-1]['length_mm'])
    pairs=paired(record,cases)
    cwrite(G/'matched_endpoints.csv',pairs)
    cwrite(G/'input_boards.csv',provenance)
    cwrite(G/'occurrences.csv',record)
    cwrite(G/'structures.csv',[dict(id=h,kind=case['kind'],**case['stats']) for h,case in cases.items()])
    jwrite(G/'centerlines.json',cases)
    print('n distinct',len(cases))
    b=lib()
    assert sum(map(len,b))==9427
    picked=routes(BOARDS['Z1778'])
    chosen=jread(Z/'result/proof.json')['selected_indices']
    assert all(uid(row[v][0])==uid(x) for row,v,x in zip(b,chosen,picked))
    cwrite(G/'route_library.csv',[dict(index=k,route_id=i,variant=j,route_hash=uid(r),source_boards='|'.join(src),
                                 selected_1778=int(chosen[i-1]==j),special='|'.join(key(t) for t in r['parts'] if t.get('pieces')))
                            for k,(i,j,r,src) in enumerate((i,j,r,src) for i,row in enumerate(b,1) for j,(r,src) in enumerate(row))])
if __name__=='__main__':extract()
