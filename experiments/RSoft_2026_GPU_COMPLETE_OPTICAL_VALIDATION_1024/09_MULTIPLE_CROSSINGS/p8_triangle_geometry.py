"""Exact circle and local orthonormal coordinates of the closest triple on both boards."""
from p8_common import *
from math import cos,sin,atan2,hypot,pi,acos,degrees,ceil
BOARD='variable_radius'
TRI=(559,744,980)
POINTS=(684,690,720)
def diff(p,q):return [u-v for u,v in zip(p,q)]
def dot(p,q):return sum(u*v for u,v in zip(p,q))
def project(q,x,z):return [dot(q,x),dot(q,z)]
def arc(s,m):
    a=m['reference_angle_rad']+s/m['radius_um']
    delta=diff([cos(a),sin(a)],[cos(m['reference_angle_rad']),sin(m['reference_angle_rad'])])
    return [q+r*m['radius_um']for q,r in zip(m['reference_xy_um'],delta)],[-sin(a),cos(a)]
def plan():
    t=[r for r in rows(ROOT/'event_map_5098.csv.gz')if r['board']==BOARD and int(r['event'])in POINTS]
    raw={(int(r['event']),int(r['source'])):r for r in rows(EVENTS)if r['board']==BOARD and int(r['event'])in POINTS}
    evi=[r for r in rows(ROOT/'route_identity_2048.csv')if r['board']==BOARD and int(r['route'])in TRI]
    assert len(t)==6==len(raw)and len(evi)==3
    p=Path(evi[0]['original_path']);assert sha(p)==evi[0]['pinned_sha256']
    rts=jread(p)['routes']
    origin=json.loads(next(r['location_mm']for r in t if r['event']=='690'))
    xy={};paths={};geometry=[]
    local=lambda p:[1000*(p[i]-origin[i])for i in range(2)]
    for r in t:
        q=local(json.loads(r['location_mm']));n=int(r['event']);assert hypot(*diff(xy.setdefault(n,q),q))<1.e-7
    for n in TRI:
        a,b=sorted((r for r in t if int(r['source'])==n),key=lambda u:float(u['station_um']))
        first,last=int(a['event']),int(b['event']);pt=xy[first];end=xy[last]
        ds=float(b['station_um'])-float(a['station_um'])
        matches=[]
        for i,r in enumerate(rts[n-1]['parts']):
            if abs(float(r.get('z_mm',0))-origin[2])>1.e-9:continue
            for j,s in enumerate(r.get('primitives',[])):
                if s['kind']!='arc':continue
                center=local(s['center']);R=s['radius']*1000
                if max(abs(hypot(*diff(t,center))-R)for t in (pt,end))<1.e-7:matches.append((i,j,s,center,R))
        assert len(matches)==1
        i,j,s,center,R=matches[0]
        arg=atan2(*diff(pt,center)[::-1]);s1=(arg-s['start_angle'])*R;s2=s['sweep']*R-s1-ds
        assert R==15000 and min(s1,s2)>150 and s['sweep']>0
        part=dict(route=n,first=first,last=last,first_neighbor=int(a['neighbor']),last_neighbor=int(b['neighbor']),
               station_first_um=float(a['station_um']),station_last_um=float(b['station_um']),spacing_um=ds,
               center_xy_um=center,radius_um=R,reference_angle_rad=arg,reference_xy_um=pt,available_before_um=s1,available_after_um=s2,
               legacy_hash=a['primary_route_sha'],part_index_zero_based=i,primitive_index_zero_based=j,primitive_mm=s)
        for u,r in [(0.,a),(ds,b)]:
            eid=int(r['event']);w=raw[eid,n]
            q,v=arc(u,part);pos_err=hypot(*diff(q,xy[eid]))
            tan_err=hypot(*diff(v,[float(w['primary_tx']),float(w['primary_ty'])]))
            assert pos_err<1.e-7 and tan_err<1.e-10 and int(w['alignment'])==1
            geometry.append(dict(event=eid,route=n,neighbor=int(r['neighbor']),local_s_um=u,station_um=float(r['station_um']),
                angle_deg=float(r['angle_deg']),signed_turn_deg=float(r['signed_deg']),local_port=r['original_branch'],
                board_xy_mm=json.loads(r['location_mm'])[:2],height_mm=origin[2],X_um=q[0],Y_um=q[1],tangent_X=v[0],tangent_Y=v[1],
                curvature_inv_um=1/R,arc_center_X=center[0],arc_center_Y=center[1],radius_um=R,position_residual_um=pos_err,
                tangent_residual=tan_err,location_key=r['paired_location_key'],physical_crossing=r['undirected_key']))
        paths[n]=part
    frames={}
    for g in geometry:
        n=g['route'];k=g['event']
        z=[g['tangent_X'],g['tangent_Y']];x=[-z[1],z[0]];o=xy[k]
        basis=lambda v:project(diff(v,o),x,z)
        points={j:basis(p)for j,p in xy.items()}
        centers={j:basis(v['center_xy_um'])for j,v in paths.items()}
        tangents={r['route']:project([r['tangent_X'],r['tangent_Y']],x,z)for r in geometry if r['event']==k}
        assert abs(degrees(atan2(*tangents[g['neighbor']]))-g['signed_turn_deg'])<1.e-8
        frames[f'{n}_at_{k}']=dict(source=n,origin_event=k,origin_xy_um=o,x_axis_xy=x,z_axis_xy=z,
               events_xz_um=points,arc_centers_xz_um=centers,tangent_xz=tangents)
    lines=[]
    for k,m in paths.items():
        for i in range(-280,ceil(2*m['spacing_um'])+281):
            s=i*.5;p,t=arc(s,m)
            item=dict(route=k,s_from_first_um=s,board_X_um=p[0],board_Y_um=p[1],tx=t[0],ty=t[1])
            for name,f in frames.items():
                r=diff(p,f['origin_xy_um']);u,v=project(r,f['x_axis_xy'],f['z_axis_xy'])
                item['x_'+name]=u;item['z_'+name]=v
            lines.append(item)
    data=dict(layout=BOARD,origin_mm=origin,origin_event=690,local_axes='board X, Y in um, with height relative to 0.325 mm',
         frame_convention='x is left in the board, y is upward from board, z is the source tangent. x cross y = z.',
         width_um=7.,height_um=7.,core=1.5065,clad=1.5,lambda_um=1.31,points_xy_um=xy,arcs=paths,frames=frames,
         input_path=evi[0]['original_path'],input_sha=evi[0]['pinned_sha256'],
         sample_pitch_um=.5,max_chord_sag_um=.5**2/(8*15000)*1.00001,
         notes='All coordinates follow exact planar circular arcs. Sampled points are optional geometry aids only. Limit extrapolation to available_before and available_after.')
    save('triangle_690_geometry.json',data);table('triangle_690_events.csv',geometry);table('triangle_690_lines.csv',lines)
    print([(v['route'],v['first'],v['last'],v['spacing_um'])for v in paths.values()])
    print(max(r['position_residual_um']for r in geometry),max(r['tangent_residual']for r in geometry))
    return data,geometry,lines
if __name__=='__main__':plan()

