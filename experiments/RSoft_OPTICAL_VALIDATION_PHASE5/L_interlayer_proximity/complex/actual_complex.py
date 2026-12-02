"""Reconstruct selected finite local pairs from the physical primitives, then propagate the two guides and the one-guide control."""
import run_complex as m
import csv, hashlib, json, sys, numpy as np
from pathlib import Path
specs={
 '512_E4.278.2:2.498.6:0.0':2000, '512_E4.180.6:0.242.6:0.0':600,
 '512_E4.43.5:0.205.3:0.0':1500, 'G4.227.2:1.239.0:1.0':600,
 '512_E4.142.14:1.250.2:2.0':1000}
def load():
    events={}
    for scheme in ['G4','512_E4']:
        with (m.L/'geometry'/f'{scheme}.csv').open(encoding='utf8',newline='') as f:
            events.update({r['event_id']:r for r in csv.DictReader(f) if r['event_id'] in specs})
    assert len(events)==len(specs)
    keys={(e['scheme'],e['route_'+p],e['segment_'+p]) for e in events.values() for p in 'ab'}
    rows={}
    audit=m.L.parent/'00_audit/REAL_GEOMETRY_REQUIREMENTS.csv'
    with audit.open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            k=r['scheme'],r['route_a'],r['segment_a']
            if k in keys and r['record_type'] in ['line','arc','transition']:rows[k]=r
    return events,rows
def xyz(row,s):
    p=json.loads(row['members']);l=float(row['length_mm'])
    if p['kind']=='transition':
        first=s<=l/2; radius=p['radius_mm']
        t=np.where(first,s,l-s)/radius
        h=radius*2*np.sin(t/2)**2*np.sign(p['z1']-p['z0'])
        along=np.where(first,radius*np.sin(t),p['footprint_mm']-radius*np.sin(t))
        x,y=np.array(p['start'])[:,None]+np.array(p['direction'])[:,None]*along
        z=np.where(first,p['z0']+h,p['z1']-h)
    elif p['kind']=='arc':
        theta=p['start_angle']+np.sign(p['sweep'])*s/p['radius']
        x=p['center'][0]+p['radius']*np.cos(theta)
        y=p['center'][1]+p['radius']*np.sin(theta)
        z=np.full_like(x,float(row['z_a_mm']))
    else:
        x,y=np.array(p['p0'])[:,None]+(np.array(p['p1'])-p['p0'])[:,None]*s/l
        z=np.full_like(x,float(row['z_a_mm']))
    return np.stack([x,y,z],axis=1)
def local(ev,rows,requested):
    data=[];sources=[]
    for tag in 'ab':
        r=rows[ev['scheme'],ev['route_'+tag],ev['segment_'+tag]];sources.append(r)
        base=float(r['s_a_mm']);length=float(r['length_mm'])
        sc=np.clip(float(ev['s_'+tag+'_closest_mm'])-base,0,length)
        # At most one-micron chords around each actual closest point.
        rad=requested/1500+.04
        lo=max(0,sc-rad);hi=min(length,sc+rad)
        s=np.linspace(lo,hi,1+int(np.ceil((hi-lo)/.001)))
        pos=xyz(r,s)*1000
        data.append(pos)
        if tag=='a':
            v=xyz(r,np.array([max(0,sc-.0001),min(length,sc+.0001)]))
            tangent=v[1,:2]-v[0,:2];tangent/=np.linalg.norm(tangent)
            org=xyz(r,np.array([sc]))[0]*1000
    tperp=np.array([-tangent[1],tangent[0]])
    tracks=[]
    for track in data:
        u=(track[:,:2]-org[:2])@tangent;v=(track[:,:2]-org[:2])@tperp
        z=track[:,2]-org[2]
        if u[-1]<u[0]:u=u[::-1];v=v[::-1];z=z[::-1]
        assert np.all(np.diff(u)>0)
        tracks.append((u,v,z))
    lo=max(-requested/2,*[t[0][0] for t in tracks]);hi=min(requested/2,*[t[0][-1] for t in tracks])
    assert hi-lo>30
    def evaluate(c,s):
        a,b=tracks
        return np.interp(s+lo,a[0],a[1]),np.interp(s+lo,a[0],a[2]),np.interp(s+lo,b[0],b[1]),np.interp(s+lo,b[0],b[2])
    cfg=dict(id='real_'+ev['event_id'].replace(':','-').replace('.','_'),kind='actual_'+ev['event_class'],height=float(ev['dz_um']),angle=float(ev['signed_angle_deg']),offset=0.,length=hi-lo,axis_a_tangent=tangent.tolist(),launch_plane_offset_um=lo,output_plane_offset_um=hi,
        event_id=ev['event_id'],sources=[r['members'] for r in sources],source_path=[r['source'] for r in sources],source_z_mm=[[r['z_a_mm'],r['z_b_mm']] for r in sources])
    return cfg,evaluate
def main():
    events,rows=load()
    tables={f:m.read_csv(m.L/f) for f in ['vertical_crossing_coupling.csv','transition_neighbour_coupling.csv']}
    for k,v in tables.items():tables[k]=[r for r in v if r.get('record_type')!='actual pair one-way scalar propagation diagnostic']
    modes={};log=[];report=[]
    deps=hashlib.sha256((m.HERE/'run_complex.py').read_bytes()+Path(__file__).read_bytes()).hexdigest()+np.__version__+m.scipy.__version__
    for eid,ev in events.items():
        c,coords=local(ev,rows,specs[eid])
        m.centers=coords
        runs=[]
        for h,dz,pad,reverse in [(1.,3.,18.,False),(.7,1.5,22.,False),(.7,1.5,22.,True)]:
            if h not in modes:modes[h]=m.basis(h)
            sig=hashlib.sha256((deps+json.dumps([c,h,dz,pad,reverse],sort_keys=True)).encode()).hexdigest()
            path=m.HERE/'cases'/(c['id']+'_'+sig[:16]+'.json')
            if path.exists():v=json.loads(path.read_text())
            else:
                v=m.sim(c,h,dz,pad,reverse,*modes[h]);v.update(input_sha256=sig,utc=m.utc(),numpy=np.__version__,scipy=m.scipy.__version__)
                m.dump(path,v)
            v['file']=str(path.relative_to(m.L));runs.append(v);log.append(v)
        coarse,fine,reverse=runs
        p,b=fine['cross_00_pair_control'];pc,bc=coarse['cross_00_pair_control'];pr,br=reverse['cross_00_pair_control']
        delta=abs(10*np.log10(p/pc));rec=abs(10*np.log10(p/pr))
        margin=min(10*np.log10(max(float(r['cross_00_pair_control'][0]),1e-300)/max(float(r['cross_00_pair_control'][1]),1e-300)) for r in runs)
        ok=delta<3 and rec<3 and margin>=10 and p>=1e-12
        r=dict(case=eid,geometry='actual finite local common-propagation window',structure=ev['event_class'],record_type='actual pair one-way scalar propagation diagnostic',
            evidence='B' if ok else 'D',center_distance_um=fine['min_center_um'],board_pair_min_lower_um=ev['distance_lower_um'],board_pair_min_upper_um=ev['distance_upper_um'],
            actual_route_angle_deg=ev['signed_angle_deg'],actual_projected_angle_deg=ev['projected_angle_deg'],
            input_mode='A forward fundamental',output_port='B route-forward' if float(ev['signed_angle_deg'])<90 else 'B route-backward (co-oriented wave only)',
            propagation_length_um=c['length'],geometric_length_A_common_station_d_le_100um=fine['same_station_length_within_100um'],
            board_105um_interval_lengths_A_B_mm=ev['action_a_geom_mm']+' / '+ev['action_b_geom_mm'],power_pair_00=p,power_control_00=b,
            power_pair_odd_x=fine['cross_odd_x_pair_control'][0],power_control_odd_x=fine['cross_odd_x_pair_control'][1],
            power_pair_odd_y=fine['cross_odd_y_pair_control'][0],power_control_odd_y=fine['cross_odd_y_pair_control'][1],
            p_00_engineering_candidate=p if ok else '',p_00_numerical_sensitivity_low=min(p,pc,pr) if ok else '',p_00_numerical_sensitivity_high=max(p,pc,pr) if ok else '',
            grid_step_padding_change_db=delta,reciprocal_change_db=rec,min_pair_over_control_db=margin,
            source_coarse=coarse['file'],source_fine=fine['file'],source_reciprocal=reverse['file'],wavelength_um=1.31,core_size_um='7 x 7',n_core=1.5065,n_clad=1.5,
            absolute_directional_power_grade='E',v2_release=False,validity='finite extracted subsection, no continuation of remaining guide paths, no vector absolute port calibration')
        table='transition_neighbour_coupling.csv' if 'transition' in ev['event_class'] else 'vertical_crossing_coupling.csv'
        tables[table].append(r);report.append(dict(event=eid,evidence=r['evidence'],length_um=c['length'],power=p,background=b,margin_db=margin,grid_spread_db=delta))
    for k,t in tables.items():m.write_csv(m.L/k,t)
    m.dump(m.HERE/'actual_cases.json',dict(utc=m.utc(),events=report,simulations=len(log),max_rss_mib=max(r['rss_mib'] for r in log),min_free_gib=min(r['free_gib'] for r in log),min_disk_free_gib=min(r['disk_free_gib'] for r in log),sum_wall_s=sum(r['elapsed_seconds'] for r in log)))
    print(json.dumps(report),flush=True)
if __name__=='__main__': main()
