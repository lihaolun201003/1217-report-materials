"""Verify original route and local-frame identities. No optical solution is computed."""
from p8_common import *
sys.path.insert(0,str(S/'scripts'))
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import spatial
SCHEMES=('G4','variable_radius')
def get_routes():
    src=P.parents[1]/'experiments/variable_bend_radius_1024'
    evidence=jread(P/'00_audit/geometry_evidence.json')['schemes']
    legacy=jread(RAW/'old.json')
    hist=[];data={};dig={}
    for tag in SCHEMES:
        path=src/('00_baseline_frozen' if tag=='G4' else '')/'routes_l3d.json'
        pinned=sha(path);assert pinned==evidence[tag]['sha256']
        routes=jread(path)['routes']
        assert len(routes)==len(legacy[tag])==1024
        for i,(raw,r) in enumerate(zip(legacy[tag],routes),1):
            assert int(raw['route_id'])==i==r['route_id']
            assert len(raw['parts'])==len(r['parts'])
            assert all(all(v==full[k] for k,v in old.items()) for old,full in zip(raw['parts'],r['parts'])),(tag,i)
            ident=uid(raw['parts'])
            data[tag,i]=r;dig[tag,i]=ident
            hist.append(dict(board=tag,route=i,length_mm=r['length_mm'],part_count=len(raw['parts']),original_path=str(path),
               pinned_sha256=pinned,route_record_sha=uid(r),legacy_geometry_sha=ident,matched_legacy_fields=True))
    table('route_identity_2048.csv',hist)
    return data,dig
def main():
    routes,dig=get_routes()
    geom={(r['scheme'],int(r['event_id'])):r for r in rows(J/'geometry_inventory.csv') if r['scheme'] in SCHEMES}
    assert Counter(k[0] for k in geom)=={'G4':1283,'variable_radius':1266}
    changes=defaultdict(dict)
    for x in rows(PC/'curvature_panel/directional_changes.csv'):
        changes[x['board'],int(x['event']),int(x['source'])][x['scope']]=x
    rows_out=[];pairs=defaultdict(list);near=defaultdict(list)
    proofs=[]
    for r in rows(EVENTS):
        if r['board'] not in SCHEMES:continue
        tag=r['board'];event=int(r['event']);arm=r['arm'];other='b' if arm=='a' else 'a'
        m=geom[tag,event]
        i=int(r['source']);j=int(r['neighbor'])
        assert i==int(m[arm+'_route_id']) and j==int(m[other+'_route_id'])
        assert m['structure_audit_unordered']==r['shape']
        assert abs(abs(float(r['folded_deg']))-float(m['angle_deg']))<1e-7
        pos=json.loads(m[arm+'_position_mm'])
        ds=(float(r['primary_station_mm'])-float(m[arm+'_station_mm']))*1000.
        dt=(float(r['other_station_mm'])-float(m[other+'_station_mm']))*1000.
        ident=uid([dig[tag,i],dig[tag,j],round(float(r['primary_station_mm']),8),round(float(r['other_station_mm']),8),
                 [round(v,8) for v in pos],round(float(r['folded_deg']),7)])
        pair=f'{tag}/{event}/{i}'
        pairs[ident].append(pair)
        change=changes[tag,event,i]
        evidence={}
        for scope,record in change.items():
            for k in ('adopted_delta_db','anchor_arc_db','anchor_tangent_db','MF_db','MW_db','FU_db','tier'):
                evidence['old_'+scope+'_'+k]=record.get(k)
        description=dict(board=tag,event=event,arm=arm,source=i,neighbor=j,shape=r['shape'],angle_deg=float(m['angle_deg']),
                    folded_deg=float(r['folded_deg']),signed_deg=float(r['signed_native_deg']),alignment=r['alignment'],
                    location_mm=pos,original_branch=r['branch'],station_um=float(r['primary_station_mm'])*1000.,
                    secondary_station_um=float(r['other_station_mm'])*1000.,station_recalculation_difference_um=ds,other_station_difference_um=dt,
                    nearest_joint_um=m[arm+'_nearest_joint_um'],nearest_lift_um=m[arm+'_nearest_lift_um'],
                    primary_kappa_before_inv_mm=r['k1_before'],primary_kappa_after_inv_mm=r['k1_after'],
                    aligned_neighbor_kappa_before_inv_mm=r['k2_before'],aligned_neighbor_kappa_after_inv_mm=r['k2_after'],
                    primary_route_sha=dig[tag,i],secondary_route_sha=dig[tag,j],paired_location_key=ident,case_name=pair,**evidence)
        rows_out.append(description)
        if i==699:
            near[tag].append((description,r))
    assert len(rows_out)==5098
    for x in rows_out:
        x['same_route_and_station']=pairs[x['paired_location_key']]
        x['aliases']=len(x['same_route_and_station'])-1
    target=[x for x in rows_out if (x['board'],x['event']) in {('G4',29),('G4',581),('variable_radius',508),('variable_radius',406),
       ('variable_radius',417),('variable_radius',54)} or x['source']==699]
    for x in target:
        if (x['board'],x['event'])==('G4',29):
            assert f'variable_radius/508/{x["source"]}' in x['same_route_and_station']
    table('directed_events_5098.csv.gz',rows_out)
    table('priority_events.csv',target)
    paths=[];p699=[]
    for tag in SCHEMES:
        geom699=routes[tag,699]
        design=spatial.derive(geom699['parts'])
        seq=design['sequence'];L=sum(p[0] for p in seq)
        assert abs(L-geom699['length_mm']*1000.)<1e-4
        ordered=sorted(near[tag],key=lambda v:v[0]['station_um'])
        assert len(ordered)==(7 if tag=='G4' else 5)
        previous=None
        for n,(x,r) in enumerate(ordered):
            i=int(r['primary_first']);length,kx,ky=seq[i]
            s=sum(v[0] for v in seq[:i])+float(r['primary_before_um'])
            assert r['primary_first']==r['primary_last'] and abs(ky)<1.e-15
            assert r['k2_before']==r['k2_after'] and r['k1_before']==r['k1_after']
            assert abs(kx-.001*float(r['k1_before']))<1e-15
            assert abs(s-x['station_um'])<1e-5 and abs(length-float(r['primary_before_um'])-float(r['primary_after_um']))<1e-5
            p699.append(dict(order=n+1,spacing_from_previous_um=None if previous is None else s-previous['station_um'],previous_event=previous['event'] if previous else None,**x))
            previous=x
        data=dict(board=tag,route=699,length_um=L,route_hash=dig[tag,699],sequence=seq,sequence_sha=uid(seq),events=[v[1] for v in ordered],
            positions_evidence=str(EVENTS),positions_evidence_sha=sha(EVENTS),source_geometry_sha=sha(S/'scripts/spatial.py'))
        save('path699_'+tag+'.json',data)
        paths.append(dict(board=tag,source=699,length_um=L,events=[r['event'] for r in data['events']],sequence_sha=uid(seq)))
    table('route699_events.csv',p699)
    groups=Counter((x['board'],x['shape']) for x in rows_out if x['arm']=='a')
    result=dict(groups={'/'.join(k):v for k,v in groups.items()},route_count=len(routes),events=len(geom),directions=len(rows_out),
       independent_directed_location_keys=len(pairs),aliases=sum(len(v)-1 for v in pairs.values()),G4_29_var_508_both_arms_same=True,
       max_station_difference_um=max(abs(x[k]) for x in rows_out for k in ('station_recalculation_difference_um','other_station_difference_um')),
       centerline_key_tolerance='Compare reduced full-route parts by exact SHA, then stations and coordinates rounded to 1e-8 mm and folded angle to 1e-7 deg. IDs and weights remain separate.',
       paths699=paths,sources={str(p):sha(p) for p in (RAW/'old.json',EVENTS,J/'geometry_inventory.csv',PC/'curvature_panel/directional_changes.csv',P/'00_audit/geometry_evidence.json',S/'scripts/spatial.py')})
    save('HISTORY.json',result)
    print({k:v for k,v in result.items() if k not in ('sources','paths699')})
if __name__=='__main__':main()
