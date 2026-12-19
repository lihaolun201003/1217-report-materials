"""Incidence, canonical identities and adjacent station pairs on the actual layouts.
Aliases mean physical geometry identity only. They are never removed from board totals.
"""
from p8_common import *
import math
BOARDS=('G4','variable_radius')
def key(r):return r['board'],int(r['event']),int(r['source'])
def label(r):return f"{r['board']}/{r['event']}/{r['source']}"
def why(q):
    if len(q)==1:return 'single layout instance'
    return 'identical ordered path hashes, station pair, signed folded angle, alignment, curvatures and XYZ'
def identify():
    ev=cread(ROOT/'directed_events_5098.csv.gz')
    d=defaultdict(list);u=defaultdict(list);by=defaultdict(list);seen=set()
    for v in ev:
        assert v['case_name']==label(v) and key(v)not in seen;seen.add(key(v))
        assert (int(v['alignment'])==1)==(v['original_branch']=='P3')
        by[key(v)[:2]].append(v);d[v['paired_location_key']].append(v)
    assert len(by)==2549 and len(d)==4714
    for a,b in by.values():
        assert a['neighbor']==b['source']and b['neighbor']==a['source']
        assert a['arm']!=b['arm']and a['original_branch']==b['original_branch']
        assert a['primary_route_sha']==b['secondary_route_sha']and b['primary_route_sha']==a['secondary_route_sha']
        assert abs(float(a['folded_deg'])+float(b['folded_deg']))<1.e-7
        pk=uid(sorted([a['paired_location_key'],b['paired_location_key']]))
        a['undirected_key']=b['undirected_key']=pk
        a['reciprocal']=label(b);b['reciprocal']=label(a)
        u[pk].append(sorted([a,b],key=key))
    assert len(u)==2357
    directed=[];undirected=[];identity={};station_worst=angle_worst=0.
    for pk,group in u.items():
        group=sorted(group,key=lambda t:key(t[0]))
        first,second=group[0];count=len(group);origin=first['board']+'/'+first['event']
        assert count in (1,2)and len({a['board']for a,b in group})==count
        members=[a['board']+'/'+a['event']for a,b in group]
        undirected.append(dict(undirected_key=pk,canonical_event=origin,members=members,instances=count,
            angle_deg=first['angle_deg'],shape=first['shape'],location_mm=first['location_mm'],
            source1=first['source'],source2=second['source'],branch=first['original_branch'],
            direction_1_key=first['paired_location_key'],direction_2_key=second['paired_location_key'],
            direction_1=label(first),direction_2=label(second)))
        for letter,(a,b)in enumerate(group):
            for direction,(v,ref)in enumerate(zip((a,b),(first,second)),1):
                same=d[v['paired_location_key']]
                assert sorted(map(label,same))==sorted(json.loads(v['same_route_and_station']))
                assert len(same)==count
                for col in ['primary_route_sha','secondary_route_sha','source','neighbor','shape','alignment','original_branch','location_mm',
                         'primary_kappa_before_inv_mm','primary_kappa_after_inv_mm','aligned_neighbor_kappa_before_inv_mm','aligned_neighbor_kappa_after_inv_mm']:
                    assert v[col]==ref[col],(label(v),col)
                ds=max(abs(float(v[k])-float(ref[k]))for k in ['station_um','secondary_station_um'])
                da=max(abs(float(v[k])-float(ref[k]))for k in ['angle_deg','folded_deg','signed_deg'])
                assert ds<1.e-6 and da<1.e-7
                station_worst=max(station_worst,ds);angle_worst=max(angle_worst,da)
                info={k:v[k]for k in ('board','event','source','neighbor','arm','case_name','shape','angle_deg','folded_deg','signed_deg',
                       'alignment','original_branch','primary_route_sha','secondary_route_sha','station_um','secondary_station_um','location_mm',
                       'primary_kappa_before_inv_mm','primary_kappa_after_inv_mm','aligned_neighbor_kappa_before_inv_mm','aligned_neighbor_kappa_after_inv_mm',
                       'paired_location_key','same_route_and_station','aliases','undirected_key','reciprocal')}
                info.update(canonical_event=origin,canonical_case=label(ref),direction=direction,
                     canonical_board=ref['board'],canonical_event_id=ref['event'],is_alias=bool(letter),
                     physical_location_weight=int(letter==0),physical_crossing_weight=int(letter==0 and direction==1),
                     layout_direction_weight=1,layout_crossing_weight=int(direction==1),layout_instances=count,
                     angle_difference_deg=da,max_station_difference_um=ds,neighbor_output_local=v['original_branch'],
                     neighbor_input_local='P4' if v['original_branch']=='P3'else'P3',mirror_to_positive_fold=float(v['folded_deg'])<0.,
                     alias_scope='physical paths and stations only',reason=why(same))
                directed.append(info);identity[key(v)]=info
    directed.sort(key=key)
    assert sum(x['layout_direction_weight']for x in directed)==5098
    assert sum(x['layout_crossing_weight']for x in directed)==2549
    assert sum(x['physical_location_weight']for x in directed)==4714
    assert sum(x['physical_crossing_weight']for x in directed)==2357
    aliases=[r for r in directed if r['is_alias']]
    assert len(aliases)==384 and len({x['undirected_key']for x in aliases})==192
    for q in directed:
        if q['is_alias']:assert identity[q['canonical_board'],int(q['canonical_event_id']),int(q['source'])]['is_alias']==False
    table('event_map_5098.csv.gz',directed);table('event_aliases_384.csv',aliases);table('distinct_crossings_2357.csv',undirected)
    summary=dict(identity_by_ordered_path=True,layout_directed=len(directed),layout_events=len(by),distinct_directed=len(d),
        distinct_events=len(u),redundant_directed=len(aliases),redundant_events=len(by)-len(u),max_station_difference_um=station_worst,
        max_angle_difference_deg=angle_worst,boards={s:sum(x['board']==s for x in directed)for s in BOARDS},
        note='Use physical_location_weight for unique directed geometries. Use layout_direction_weight for either board. A port direction is independent of source-reversal or optical calibration.')
    return identity,summary
if __name__=='__main__':
    mapping,info=identify();save('INCIDENCE.json',info);print(info)

