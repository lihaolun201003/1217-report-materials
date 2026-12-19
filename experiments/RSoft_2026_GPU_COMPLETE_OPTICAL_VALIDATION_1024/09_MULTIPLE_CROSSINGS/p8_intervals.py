"""Physical arc distances and coverage of consecutive crossing windows."""
from p8_incidence import *
from statistics import median
PLAN={('G4',699,535,542):'G',('G4',699,571,575):'H',
      ('variable_radius',699,366,369):'V',('variable_radius',699,397,399):'R'}
TRI={('variable_radius',559,690,684),('variable_radius',744,720,684),('variable_radius',980,720,690)}
def old_station(r):return float(r['primary_station_mm'])*1000.-float(r['primary_station_correction_um'])
def collect():
    groups=defaultdict(list)
    inc={key(v):v for v in rows(ROOT/'event_map_5098.csv.gz')}
    routes={(v['board'],int(v['route'])):v for v in rows(ROOT/'route_identity_2048.csv')}
    for r in rows(EVENTS):
        if r['board']not in BOARDS:continue
        info=inc[key(r)]
        assert abs(float(r['primary_station_mm'])*1.e3-float(info['station_um']))<1.e-7
        assert info['primary_route_sha']==routes[r['board'],int(r['source'])]['legacy_geometry_sha']
        groups[r['board'],int(r['source'])].append((info,r))
    allroutes=[];pairs=[];near=[];tied=[];cases=defaultdict(list)
    for (board,source),rec in routes.items():
        group=sorted(groups[board,source],key=lambda t:float(t[0]['station_um']))
        ids=[int(a['event'])for a,b in group];t=[float(a['station_um'])for a,b in group]
        assert len(set(ids))==len(ids) and (not t or 0.<min(t)<=max(t)<float(rec['length_mm'])*1.e3)
        index0=len(pairs);run=1 if ids else 0;longest=run
        for i,(a,b)in enumerate(group):
            candidates=[j for j in (i-1,i+1)if 0<=j<len(ids)]
            span=min((abs(t[j]-t[i])for j in candidates),default=None)
            nearest=[ids[j]for j in candidates if abs(abs(t[j]-t[i])-span)<1.e-7]
            current=bool(nearest)
            assert current==bool(b['primary_adjacent_event'])
            before=raw=error=change=None
            if current:
                before=int(b['primary_adjacent_event']);prior=ids.index(before);raw=float(b['primary_next_separation_um'])
                previous=abs(old_station(b)-old_station(group[prior][1]));error=previous-raw;change=span-raw
                assert abs(error)<1.e-7 and before in nearest
                assert abs(change)<.002
            loc=dict(board=board,source=source,event=ids[i],order=i+1,source_stage='physical arc',
                station_um=t[i],previous_id=ids[i-1]if i else None,next_id=ids[i+1]if i+1<len(ids)else None,
                nearest_events=nearest,nearest_spacing_um=span,prior_nearest=before,prior_spacing_um=raw,
                prior_reconstruction_delta_um=error,station_correction_delta_um=change,nearest_tie=len(nearest)>1,
                original_half_um=float(b['half_um']),prior_2L=asbool(b['close_pair_2L']),
                canonical_case=a['canonical_case'],direction_key=a['paired_location_key'])
            near.append(loc)
            if len(nearest)>1:tied.append(loc)
            if not i:continue
            x,y=group[i-1];d=t[i]-t[i-1];assert d>0
            l,r=float(y['half_um']),float(b['half_um']);overlap=l+r-d
            ev=(board,source,ids[i-1],ids[i])
            if overlap>0:
                run+=1;assert ev in TRI
            else:run=1
            longest=max(run,longest)
            # Keys depend on both complete source/neighbor paths at two stations.
            # The route membership is independent of any absent third arm.
            token=uid([x['paired_location_key'],a['paired_location_key']])
            cases[token].append(ev)
            continuous=int(y['primary_last'])==int(b['primary_first'])
            if continuous:assert abs(float(y['k1_after'])-float(b['k1_before']))<1.e-9
            assigned=PLAN.get(ev)
            plan='joint_triangle'if ev in TRI else 'continuous_699_and_local_'+assigned if assigned else 'continuous_699'if source==699 else 'unmeasured_interval'
            pair=dict(board=board,source=source,order_first=i,order_last=i+1,events=[ids[i-1],ids[i]],
                 first=ids[i-1],last=ids[i],first_neighbor=int(x['neighbor']),last_neighbor=int(a['neighbor']),
                 same_neighbor=x['neighbor']==a['neighbor'],first_shape=x['shape'],last_shape=a['shape'],
                 first_angle_deg=x['folded_deg'],last_angle_deg=a['folded_deg'],first_branch=x['original_branch'],last_branch=a['original_branch'],
                 first_station_um=t[i-1],last_station_um=t[i],separation_um=d,
                 before_half_um=l,after_half_um=r,signed_clearance_um=-overlap,overlapping_local_windows=overlap>0,
                 uninterrupted_primitive=continuous,first_primitive=y['primary_last'],last_primitive=b['primary_first'],
                 outgoing_kappa_first_inv_mm=y['k1_after'],incoming_kappa_last_inv_mm=b['k1_before'],
                 same_local_curvature=abs(float(y['k1_after'])-float(b['k1_before']))<1.e-10,
                 first_direction_key=x['paired_location_key'],last_direction_key=a['paired_location_key'],
                 primary_route_sha=a['primary_route_sha'],interval_key=token,plan_reference=plan,case_group=assigned,
                 triage='joint_window_required' if overlap>0 else 'retain_joint_uncertainty',
                 absolute_xt_db=None,isolated_additivity_proved=False)
            pairs.append(pair)
        dataset=pairs[index0:]
        allroutes.append(dict(board=board,source=source,route_length_um=float(rec['length_mm'])*1000.,
              ordered_events=ids,ordered_stations_um=t,events=len(ids),intervals=len(dataset),shortest_um=min((q['separation_um']for q in dataset),default=None),
              longest_um=max((q['separation_um']for q in dataset),default=None),longest_connected_window_chain=longest,
              overlaps=sum(q['overlapping_local_windows']for q in dataset),priorities=[q['plan_reference']for q in dataset if q['plan_reference']!='unmeasured_interval'],
              route_key=rec['legacy_geometry_sha'],fully_additive_qualified=False if dataset else None))
    assert len(allroutes)==2048 and len(pairs)==3804 and len(near)==5098
    assert len(cases)==3641
    for q in pairs:
        aliases=cases[q['interval_key']]
        q['same_interval']=aliases
        assert len(aliases)in (1,2)
        q['physical_weight']=int(aliases[0]==(q['board'],q['source'],q['first'],q['last']))
    done={t['group']:t for t in rows(ROOT/'spacing_support.csv')if t['scope']=='fund'}
    span_rows=[{k:r[k]for k in ('group','board','events','scope','min_target_um','max_target_um','reference_um')}for r in done.values()]
    table('interval_scan_ranges.csv',span_rows)
    for q in pairs:
        # Within-span is a count of distances only. It never qualifies a different geometry.
        eligible=[k for k,t in done.items()if float(t['min_target_um'])<=q['separation_um']<=float(t['max_target_um'])]
        q['spacing_only_matches']=eligible
        q['matched_local_geometry']=q['case_group']in eligible
        if q['case_group']in done:assert q['matched_local_geometry']
    assert {q['case_group']for q in pairs if q['case_group']}==set(PLAN.values())
    assert sum(q['overlapping_local_windows']for q in pairs)==3
    assert sum(q['prior_2L']for q in near)==6
    for r in near:
        assert r['prior_2L']==any(r['board']==a and r['source']==b and r['event']in (c,d) for a,b,c,d in TRI)
    table('ordered_routes_2048.csv.gz',allroutes);table('nearest_event_5098.csv.gz',near);table('adjacent_intervals_3804.csv.gz',pairs)
    table('shortest_intervals.csv',sorted(pairs,key=lambda q:q['separation_um'])[:30])
    summaries=[]
    for board in BOARDS:
        a=[q for q in allroutes if q['board']==board];b=[q for q in pairs if q['board']==board]
        d=[q['separation_um']for q in b]
        summaries.append(dict(board=board,no_crossings=sum(r['events']==0 for r in a),one_crossing=sum(r['events']==1 for r in a),
           multiple_crossings=sum(r['events']>1 for r in a),intervals=len(b),unique_across_boards_assigned=sum(q['physical_weight']for q in b),
           shortest_um=min(d),median_um=median(d),max_um=max(d),overlap=sum(q['overlapping_local_windows']for q in b),
           uninterrupted=sum(q['uninterrupted_primitive']for q in b),range_only_without_geometry=sum(bool(q['spacing_only_matches'])and not q['matched_local_geometry']for q in b),
           spacing_and_geometry=sum(q['matched_local_geometry']for q in b),same_neighbor=sum(q['same_neighbor']for q in b),
           most_crossings=max(q['events']for q in a),full_route_699=sum(q['source']==699 for q in b)))
    table('interval_distribution.csv',summaries)
    info=dict(route_count=len(allroutes),intervals=len(pairs),independent_intervals=len(cases),routes_multiple=sum(q['events']>1 for q in allroutes),
       distinct_measured_scan_geometries=sum(q['matched_local_geometry']for q in pairs),overlapping_local_windows=3,
       position_checks=sum(q['nearest_spacing_um']is not None for q in near),
       max_prior_reconstruction_delta_um=max(abs(q['prior_reconstruction_delta_um']or 0)for q in near),
       max_correction_delta_um=max(abs(q['station_correction_delta_um']or 0)for q in near),nearest_ties=len(tied),
       tables=summaries,sources={str(k):sha(k)for k in [ROOT/'event_map_5098.csv.gz',ROOT/'route_identity_2048.csv',ROOT/'interval_scan_ranges.csv',EVENTS]},
       scope='Spacing by itself does not establish optical additivity. Coordinate overlap refers to the legacy windows only.')
    save('INTERVALS.json',info)
    if tied:table('nearest_ties.csv',tied)
    print('route audit',len(pairs),len(cases),len(tied),summaries)
if __name__=='__main__':collect()

