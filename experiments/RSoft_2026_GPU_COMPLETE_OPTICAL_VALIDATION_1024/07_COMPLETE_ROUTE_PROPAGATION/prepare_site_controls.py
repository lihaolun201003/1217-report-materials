"""Reproduce the original D placement branches and archived two-site E insertion.
Uses only the 2020 project geometry. Does not change the routing or modify the archive."""
from prepare_diagnostic import *
I=SW/'installed_sites'
DATA=SW/'controlled_D.json'
PATCH=I/'Z2177_joint_insertions.json'
legacy={(r['id'],r['tier']):r for f in [NR/'beam_pairs.csv',NR/'supplement/monitor_pairs.csv'] for r in cread(f)}
planned={(r['name'],r['tier']):r for root in [P,B] for f in root.glob('*_index.csv')
          if not f.name.startswith(('59_','60_')) for r in cread(f) if r['is_reference']=='False'}
def refid(L,t):
    for tag,path in [('local',P),('route',B)]:
        k='ruler_'+tag+'_'+t;f=path/'jobs'/k/'case.json'
        if f.is_file() and jread(f)['settings']['length_um']>=L+200:return 'bpm_'+k
    raise KeyError((L,t))
def placement():
    db=jread(DATA);assert len(db)==58
    base=jread(SW/'initial.json')
    specs=[]
    for n,row in db.items():
        if (n,'M') in planned:continue
        pair=row['pair'];alt=base['s'+pair+'F'];q=row['stats']
        assert max(math.dist(q[k],alt['stats'][k]) for k in ('start_mm','end_mm','t_in','t_out'))<1.e-8
        assert abs(db['s'+pair+'D']['stats']['length_mm']-db['s'+pair+'Dhalf']['stats']['length_mm'])<1e-9
        details=dict(pair=pair,family=row['placement'],source_file=str(DATA),source_sha256=uid(row),study='traditional placement')
        if (n,'M') in legacy:
            assert row['placement']=='D'
            details.update(reason='same-version control against Dhalf, E and F',legacy_monitor=legacy[n,'M']['monitor_sha256'])
        else:assert row['placement']=='Dhalf'
        order=47.1+float(q['length_mm'])*.024
        item=normal_case(B,'other',n,'M',row['sequence'],order,refid=refid(q['length_mm']*1000,'M'),details=details)
        specs.append(item)
    assert len(specs)==31
    add('59_placement',specs)
def sites():
    q=jread(PATCH);source=sp.BOARDS['Z2177'];base=sp.routes(source)
    assert q['source']=='Z2177' and q['source_sha']==sha(source)
    assert q['clearance']['pass_'] and not q['clearance']['unresolved'] and not q['clearance']['violations']
    assert not q['included_in_milp']
    grid=jread(I/'site_geometry.json');orig=jread(G/'centerlines.json')
    sources=[];specs=[]
    for change in q['patch']:
        label=change['id'];source_idx=change['route_id'];original=base[source_idx-1];route=change['route']
        assert source_idx in (697,701) and uid(route)==change['new_sha'] and uid(original)==change['original_sha']
        direct,metadata=from_geom('Z2177',source_idx,original,source,sha(source))
        replacement,record=from_geom('Inserted_E',source_idx,route,PATCH,sha(PATCH))
        site=grid[label];x=site['metadata'];assert x['lower_um']>50 and x['clearance_pass']
        assert x['original_family']=='F' and x['other_family']=='E'
        assert max(math.dist(metadata['stats'][k],record['stats'][k]) for k in ('start_mm','end_mm','t_in','t_out'))<1e-8
        diff=record['stats']['length_mm']-metadata['stats']['length_mm']
        assert abs(diff-(x['new_mm']-x['installed_mm']))<1e-8
        record.update(reference_board='Z2177',site_name=label,original_sha256=change['original_sha'],
            role='legacy site alternative, not installed',clearance_lower_um=x['lower_um'])
        for t in 'MF':
            # If a trial appears under an older local-control name, use that single computation.
            ls=[]
            for n,geo in [(x['source_id'],orig[x['source_id']]),(label,site)]:
                if (n,t) in planned:
                    job_id=planned[n,t]['id']
                else:
                    assert (n,t) in legacy
                    job=normal_case(P if n==x['source_id'] else B,'device' if n==x['source_id'] else 'other',n,t,geo['sequence'],
                        45.15 if t=='M' else 48.4,refid=refid(sum(a[0] for a in geo['sequence']),t),
                        details=dict(study='same-version installed-site comparison',site=label,legacy_monitor=legacy[n,t]['monitor_sha256']))
                    job_id=job['id'];specs.append(job)
                ls.append(job_id)
            k=f'Z2177_{source_idx}';alt=f'Inserted_E_{source_idx}'
            priority=57.5 if t=='M' else 65.95
            if (k,t) in planned:
                original_id=planned[k,t]['id']
            else:
                assert t=='F' and source_idx==701
                job=normal_case(B,'whole',k,t,direct,priority,refid='bpm_ruler_route_'+t,details=metadata)
                original_id=job['id'];specs.append(job)
            job=normal_case(B,'whole',alt,t,replacement,priority+.05,refid='bpm_ruler_route_'+t,details=record)
            job.update(group='site_alternative',limit=2)
            specs.append(job)
            sources.append(dict(site=label,route_id=source_idx,tier=t,original_id=original_id,alternative_id=job['id'],
                source_local=ls[0],trial_local=ls[1],original_sha=change['original_sha'],alternative_sha=change['new_sha'],
                length_delta_mm=diff,clearance_lower_um=x['lower_um'],clearance_upper_um=x['upper_um'],included_in_milp=False))
    cwrite(B/'site_whole_controls.csv',sources)
    for name,root in [('60_site_local',P),('60_site_propagation',B)]:
        group=[v for v in specs if v['cwd'].startswith(root.name)]
        assert len(group)==len({v['id'] for v in group})
        if root==B:add(name,group)
        else:
            archive_panel(root,name,group)
            f=root/(name+'.pending.jsonl')
            if f.exists() and '--activate' in sys.argv:f.replace(root/(name+'.queue.jsonl'))
if __name__=='__main__':placement();sites()
