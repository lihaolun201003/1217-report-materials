"""Compare empirical cohorts on identical discretizations and the finest tested rows.

Keep group means over pieces separate from means over routes. A paired
difference uses the finest jointly available grid or a fixed common grid;
no M-versus-X effect is silently charged as a class effect.
"""
from postbeam import NR,ME
from spatial import G
from common import *
from collections import Counter,defaultdict
OUT=ROOT/'14_tables'
GRIDS=['C','M','F','U','X','Z']
def compile_rows(strict):
    db=jread(G/'centerlines.json')
    raw={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv') if r['id'] in db and r['tier'] in GRIDS}
    observed={(r['id'],r['scope']):r for r in cread(ROOT/'numerical_convergence.csv')}
    origin=cread(G/'occurrences.csv');matches=cread(G/'matched_endpoints.csv')
    allrows=[];u={}
    for board in ['Z1778','Z2177','Z2188_D']:
        member=[v for v in origin if v['board']==board]
        if board=='Z2188_D':member=[dict(id=d['control_id'],route_id=d['route_id'],part=d['control_first']) for d in matches]
        assert len(member)==len({r['route_id'] for r in member})=={'Z1778':17,'Z2177':21,'Z2188_D':11}[board]
        for v in member:
            h=v['id'];r=db[h];s=r['stats']
            key=board,int(v['route_id'])
            assert key not in u
            grids=[t for t in GRIDS if (h,t) in raw]
            u[key]=(h,grids)
            if strict:assert set(grids)>=set('CMFU')
            for sc in ['fund','guided']:
                last=observed[h,sc]
                assert last['adopted_tier']==grids[-1]
                col=sc+'_db'
                def get(t):
                    return float(raw[h,t][col])
                def delta(a,b):return get(b)-get(a) if a in grids and b in grids else None
                k=raw[h,grids[-1]]
                assert abs(get(grids[-1])-float(last['value_db']))<1.e-9
                l=float(k['length_um'])*.001
                assert abs(s['length_mm']-l)<1.e-8
                di=dict(board=board,route_id=key[1],part_begin=int(v['part']),scope=sc,id=h,kind=r['kind'],simultaneous=bool(s['n_inclined_arcs']),
                    n_arcs=s['n_arcs'],n_lines=s['n_lines'],inclined_arcs=s['n_inclined_arcs'],height_um=s['dz_um'],
                    xy_angle_deg=s['theta_xy_abs_deg'],space_angle_deg=s['angle_3d_deg'],peak_grade=s['max_abs_slope'],
                    length_mm=l,propagation_db=.005*l,finest=grids[-1],status=last['status'],observed_db=get(grids[-1]),
                    total_local_db=get(grids[-1])+.005*l,pressure_lo_db=last['lower_db'],pressure_hi_db=last['upper_db'],
                    postC_step_max_db=last['max_adjacent_post_C_db'],MF_db=delta('M','F'),FU_db=delta('F','U'),UX_db=delta('U','X'),XZ_db=delta('X','Z'),
                    flagged_fft=last['flag_cross_solver'],monitor=k['monitor_sha256'])
                for t in GRIDS:
                    if t in grids:di[t+'_db']=get(t)
                allrows.append(di)
    assert len(u)==49 and len({h for h,_ in u.values()})==49
    cwrite(OUT/'real_devices.csv',allrows)
    summaries=[]
    for board in ['Z1778','Z2177','Z2188_D']:
        for group in ['combined','simultaneous','other'] if board!='Z2188_D' else ['control']:
            for scope in ['fund','guided']:
                take=[v for v in allrows if v['board']==board and v['scope']==scope and
                      (group in ['combined','control'] or v['simultaneous']==(group=='simultaneous'))]
                assert take
                for t in ['M','F','U','observed']:
                    if not all(t+'_db' in v for v in take):
                        assert not strict
                        continue
                    y=np.array([v[t+'_db'] for v in take])
                    j=t=='observed'
                    g=dict(board=board,subset=group,scope=scope,tier=t,n=len(y),mean_db=y.mean(),min_db=min(y),
                           median_db=np.median(y),p95_db=np.quantile(y,.95),max_db=max(y),highest_route_id=take[int(np.argmax(y))]['route_id'],
                           propagation_db=mean([v['propagation_db'] for v in take]),sum_excess_over_1024_db=y.sum()/1024,
                           mean_local_with_propagation_db=y.mean()+mean([v['propagation_db'] for v in take]))
                    if j:
                        for step in ['MF','FU','UX','XZ']:
                            diff=[v[step+'_db'] for v in take if v[step+'_db'] is not None]
                            g[step+'_n']=len(diff);g[step+'_over_005']=sum(abs(x)>.005 for x in diff)
                            if diff:g[step+'_bias_db']=mean(diff);g[step+'_mae_db']=mean(np.abs(diff));g[step+'_max_db']=max(np.abs(diff))
                        g['grid_counts']=dict(Counter(v['finest'] for v in take))
                        g['qualification_counts']=dict(Counter(v['status'] for v in take))
                    summaries.append(g)
    cwrite(OUT/'real_groups.csv',summaries)
    rows=[];right={(v['scope'],v['new_id']):v for v in cread(NR/'paired_replacements.csv')}
    meta={(v['id'],v['scope']):v for v in allrows}
    for m in matches:
        i=int(m['route_id'])
        left,ls=u['Z2188_D',i];target,rs=u['Z2177',i]
        assert left==m['control_id'] and target==m['new_id']
        common=[v for v in ls if v in rs]
        for grid in list(common)+['observed']:
            t=grid if grid!='observed' else common[-1]
            a=raw[left,t];b=raw[target,t]
            prop=(float(b['length_um'])-float(a['length_um']))*.000005
            for sc in ['fund','guided']:
                c=sc+'_db'
                base=float(a[c]);y=float(b[c])
                v=right[sc,target]
                if grid=='observed':
                    assert abs(float(v['delta_db'])-y+base)<1.e-10
                r=dict(route_id=i,scope=sc,grid=grid,compared_tier=t,installed_id=target,traditional_id=left,
                     family={'through_ramp':'F','skew_turn':'E'}[db[target]['kind']],
                     traditional_db=base,spatial_db=y,delta_db=y-base,propagation_delta_db=prop,total_delta_db=y-base+prop,
                     conversion_change_db=float(b['conversion_db'])-float(a['conversion_db']),
                     guided_change_db=float(b['guided_db'])-float(a['guided_db']),
                     delta_window_db=float(b['window_db'])-float(a['window_db']),
                     lowest_db=float(v['independent_box_min_db']),highest_db=float(v['independent_box_max_db']),
                     nominal_status_left=meta[left,sc]['status'],nominal_status_right=meta[target,sc]['status'])
                if sc=='fund':assert abs(r['conversion_change_db']+r['guided_change_db']-r['delta_db'])<1.e-10
                rows.append(r)
    summaries2=[]
    for sc in ['fund','guided']:
        for group in ['all','E','F']:
            for step in ['M','F','U','observed']:
                z=[v for v in rows if v['grid']==step and v['scope']==sc and (group=='all' or group==v['family'])]
                needed={'all':11,'E':3,'F':8}[group]
                if len(z)!=needed:
                    assert not strict and step=='U'
                    continue
                s=dict(scope=sc,family=group,grid=step,n=len(z),
                    mean_D_db=mean([v['traditional_db'] for v in z]),mean_new_db=mean([v['spatial_db'] for v in z]),
                    mean_delta_db=mean([v['delta_db'] for v in z]),mean_total_delta_db=mean([v['total_delta_db'] for v in z]),
                    sum_total_delta_over_1024_db=sum(v['total_delta_db'] for v in z)/1024,
                    lower_count=sum(v['total_delta_db']<0 for v in z),higher_ids=[v['route_id'] for v in z if v['total_delta_db']>0],
                    lower_across_box=sum(v['highest_db']+v['propagation_delta_db']<0 for v in z),
                    higher_across_box=sum(v['lowest_db']+v['propagation_delta_db']>0 for v in z),
                    envelope_low_mean_db=mean([v['lowest_db']+v['propagation_delta_db'] for v in z]),
                    envelope_high_mean_db=mean([v['highest_db']+v['propagation_delta_db'] for v in z]))
                summaries2.append(s)
                if group=='all':print(sc,step,s['lower_count'],s['higher_ids'],round(s['mean_delta_db'],6))
    cwrite(OUT/'local_pairs.csv',rows);cwrite(OUT/'local_pair_summary.csv',summaries2)
    if strict:assert len(summaries)==56 and len(summaries2)==24
    return summaries,summaries2
if __name__=='__main__':compile_rows('--partial' not in sys.argv)

