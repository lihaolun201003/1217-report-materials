"""Linear power balances and a telescoping decomposition of measured route transfers.
Only sampled planes enter. The residual window term includes all fields outside the
retained basis, numerical artifacts and projection error. It cannot isolate absorption.
"""
from aggregate import *
from itertools import combinations
def db(value):return -10*math.log10(value)
def point(v,key):
    p=lambda x:val(v,key+'_'+x)
    fw=p('fund');guided=p('guided');window=p('window');odd=p('oddX')+p('oddY')
    assert min(fw,guided,window)>0
    assert abs(guided-fw-odd)<3e-14
    return dict(fund=fw,odd=odd,outside=window-guided,window=window,guided=guided,
                monitor_db=db(fw),odd_fraction_db=db(fw/guided),outside_fraction_db=db(guided/window),window_db=db(window))
NAMES=['fund','odd','outside','window','guided','monitor_db','odd_fraction_db','outside_fraction_db','window_db']
PARTS=['monitor_db','odd_fraction_db','outside_fraction_db','window_db']
def calculate(data,native):
    by=defaultdict(list)
    for z in data:by[z['board'],z['route_id'],z['tier'],z['version'],z['monitor_sha256']].append(z)
    full={('2020.03',a['monitor_sha256']):a for a in old().values() if a['id'].startswith('LZ')}
    full.update({('2026',a['monitor_sha256']):a for a in native if a['group']=='whole' and a.get('fund_db')})
    sections=[];routes=[];contrasts=[];cases=defaultdict(dict)
    for (board,route,t,version,h),a in sorted(by.items()):
        links=[];source=full.get((version,h));a.sort(key=lambda q:int(q['segment']))
        title=dict(board=board,route_id=route,tier=t,version=version,monitor_sha256=h)
        start=prior=point(a[0],'input')
        for z in a:
            u=point(z,'input');v=point(z,'output')
            assert max(abs(u[k]-prior[k]) for k in NAMES)<1.e-10,(board,route,t,z['segment'])
            prior=v
            diff={k:v[k]-u[k] for k in NAMES}
            db_residual=diff['monitor_db']-sum(diff[k] for k in PARTS[1:])
            lin_residual=diff['fund']+diff['odd']+diff['outside']-diff['window']
            assert abs(diff['monitor_db']-val(z,'fund_raw_change_db'))<2.e-12
            assert abs(db_residual)<3.e-12 and abs(lin_residual)<3.e-14
            g=dict(**title,segment=z['segment'],arc=bool(z['R_mm']),length_mm=z['length_mm'],
                begin_mm=val(z,'begin_um')*.001,end_mm=val(z,'end_um')*.001,
                input_odd=u['odd'],output_odd=v['odd'],input_fund=u['fund'],output_fund=v['fund'],
                **{'change_'+k:q for k,q in diff.items()},odd_peak=z['odd_peak'],
                guided_raw_db=val(z,'guided_raw_change_db'),linear_error=lin_residual,log_error_db=db_residual,
                recovered_fund_over_005=diff['monitor_db']<-EPS,odd_drop_with_fund_return=diff['odd']<0 and diff['fund']>0,
                end_sample_error_um=z['sample_end_error_um'],oddY_in_phase_deg=z['oddY_phase_in_deg'])
            sections.append(g);links.append(g)
        end=prior
        grouped={k:sum(q['change_'+k] for q in links) for k in NAMES}
        assert max(abs(grouped[k]-(end[k]-start[k])) for k in NAMES)<3.e-12
        clipped=next((v for v in links if v['arc'] and v['change_monitor_db']<-EPS),None)
        peak=max(links,key=lambda q:float(q['odd_peak']))
        r=dict(**title,n_segments=len(a),n_arcs=sum(g['arc'] for g in links),start_power_fund=start['fund'],
            end_power_fund=end['fund'],**{'change_'+k:v for k,v in grouped.items()},
            linear_error=max(abs(v['linear_error']) for v in links),log_error_db=max(abs(v['log_error_db']) for v in links),
            recovered_fund_over_005=sum(v['recovered_fund_over_005'] for v in links),
            first_arc_with_fund_return=clipped['segment'] if clipped else None,
            largest_fund_recovery_db=max((-v['change_monitor_db'] for v in links if v['change_monitor_db']<0),default=None),
            max_odd_power=float(peak['odd_peak']),peak_segment=peak['segment'],odd_power_at_last_boundary=end['odd'],
            odd_power_peak_to_last_boundary_drop=float(peak['odd_peak'])-end['odd'],
            sampled_intervals_only=True)
        if source:
            r.update(native_deembedded_fund_db=val(source,'fund_db'),native_deembedded_guided_db=val(source,'guided_db'),
                port_and_reference_correction_db=val(source,'fund_db')-grouped['monitor_db'],
                native_minus_odd_term_db=val(source,'fund_db')-val(source,'guided_db')-grouped['odd_fraction_db'])
        routes.append(r)
        key=board,route
        assert (t,version) not in cases[key],key
        cases[key][t,version]=r,links
    for (board,route),panel in cases.items():
        for t0,t1 in [('M','U'),('M','F'),('F','U'),('F','R'),('R','U'),('F','F26'),('F26','U')]:
            choose=lambda t:panel.get((t,'2026')) or panel.get((t,'2020.03'))
            if not choose(t0) or not choose(t1):continue
            left,a=choose(t0);right,b=choose(t1)
            A={int(q['segment']):q for q in a};G={int(q['segment']):q for q in b}
            for i in sorted(set(A)|set(G)):
                u=A.get(i);v=G.get(i)
                if not u or not v:continue
                assert abs(u['end_mm']-v['end_mm'])<1e-8 and u['arc']==v['arc']
                c={k:v['change_'+k]-u['change_'+k] for k in PARTS}
                contrasts.append(dict(board=board,route_id=route,grid_left=t0,grid_right=t1,
                   version_left=left['version'],version_right=right['version'],segment=i,
                   arc=u['arc'],begin_mm=u['begin_mm'],end_mm=u['end_mm'],mesh_sample_pair=True,
                   **{'right_minus_left_'+k:val for k,val in c.items()},
                   left_sample_error_um=u['end_sample_error_um'],right_sample_error_um=v['end_sample_error_um'],
                   hash_left=left['monitor_sha256'],hash_right=right['monitor_sha256']))
    return sections,routes,contrasts
def update(new):
    data=readq(B/'section_evolution.csv')
    if not data:return
    sections,routes,contrasts=calculate(data,new)
    table(B/'power_segments.csv',sections);table(B/'power_routes.csv',routes)
    if contrasts:table(B/'power_step_contrast.csv',contrasts)
    save(B/'power_balance.json',dict(n_segments=len(sections),n_traces=len(routes),n_arc_segments=sum(q['arc'] for q in sections),
       n_traces_with_over005_return=sum(q['recovered_fund_over_005']>0 for q in routes),
       max_algebraic_closure_linear=max(q['linear_error'] for q in routes),
       max_algebraic_closure_db=max(q['log_error_db'] for q in routes),
       note='Arithmetic closure only. Changes are between actual interior sampled planes. The input/output port sections and straight-reference correction are separate.'))
if __name__=='__main__':update(native())
