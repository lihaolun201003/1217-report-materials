"""Physical-scope checks. H repeats its original conjunctive test; the extra
aperture, station and tail checks remain independent of the raw gate.
"""
from p1h_measure import *
A_H=(7.5,12.5,25.,5.7021484597)
F_H=(64.3207113805,90.)
def num(x,k):
    v=x.get(k)
    if v is None or v=='':return None
    return float(v)
def angle(x):return round(num(x,'angle_deg'),10)
def maxabs(values):return max([abs(x) for x in values if x is not None],default=None)
def assess_h(observations,version):
    gates=[]
    for a in A_H:
        for ob in ('fund','guided_scalar_three'):
            points={}
            for v in observations:
                if v['engine']!='beamprop' or v['port']!='P2'or v['observable']!=ob or angle(v)!=a:continue
                if v['family']=='P2' and (v['scope'] not in ('baseline','historical_pair','global_mode0')or num(v,'grid_um')!=.25 or num(v,'step_um')!=.35 or a==A_H[-1]):continue
                k=tuple(num(v,f) for f in ['grid_um','step_um','pad_um','pade_order'])
                points[k]=v
            configs=[(.25,.35,24,2),(.175,.35,24,2),(.125,.35,24,2),(.175,.175,24,2),(.175,.35,30,2),(.175,.35,24,3)]
            vals=[num(points.get(k,{}),'excess_il_db')for k in configs]
            x,y,z,step,pad,pa=vals
            ds=[delta(y,x),delta(z,y),delta(step,y),delta(pad,y),delta(pa,y)]
            full=None not in ds
            u=sum(map(abs,ds)) if full else None
            env=maxabs([delta(num(r,'excess_il_db'),z)for r in points.values()])if z is not None else None
            gate=bool(full and z>0 and u<=min(.005,z/3) and env is not None and env<=min(.005,z/3))
            port_stable=full and all(points[k]['status']=='PARTIALLY_VALIDATED'for k in configs)
            gates.append(dict(version=version,angle_deg=a,solver='BeamPROP',mode_scope='fund'if ob=='fund'else'guided',required_inputs=6,
                   observed_inputs=sum(v is not None for v in vals),selected_il_db=z,
                   adjacent_coarse_to_mid_db=ds[0],adjacent_mid_to_fine_db=ds[1],step_ofat_db=ds[2],
                   window_ofat_db=ds[3],pade_ofat_db=ds[4],observed_envelope_db=env,summed_factor_excursions_db=u,
                   full_h_numeric_gate=gate,strict_additional_control=port_stable,
                   status='CONVERGED'if gate and port_stable else 'UNCONVERGED'if full else 'UNRESOLVED',
                   scope='relative scalar through IL only',source_pairs=[points[k]['case_id']for k in configs if k in points]))
    for a in F_H:
        rows0=[v for v in observations if v['family']=='H'and v['engine']=='fullwave'and angle(v)==a and num(v,'dt_requested')]
        fixed_dt={num(r,'actual_dt_ct_um')for r in rows0 if num(r,'dt_requested')==.081875}
        def select(grid=.27,stop=190,pml=2,half=True,dt=.081875,kind='fund_overlap',port=11,age=0):
            return next((r for r in rows0 if (num(r,'grid_um'),num(r,'stop_time_um'),num(r,'pml_um'),asbool(r['half']),
                        num(r,'dt_requested'),r['observable'],num(r,'port_z_um'),num(r,'window_age'))==(grid,stop,pml,half,dt,kind,port,age)),{})
        levels=[select(grid=h)for h in (.32,.27,.24)]
        x,y,z=[num(t,'excess_il_db')for t in levels]
        others={'port':select(port=9),'time_window':select(age=1),'stop_time':select(stop=240),'pml':select(pml=3),
                'full_domain':select(half=False),'time_step':select(dt=.0655),'projection':select(kind='ey_file_overlap')}
        changes={k+'_ofat_db':delta(num(v,'excess_il_db'),y)for k,v in others.items()}
        changes['reference_definition_ofat_db']=delta(num(levels[1],'output_only_excess_il_db'),y)
        ds=[delta(y,x),delta(z,y),*changes.values()]
        u=sum(map(abs,ds)) if None not in ds else None
        minimum=min((min(num(t,'cross_input_power'),num(t,'straight_input_power'))for t in rows0 if t['observable']in ('fund_overlap','ey_file_overlap')),default=None)
        full=bool(u is not None and len(fixed_dt)==1 and None not in fixed_dt and minimum is not None and minimum>=.01)
        gate=bool(full and z>0 and u<=min(.005,z/3))
        port_stable=full and all(num(t,'other_core_clearance_um')>0 for t in rows0)
        gates.append(dict(version=version,angle_deg=a,solver='FullWAVE',mode_scope='fund',required_inputs=7,observed_inputs=len({q['case_id']for q in rows0}),
              selected_il_db=z,adjacent_coarse_to_mid_db=ds[0],adjacent_mid_to_fine_db=ds[1],**changes,
              observed_envelope_db=maxabs(ds),summed_factor_excursions_db=u,full_h_numeric_gate=gate,
              min_input_readout=minimum,validated_time_steps=sorted(fixed_dt,key=str),strict_additional_control=port_stable,
              status='CONVERGED'if gate and port_stable else 'UNCONVERGED'if u is not None and minimum is not None and minimum>=.01 else 'UNRESOLVED',
              scope='relative fundamental transmission only',source_pairs=sorted({t['case_id']for t in rows0})))
    return gates
def by_mesh(obs):
    pools=defaultdict(dict)
    for v in obs:
        if v['family']=='P1' and v['port']in ('P2','P3','P4')and v['observable'] in ('fund','guided_relative_only'):
            key=('P1',angle(v),v['observable'],v['port'],num(v,'port_z_um'),None)
        elif v['family']=='P2'and v['case_id'].startswith('P2_a'):
            key=('P2',angle(v),v['observable'],v['port'],None,num(v,'step_um'))
        else:continue
        pools[key][num(v,'grid_um')]=v
    checks=[]
    families={'P1':[(.24,.18),(.18,.15),(.15,.12),(.12,.10),(.10,.08)],'P2':[(.25,.175),(.175,.125),(.25,.10),(.10,.0875)]}
    for (name,a,ob,port,d,dz),G in pools.items():
        for coarse,fine in families[name]:
            if coarse not in G or fine not in G:continue
            l,r=G[coarse],G[fine]
            field='excess_il_db'if port=='P2'else'screened_relative_xt_db'
            val_l,val_r=[num(x,field)for x in (l,r)]
            change=delta(val_r,val_l)
            threshold=.005 if port=='P2'else 1.
            paired=all(x['status']=='PARTIALLY_VALIDATED'for x in (l,r))
            location=abs(num(l,'port_z_um')-num(r,'port_z_um'))
            ready=bool(paired and change is not None and location<1e-7)
            passed=bool(ready and abs(change)<=threshold)
            status='PARTIALLY_VALIDATED'if passed else'UNCONVERGED' if ready or'UNCONVERGED'in (l['status'],r['status']) else'UNRESOLVED'
            checks.append(dict(family=name,observable=ob,port=port,angle_deg=a,plane_um=d,dz_um=dz,coarse_um=coarse,fine_um=fine,
                 coarse_case_id=l['case_id'],fine_case_id=r['case_id'],coarse_db=val_l,fine_db=val_r,signed_change_db=change,
                 coarse_status=l['status'],fine_status=r['status'],station_offset_um=location,screen_limit_db=threshold,
                 local_mesh_screen_passed=passed,status=status,absolute_power_calibrated=False))
    return sorted(checks,key=lambda r:(r['family'],r['angle_deg'],r['observable'],r['port'],r['plane_um']or 0,-r['coarse_um']))
def p1_three_planes(obs):
    groups=defaultdict(dict)
    for v in obs:
        if v['family']=='P1'and v['port']in ('P2','P3','P4')and v['observable']=='fund':
            groups[v['case_id'],v['port']][int(float(v['port_z_um']))]=v
    items=[]
    for (name,port),g in groups.items():
        assert set(g)=={8,10,12}
        vals=[num(g[d],'excess_il_db' if port=='P2'else'screened_relative_xt_db')for d in (8,10,12)]
        candidates=[num(g[d],'excess_il_db' if port=='P2'else'historical_aperture_candidate_db')for d in (8,10,12)]
        clear=[num(g[d],'other_core_clearance_um')>0 for d in (8,10,12)]
        stable=all(x['status']=='PARTIALLY_VALIDATED'for x in g.values())
        limit=.005 if port=='P2'else 1.
        extent=span(vals);valid=stable and all(clear) and extent is not None
        state='PARTIALLY_VALIDATED'if valid and extent<=limit else 'UNCONVERGED'if valid or'UNCONVERGED'in (x['status']for x in g.values())else'UNRESOLVED'
        items.append(dict(case_id=name,angle_deg=angle(g[10]),grid_um=num(g[10],'grid_um'),port=port,
               d8_db=vals[0],d10_db=vals[1],d12_db=vals[2],raw_span_db=span(candidates),
               number_clear=sum(clear),number_individually_valid=sum(x['status']=='PARTIALLY_VALIDATED'for x in g.values()),
               span_db=extent if valid else None,screen_limit_db=limit,status=state,absolute_power_calibrated=False))
    return items
def p2_step(obs):
    groups=defaultdict(dict)
    for r in obs:
        if r['family']=='P2' and r['case_id'].startswith('P2_a')and num(r,'grid_um')==.25:
            groups[angle(r),r['observable'],r['port']][num(r,'step_um')]=r
    out=[]
    for (a,o,p),g in groups.items():
        if set(g)!={.35,.125}:continue
        h,l=g[.35],g[.125]
        offset=abs(num(h,'port_z_um')-num(l,'port_z_um'));th=.005 if p=='P2'else 1.
        k='excess_il_db' if p=='P2'else'screened_relative_xt_db'
        change=delta(num(l,k),num(h,k));both=all(v['status']=='PARTIALLY_VALIDATED' for v in (h,l))
        stage='UNRESOLVED'if change is None or offset>1e-7 or not both else'UNCONVERGED'if abs(change)>th else'PARTIALLY_VALIDATED'
        out.append(dict(angle_deg=a,grid_um=.25,observable=o,port=p,step_coarse_um=.35,step_fine_um=.125,
          coarse_case=h['case_id'],fine_case=l['case_id'],coarse_station_um=h['port_z_um'],fine_station_um=l['port_z_um'],
          station_offset_um=offset,raw_change_db=change,qualified_step_change_db=change if stage!='UNRESOLVED'else None,status=stage))
    return out
def migrate(obs,legacy):
    def key(t):return (t['family'],t['case_id'],t['port'],t['observable'],num(t,'window_age'),num(t,'port_z_um')if t['engine']=='fullwave' else None)
    archive={key(t):t for t in legacy}
    changes=[]
    for v in obs:
        k=key(v)
        if k not in archive:continue
        old=archive[k]
        if v['observable']=='flux'and v['family']=='P1':continue
        if v['port']=='P2':
            x,y=[num(t,'excess_il_db')for t in (old,v)]
        elif v['port'] in ('P3','P4'):
            x,y=[db(num(t,'cross_ratio'))for t in (old,v)]
        else:continue
        offset=abs(num(old,'port_z_um')-num(v,'port_z_um'))
        change=delta(y,x)
        limit=.005 if v['port']=='P2'else 1.
        calibrated=all(t['status']=='PARTIALLY_VALIDATED' for t in (v,old))
        ready=bool(offset<1e-7 and calibrated and change is not None)
        changes.append(dict(family=k[0],case_id=k[1],angle_deg=angle(v),grid_um=v['grid_um'],port=k[2],observable=k[3],window_age=k[4],
          old_z_um=num(old,'port_z_um'),new_z_um=num(v,'port_z_um'),station_offset_um=offset,old_diagnostic_db=x,new_diagnostic_db=y,
          old_status=old['status'],new_status=v['status'],signed_change_db=change,passes_local_screen=ready and abs(change)<=limit,
          status='PARTIALLY_VALIDATED'if ready and abs(change)<=limit else 'UNCONVERGED'if ready else 'UNRESOLVED',
          previous_monitor_sha256=old['pair_id'],previous_blank_sha256=old['control_id'],task=v['pair_id'],blank=v['control_id']))
    return changes
def verify_h():
    old=cread(X/'p1h_legacy_values.csv');gates=assess_h(old,'2020.03')
    recorded={(t['solver'],angle(t),t['mode_scope']):t for t in rows(HC/'convergence_checks.csv')}
    matches=[]
    for g in gates:
        legacy=recorded[g['solver'],angle(g),g['mode_scope']]
        for k in ('adjacent_coarse_to_mid_db','adjacent_mid_to_fine_db','observed_envelope_db','summed_factor_excursions_db',*[k for k in g if k.endswith('_ofat_db')]):
            diff=abs(num(legacy,k)-num(g,k))
            matches.append(dict(solver=g['solver'],angle_deg=angle(g),scope=g['mode_scope'],quantity=k,archived=num(legacy,k),recomputed=num(g,k),absolute_error=diff))
            assert diff<1.e-9,(angle(g),k,legacy[k],g[k])
        assert asbool(legacy['full_h_numeric_gate'])==g['full_h_numeric_gate']
    output(X/'p1h_legacy_H_gate.csv',gates);output(X/'p1h_legacy_H_gate_checks.csv',matches)
    print('H cases, numerical comparisons, max drift',len(gates),len(matches),max(t['absolute_error']for t in matches))
if __name__=='__main__':verify_h()
