"""Pair native observations by physical pose and route digest. Strictly preserve the legacy comparisons."""
from aggregate import *
import statistics
H=V/'07_loss_model_fitting/propagator/full_route'
MIDS=[139,629,637,643,650,697,701,793,873,897,973]
FIDS=[139,637,697,873,897]

def loss(q,sc):return val(q,sc+'_db')
def sign(d):
    if d is None:return None
    if d < -EPS:return 'F_lower'
    if d > EPS:return 'E_lower'
    return 'within_0.005'
def score(x):
    return dict(n=len(x),bias_db=statistics.fmean(x),mae_db=statistics.fmean(map(abs,x)),rmse_db=math.sqrt(statistics.fmean(z*z for z in x)),
        max_abs_db=max(map(abs,x)),within_005=sum(abs(z)<=EPS for z in x))
def controls(by):
    init=load(SW/'initial.json');supp=load(SW/'adaptive.json')
    assert not (init.keys()&supp.keys())
    sw=init|supp;assert len(sw)==186
    pred={(q['pair'],q['model'],q['scope']):q for q in read(SW/'controlled_contrasts.csv') if q['contrast']=='F-E'}
    valid={q['id']:q for q in read(SW/'controlled_domain.csv')}
    plans=set()
    for f in sorted(B.glob('*_index.csv')):
        for q in read(f):
            if q['category'] in ('sweep','efpure'):plans.add((q['name'],q['tier']))
    if (B/'56_ef_pilot_index.csv').is_file():
        for q in read(B/'pilot_alias.csv'):
            name=q['name'];alias=load(B/'jobs'/q['covered_by'][4:]/'case.json')
            assert alias['design_sha256']==q['design_sha256'] and alias['sequence']==sw[name]['sequence']
            plans.add((name,q['tier']))
    assert sum(t=='M' for _,t in plans)==186
    compare=[];quali=[];arms=[]
    for p in sorted({v['pair'] for v in sw.values()}):
        k='s'+p
        E,F=sw[k+'E'],sw[k+'F']
        assert all(E[key]==F[key] for key in ('pair','theta','R','height'))
        gaps={s:math.dist(E['stats'][s],F['stats'][s]) for s in ('start_mm','end_mm','t_in','t_out')}
        assert max(gaps.values())<1.e-8
        for t in 'MFU':
            if (k+'F',t) not in plans and (k+'E',t) not in plans:continue
            assert (k+'F',t) in plans and (k+'E',t) in plans,(p,t)
            e=by.get((k+'E',t));f=by.get((k+'F',t))
            if side(e)!='2026':e=None
            if side(f)!='2026':f=None
            rec=dict(pair=p,grid=t,dataset='initial' if k+'E' in init else 'adaptive',height_um=F['height'],angle_deg=F['theta'],
                 R_mm=F['R'],F_run_mm=F['run_mm'],F_ratio=F['peak_to_through_angle_ratio'],
                 E_length_mm=E['stats']['length_mm'],F_length_mm=F['stats']['length_mm'],
                 length_F_minus_E_mm=F['stats']['length_mm']-E['stats']['length_mm'],
                 E_local_ok=valid[k+'E']['meets_local_router_conditions'],F_local_ok=valid[k+'F']['meets_local_router_conditions'],
                 start_gap_mm=gaps['start_mm'],end_gap_mm=gaps['end_mm'],t_in_gap=gaps['t_in'],t_out_gap=gaps['t_out'],
                 n_2026_arms=int(bool(e))+int(bool(f)),E_evidence=evidence(e),F_evidence=evidence(f))
            quali.append(rec)
            for q,suffix in [(e,'E'),(f,'F')]:
                if q:
                    assert q['name']==k+suffix
                    arms.append(dict(id=q['name'],grid=t,pair=p,family=suffix,fund_db=q['fund_db'],guided_db=q['guided_db'],
                       end_oddX=q['end_oddX'],end_oddY=q['end_oddY'],peak_odd=q['peak_odd'],status=q['status'],monitor_sha256=q['monitor_sha256'],evidence=evidence(q)))
            if rec['n_2026_arms']!=2:continue
            for sc in SC:
                Δ=loss(f,sc)-loss(e,sc);prop=rec['length_F_minus_E_mm']*.005
                meter=qual(e,sc)+qual(f,sc)
                state='UNCONVERGED' if max(pwr(e),pwr(f))>.0005 or max(qual(e,sc),qual(f,sc))>EPS else 'PARTIALLY_VALIDATED'
                out=dict(**rec,scope=sc,version=side_pair(e,f),E_db=loss(e,sc),F_db=loss(f,sc),F_minus_E_db=Δ,
                   propagation_difference_db=prop,total_difference_db=Δ+prop,readout_variation_sum_db=meter,
                   excess_decision=sign(Δ),total_decision=sign(Δ+prop),status=state)
                for model in ('FFT_M','FFT_F','h28w','s28w'):
                    pv=val(pred.get((p,model,sc)),'delta_db')
                    out[model+'_contrast_db']=pv
                    out['native_minus_'+model+'_db']=sub(Δ,pv)
                compare.append(out)
    table(B/'equal_pose_coverage.csv',quali)
    table(B/'native_sweep_arms.csv',arms)
    prior={(h,t):z for (h,t),z in old().items() if h in sw}
    assert len(prior)==2
    historical=[];union=[]
    for name,v in sorted(sw.items()):
        formerly={t:q for (h,t),q in prior.items() if h==name}
        current={t:by[name,t] for t in 'MFU' if (name,t) in by and side(by[name,t])=='2026'}
        assigned=''.join(t for t in 'MFU' if (name,t) in plans)
        union.append(dict(id=name,pair=v['pair'],family=v['family'],planned_2026=assigned,
            old_grids=''.join(formerly),old_observed=bool(formerly),new_grids=''.join(current),new_observed=bool(current),
            any_native=bool(formerly or current),all_assigned_2026=set(assigned)<=set(current),
            evidence_2020=' '.join(y['path'] for y in formerly.values()),evidence_2026=' '.join(evidence(y) for y in current.values())))
        for tier,archived in formerly.items():
            for sc in SC:
                historical.append(dict(id=name,scope=sc,tier_archive=tier,archived_db=loss(archived,sc),
                  archived_monitor_sha=archived['monitor_sha256'],origin=archived['path'],
                  **{'new_'+t+'_db':loss(v,sc) for t,v in current.items()},
                  **{'new_'+t+'_minus_archived_db':loss(v,sc)-loss(archived,sc) for t,v in current.items()},
                  same_mesh_replayed=tier in current))
    table(B/'sweep_coverage_186.csv',union)
    table(B/'sweep_legacy_anchors.csv',historical)
    # A design comparison at one pitch is a partial observation. Only separately observed
    # multi-grid pairs can be called insensitive to the tested pitch variations.
    groups=defaultdict(dict)
    for q in compare:groups[q['pair'],q['scope']][q['grid']]=q
    for d in groups.values():
        arms=list(d.values())
        ds=[q['F_minus_E_db'] for q in arms]
        checks=[max(abs(q[s+'_db']-r[s+'_db']) for s in 'EF') for q,r in zip(arms,arms[1:])]
        for q in arms:
            q.update(n_pair_grids=len(d),native_contrast_spread_db=(max(ds)-min(ds)) if len(ds)>1 else None,
                max_arm_grid_change_db=max(checks) if checks else None,
                same_sign_all_measured=all(sign(u)==sign(ds[0]) for u in ds) if len(ds)>1 else None,
                screen_pass_MFU=(max(checks)<=EPS and max(ds)-min(ds)<=EPS and all(z['status']=='PARTIALLY_VALIDATED' for z in arms)) if len(d)==3 else None)
    table(B/'native_equal_pose.csv',compare)
    sums=[]
    for t in 'MFU':
        for sc in SC:
            block=[q for q in quali if q['grid']==t]
            vals=[q for q in compare if q['scope']==sc and q['grid']==t]
            complete=len(vals)
            sums.append(dict(tier=t,scope=sc,pairs_planned=len(block),n_arms=sum(q['n_2026_arms'] for q in block),pairs_complete=complete,
             F_lower_by_over005=sum(q['F_minus_E_db']<-EPS for q in vals),E_lower_by_over005=sum(q['F_minus_E_db']>EPS for q in vals),
             unresolved_at005=sum(abs(q['F_minus_E_db'])<=EPS for q in vals),readout_failed=sum(q['status']=='UNCONVERGED' for q in vals),
             median_F_minus_E_db=statistics.median(q['F_minus_E_db'] for q in vals) if vals else None,
             mean_F_minus_E_db=statistics.fmean(q['F_minus_E_db'] for q in vals) if vals else None,
             n_local_dual_ok=sum(flag(q['E_local_ok']) and flag(q['F_local_ok']) for q in vals)))
    table(B/'equal_pose_summary.csv',sums)
def readbudgets(wanted):
    out={}
    f=B/'frozen_route_budgets.csv'
    assert sha(f)==load(B/'source_locks.json')['budgets_sha256']
    import csv
    with f.open(encoding='utf-8-sig',newline='') as fp:
        for q in csv.DictReader(fp):
            key=q['board'],int(q['route_id'])
            if key in wanted:out[key+(q['scope'],)]=q
    return out
def route_case(board,i,t):return ('Z1778' if board=='O0' else board,int(i),t)
def observations(a,n):
    old={};new={}
    for (key,tier),x in a.items():
        if not key.startswith('LZ'):continue
        label,i=key[1:].split('_')
        kk=route_case(label,i,tier[-1]);assert kk not in old
        old[kk]=x
    assert len(old)==15
    for x in n:
        if x['group']!='whole':continue
        kk=route_case(x['board'],x['route_id'],x['tier'])
        assert kk not in new
        y=load(R/x['path']/'case.json')
        new[kk]=dict(x,geometry_sha256=y['details'].get('route_sha256'))
    return old,new
def geometry(route,sc,obs,budgets):
    board,i,t=route
    q=budgets.get((board,i,sc))
    mm=val(obs,'length_mm') if obs.get('length_mm') else val(obs,'length_um')*.001
    if q:
        assert abs(mm-val(q,'length_mm'))<.00001
        if obs.get('geometry_sha256'):assert q['route_hash']==obs['geometry_sha256']
    total=loss(obs,sc)+mm*.005
    lo=val(q,'lo_db');hi=val(q,'hi_db')
    return dict(board=board,route_id=i,tier=t,scope=sc,version=side(obs),installed=board not in ('E139','Inserted_E'),
        geometry_sha256=q['route_hash'] if q else obs.get('geometry_sha256'),length_mm=mm,propagation_db=mm*.005,native_excess_db=loss(obs,sc),
        native_plus_propagation_db=total,nominal_sum_db=val(q,'total_db'),same_grid_sum_db=val(q,'same_'+t+'_total_db'),
        native_minus_nominal_db=sub(total,val(q,'total_db')),native_minus_same_grid_sum_db=sub(total,val(q,'same_'+t+'_total_db')),
        pressure_lo_db=lo,pressure_hi_db=hi,inside_pressure_range=lo<=total<=hi if q else None,
        end_oddX=obs.get('end_oddX'),end_oddY=obs.get('end_oddY'),end_guided=obs.get('end_guided'),end_window=obs.get('end_window'),
        largest_odd_fraction=obs.get('peak_odd'),readout_variation_db=qual(obs,sc),excess_power_fraction=pwr(obs),
        measurement_status='PARTIALLY_VALIDATED' if comparable(obs,sc) else 'UNCONVERGED',
        native_path=obs['path'],monitor_sha256=obs['monitor_sha256'],evidence=evidence(obs),trace=obs.get('trace_path'))
def evaluate(old,new):
    lock=load(B/'source_locks.json')
    assert sha(B/'locked_predictions_52.csv')==lock['locked_predictions_sha256']
    ref={(x['model'],x['board'],x['route_id'],x['grid']):x for x in read(H/'comparison_coverage.csv')}
    predictions=[];claims=[]
    for p in read(B/'locked_predictions_52.csv'):
        key=route_case(p['board'],p['route_id'],p['grid'])
        former=ref[p['model'],p['board'],p['route_id'],p['grid']]
        assert p['prediction_sha256']==former['prediction_sha'] and p['geometry_sha256']==former['route_hash']
        primary=key in old
        assert primary==(former['timing']!='not_observed')
        x=old.get(key,new.get(key))
        if x and primary:assert former['monitor']==x['monitor_sha256']
        if x and not primary:
            assert x['geometry_sha256']==p['geometry_sha256'] and x['sequence_sha256']==p['seq_sha256']
        q=dict(model=p['model'],board=p['board'],route_id=p['route_id'],grid=p['grid'],registered=p['registered'],
            historical_timing=former['timing'],legacy_observed=primary,covered=bool(x),version=side(x),
            added_native_2026=bool(x and not primary),replicated_in_2026=primary and key in new,
            prediction_sha256=p['prediction_sha256'],monitor_sha256=x['monitor_sha256'] if x else None,evidence=evidence(x))
        claims.append(q)
        if x:
            for sc in SC:
                d=loss(p,sc)-loss(x,sc)
                predictions.append(dict(**q,scope=sc,predicted_db=loss(p,sc),native_excess_db=loss(x,sc),
                  prediction_minus_native_db=d,agreement_005=abs(d)<=EPS,comparable_metering=comparable(x,sc)))
    assert len(claims)==52 and sum(q['legacy_observed'] for q in claims)==24
    table(B/'comparison_coverage_52.csv',claims)
    table(B/'prediction_errors.csv',predictions)
    summary=[]
    for mode in ('fixed','variable'):
        for sc in SC:
            for group in ['all_observed','subsequent_to_lock','new_2026','legacy']:
                v=[x['prediction_minus_native_db'] for x in predictions if x['model']==mode and x['scope']==sc and
                     (group=='all_observed' or group=='subsequent_to_lock' and x['historical_timing'] in ('subsequent','not_observed')
                         or group=='new_2026' and x['added_native_2026'] or group=='legacy' and x['legacy_observed'])]
                if v:summary.append(dict(model=mode,scope=sc,group=group,**score(v)))
    table(B/'prediction_summary.csv',summary)
def continuous(old,new,by):
    total=old|new
    budgets=readbudgets({k[:2] for k in total})
    measurements=[geometry(route,sc,v,budgets) for d in (old,new) for route,v in d.items() for sc in SC]
    table(B/'continuous_observations.csv',measurements)
    current={(q['board'],q['route_id'],q['tier'],q['scope']):q for q in measurements}
    migrations=[]
    for route in sorted(set(old)&set(new)):
        for sc in SC:
            first,last=old[route],new[route]
            migrations.append(dict(board=route[0],route_id=route[1],tier=route[2],scope=sc,legacy_db=loss(first,sc),
                current_db=loss(last,sc),delta_db=loss(last,sc)-loss(first,sc),old_monitor=first['monitor_sha256'],new_monitor=last['monitor_sha256']))
    table(B/'route_migration.csv',migrations)
    grid=[]
    for board,i in sorted(set(k[:2] for k in total)):
        for sc in SC:
            records={t:current[board,i,t,sc] for t in ('M','F','U','R','F26') if (board,i,t,sc) in current}
            if not records:continue
            def z(t):return records.get(t,{}).get('native_excess_db')
            fine=[t for t in 'MFU' if t in records];vals=[z(t) for t in fine]
            pairs=[abs(y-x) for x,y in zip(vals,vals[1:])]
            worst=max(pairs,default=None)
            pass0=all(v['measurement_status']=='PARTIALLY_VALIDATED' for v in records.values())
            failure=not pass0 or (worst is not None and worst>EPS)
            grid.append(dict(board=board,route_id=i,scope=sc,tiers=''.join(fine),same_version=len({q['version'] for q in records.values()})==1,
                 **{t+'_version':records[t]['version'] for t in fine},
                 **{t+'_db':z(t) for t in ('M','F','U','R','F26')},
                 F_minus_M_db=sub(z('F'),z('M')),U_minus_F_db=sub(z('U'),z('F')),U_minus_M_db=sub(z('U'),z('M')),
                 R_minus_F_db=sub(z('R'),z('F')),U_minus_R_db=sub(z('U'),z('R')),F26_minus_F_db=sub(z('F26'),z('F')),
                 max_measured_step_db=worst,screen_pass_MFU=(not failure) if len(fine)==3 else None,
                 status='UNCONVERGED' if failure else 'PARTIALLY_VALIDATED'))
    table(B/'complete_route_grid_changes.csv',grid)
    groups=[]
    for t in 'MFU':
        for sc in SC:
            for name in ('Z1778','O1','O2'):
                x=current.get((name,610,t,sc))
                base=current.get(('Z1778',610,t,sc))
                if x is None:continue
                groups.append(dict(board='O0' if name=='Z1778' else name,scope=sc,grid=t,version=x['version'],O0_version=base['version'] if base else None,
                   native_excess_db=x['native_excess_db'],total_db=x['native_plus_propagation_db'],propagation_db=x['propagation_db'],nominal_db=x['nominal_sum_db'],
                   total_minus_O0_db=x['native_plus_propagation_db']-base['native_plus_propagation_db'] if base else None,
                   sum_minus_O0_db=x['nominal_sum_db']-base['nominal_sum_db'] if base else None,
                   measurement_status=x['measurement_status'],evidence=x['evidence']))
    table(B/'O0_O1_O2_610.csv',groups)
    pre={(q['board'],int(q['route_id']),q['grid']):q for q in read(WH/'whole/matched/predictions.csv')}
    pose={int(q['route_id']):q for q in read(G/'matched_endpoints.csv')}
    results=[];cover=[]
    for t,ids in [('M',MIDS),('F',FIDS)]:
        for i in ids:
            c1=('Z2188',i,t);c2=('Z2177',i,t)
            a=total.get(c1);b=total.get(c2);complete=bool(a and b)
            info=pose[i]
            assert max(float(info[k]) for k in ['error_start_mm','error_end_mm','error_t_in','error_t_out'])<1.e-8
            l1=by.get((info['control_id'],t));l2=by.get((info['new_id'],t))
            head=dict(route_id=i,grid=t,native_arms=int(bool(a))+int(bool(b)),native_2026_arms=int(c1 in new)+int(c2 in new),
               paired=complete,version=side_pair(a,b),Z2188_version=side(a),Z2177_version=side(b),Z2188_evidence=evidence(a),Z2177_evidence=evidence(b))
            cover.append(head)
            if not complete:continue
            for sc in SC:
                z1=current[c1+(sc,)];z2=current[c2+(sc,)]
                d=loss(b,sc)-loss(a,sc);local=sub(loss(l2,sc),loss(l1,sc))
                p=loss(pre[c2],sc)-loss(pre[c1],sc)
                propagation=z2['propagation_db']-z1['propagation_db']
                results.append(dict(**head,scope=sc,local_control_id=info['control_id'],local_new_id=info['new_id'],
                    local_paired_version=side_pair(l2,l1),local_excess_delta_db=local,
                    native_Z2188_excess_db=loss(a,sc),native_Z2177_excess_db=loss(b,sc),
                    whole_Z2177_minus_Z2188_db=d,whole_minus_local_delta_db=sub(d,local),
                    nominal_sum_difference_db=z2['nominal_sum_db']-z1['nominal_sum_db'],
                    propagation_delta_db=propagation,total_difference_db=d+propagation,locked_model_delta_db=p,
                    model_minus_native_delta_db=p-d,pass_readout=comparable(a,sc) and comparable(b,sc)))
    assert len(cover)==16
    table(B/'matched_route_coverage.csv',cover)
    table(B/'Z2177_minus_Z2188.csv',results)
def update(a,n,by):
    controls(by)
    old,new=observations(a,n)
    evaluate(old,new);continuous(old,new,by)
if __name__=='__main__':
    a=old();n=native();update(a,n,get_pairs(a,n)[0])
