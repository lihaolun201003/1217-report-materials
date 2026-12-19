"""Same-pose controls beyond the 93 E/F pairs. Heterogeneous sources retain their own labels."""
from aggregate import *
import statistics
from equal_pose import loss
I=SW/'installed_sites'
def pair(a,b,sc):
    if not(a and b):return {}
    d=loss(a,sc)-loss(b,sc)
    return dict(first_db=loss(a,sc),second_db=loss(b,sc),contrast_db=d,paired_version=side_pair(a,b),
      first_evidence=evidence(a),second_evidence=evidence(b),first_sha256=a['monitor_sha256'],second_sha256=b['monitor_sha256'],
      both_readouts_pass=comparable(a,sc) and comparable(b,sc),
      max_readout_variation_db=max(qual(a,sc),qual(b,sc)),max_power_excess=max(pwr(a),pwr(b)))
def groups(rows,tag):
    out=[]
    for val0 in sorted({(v['contrast'],v['scope'],v['tier']) for v in rows}):
        members=[r for r in rows if (r['contrast'],r['scope'],r['tier'])==val0]
        sample=[r for r in members if r.get('contrast_db') is not None]
        clean=[v for v in sample if flag(v['both_readouts_pass']) and v['paired_version']=='2026']
        data=[v['contrast_db'] for v in clean]
        out.append(dict(contrast=val0[0],scope=val0[1],tier=val0[2],expected=len(members),observed=len(sample),paired_checked_2026=len(clean),
            version_mixed=sum(q['paired_version']=='mixed' for q in sample),
            median_checked_2026_db=statistics.median(data) if data else None,
            mean_checked_2026_db=statistics.fmean(data) if data else None,
            lower_over005=sum(v<-EPS for v in data),higher_over005=sum(v>EPS for v in data),
            within005=sum(abs(v)<=EPS for v in data)))
    table(B/(tag+'_summary.csv'),out)
def placement(by):
    base=load(SW/'controlled_D.json')|load(SW/'initial.json')
    old=read(SW/'controlled_contrasts.csv')
    source={(v['first_id'],v['second_id'],v['scope'],v['model']):v for v in old if v['contrast']!='F-E'}
    scheduled={(x['name'],x['tier']) for f in B.glob('*_index.csv') for x in read(f) if x['category']=='other'}
    trials=[]
    for (n,m,sc,model),x in source.items():
        if model!='h28w':continue
        p,q=base[n]['stats'],base[m]['stats']
        endpoint=max(math.dist(p[k],q[k]) for k in ('start_mm','end_mm'))
        tangent=max(math.dist(p[k],q[k]) for k in ('t_in','t_out'))
        assert max(endpoint,tangent)<1e-8
        dm=p['length_mm']-q['length_mm']
        assert abs(dm-val(x,'delta_mm'))<1e-8
        if x['contrast']=='Dhalf-D':assert abs(dm)<1e-8
        for t in ('M','F'):
            if t=='F' and (m,t) not in scheduled:continue
            a,b=by.get((n,t)),by.get((m,t))
            row=dict(pair=x['pair'],scope=sc,tier=t,contrast=x['contrast'],first=n,second=m,first_version=side(a),second_version=side(b),
              position_error_mm=endpoint,tangent_error=tangent,length_delta_mm=dm,angle_deg=x['theta_deg'],height_um=x['height_um'],
              radius_mm=x['R_mm'],h28w_db=x['delta_db'],s28w_db=source[n,m,sc,'s28w']['delta_db'],
              both_observed=bool(a and b),**pair(a,b,sc))
            if a and b:
                row.update(total_delta_db=row['contrast_db']+.005*dm,h28w_minus_native_db=val(row,'h28w_db')-row['contrast_db'],
                   s28w_minus_native_db=val(row,'s28w_db')-row['contrast_db'])
            trials.append(row)
    assert len(trials)==(29+4)*5*2,len(trials)
    table(B/'traditional_equal_pose.csv',trials)
    groups(trials,'traditional_equal_pose')
    signed=[]
    for q in read(SW/'controlled_signed.csv'):
        if q['model']!='FFT_F':continue
        for t in 'MFU':
            a,b=by.get((q['down_id'],t)),by.get((q['up_id'],t))
            if not a or not b:continue
            for sc in SC:
                signed.append(dict(scope=sc,tier=t,contrast='down-up',family=q['family'],angle_deg=q['theta_deg'],
                   height_magnitude_um=q['abs_height_um'],radius_mm=q['R_mm'],down=q['down_id'],up=q['up_id'],
                   FFT_F_delta_db=q['down_minus_up_'+sc+'_db'],**pair(a,b,sc)))
    table(B/'equal_pose_signed.csv',signed)
def installed(by,new):
    alt=load(I/'site_geometry.json');assert len(alt)==29
    center=load(G/'centerlines.json')
    controls={(r['id'],r['view'],r['level'],r['scope']):r for r in read(I/'site_contrasts.csv')}
    table0=[];real=[]
    for name,x in alt.items():
        z=x['metadata'];source=z['source_id'];p=x['stats'];u=center[source]['stats']
        gap=max(math.dist(p[k],u[k]) for k in ('start_mm','end_mm','t_in','t_out'))
        assert gap<1e-8 and z['reason']=='fit'
        delta=p['length_mm']-u['length_mm']
        lower=z['lower_um'];upper=z['upper_um']
        if lower>=50:clear='lower_at_least_50'
        elif upper<50:clear='below_50'
        else:clear='interval_spans_50'
        for t in 'MF':
            a,b=by.get((name,t)),by.get((source,t))
            for sc in SC:
                def pred(view,level):return val(controls[name,view,level,sc],'delta_db')
                row=dict(variant=name,source=source,board=z['board'],route_id=z['route_id'],geometry_check=clear,
                  legacy_clearance_pass=z['clearance_pass'],minimum_low_um=lower,minimum_high_um=upper,nearest_route=z['nearest_route'],
                  scope=sc,tier=t,contrast=z['other_family']+'-'+z['original_family'],physical_gap_max=gap,
                  length_change_mm=delta,propagation_delta_db=.005*delta,
                  h28w_local_db=pred('local','h28w'),s28w_local_db=pred('local','s28w'),
                  h28w_full_db=pred('whole','h28w'),s28w_full_db=pred('whole','s28w'),
                  source_available=bool(b),trial_available=bool(a),**pair(a,b,sc))
                if a and b:
                    measured=row['contrast_db']
                    row.update(native_total_contrast_db=measured+.005*delta,h28w_minus_native_db=row['h28w_local_db']-measured)
                table0.append(row)
    # Use only the unique, successfully generated geometry and its own metadata. Historical
    # feasibility rows can contain earlier rejected attempts under the same alternative name.
    assert sum(r['geometry_check']=='lower_at_least_50' for r in table0)==8
    table(B/'installed_site_native.csv',table0)
    raw={q['id']:q for q in new}
    for q in readq(B/'site_whole_controls.csv'):
        a,b=raw.get(q['alternative_id']),raw.get(q['original_id'])
        left,right=raw.get(q['trial_local']),raw.get(q['source_local'])
        for sc in SC:
            row=next(v for v in table0 if v['variant']==q['site'] and v['tier']==q['tier'] and v['scope']==sc)
            assert row['geometry_check']=='lower_at_least_50' and row['contrast']=='E-F'
            result=dict(**q,scope=sc,contrast='E-F',native_local_2026=bool(left and right),native_whole_2026=bool(a and b),
              model_h28w_local=row['h28w_local_db'],model_h28w_whole=row['h28w_full_db'],
              model_s28w_local=row['s28w_local_db'],model_s28w_whole=row['s28w_full_db'])
            if left and right:
                result.update(local_E_minus_F_db=loss(left,sc)-loss(right,sc),local_status_ok=comparable(left,sc) and comparable(right,sc))
            if a and b:
                delta=loss(a,sc)-loss(b,sc)
                result.update(whole_E_minus_F_db=delta,total_E_minus_F_db=delta+.005*val(q,'length_delta_mm'),
                    h28w_minus_native_whole_db=row['h28w_full_db']-delta,
                    whole_minus_local_db=sub(delta,result.get('local_E_minus_F_db')),
                    status_ok=comparable(a,sc) and comparable(b,sc),trial_evidence=evidence(a),original_evidence=evidence(b))
            real.append(result)
    table(B/'paired_site_histories.csv',real)
def peak(by):
    F=SW/'refinement_2'
    model={(q['id'],m):q for m in ('h28w','s28w') for q in read(F/(m+'.csv'))}
    rows=[]
    for goal in read(F/'native_plan.csv'):
        name=goal['id']
        for t in 'MFU':
            if not flag(goal['check_'+t]):continue
            bpm=by.get((name,t))
            for sc in SC:
                y=loss(bpm,sc)
                h=loss(model[name,'h28w'],sc);s=loss(model[name,'s28w'],sc)
                rows.append(dict(id=name,scope=sc,tier=t,location=goal['source'],angle_deg=goal['theta_deg'],height_um=goal['height_um'],
                     local_shape_ok=model[name,'h28w']['meets_local_router_conditions'],h28w_db=h,s28w_db=s,native_db=y,version=side(bpm),
                     h28w_minus_native=sub(h,y),s28w_minus_native=sub(s,y),available=bool(bpm),readout_ok=comparable(bpm,sc) if bpm else None,
                     monitor_sha=bpm['monitor_sha256'] if bpm else None,evidence=evidence(bpm)))
    assert len(rows)==(17+9+2)*2
    table(B/'peak_native.csv',rows)
def update(by,n):
    placement(by);installed(by,n);peak(by)
if __name__=='__main__':
    n=native();update(get_pairs(old(),n)[0],n)
