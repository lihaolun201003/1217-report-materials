"""Join verified isolated-guide vector transports and resolve mesh/box/order controls.

Phase comparisons concern the retained same-axis component. A scalar phase
perturbation and a vector mode redistribution are distinct operations.
"""
from aggregate import *
from vector_beat_v3 import CONTROL
def wrap(x):return (x+180.)%360.-180.
def verified(items):
    profiles=[('bfit_vector_beat_v2',k) for k in ('ref','ref_7m','ref_7w')]
    profiles.extend(('bfit_vector_'+tag,tag) for tag,_,_,_ in CONTROL)
    rows=[];science=[];meta=[]
    for job,tag in profiles:
        if job not in items:continue
        d,task=items[job]
        for name in ('transport.csv','projection.csv','fields.csv','provenance.json','transport.npz'):
            assert sha(d/name)==task['outputs'][name]
        ev=load(d/'provenance.json')['inputs'][tag]
        base=R/ev['task'];m=load(base/'meta.json')
        assert sha(base/'task.json')==ev['task_sha'] and sha(base/'design.ind')==ev['design']
        diag=[v for v in read(d/'fields.csv') if v['profile']==tag]
        assert len(diag)==2 and max(val(v,'whitened_defect') for v in diag)<1e-10
        proj=[v for v in read(d/'projection.csv') if v['profile']==tag and v['family']=='odd']
        pts=[v for v in read(d/'transport.csv') if v['profile']==tag]
        assert len(pts)==16 and len(proj)==16
        source=(d/'transport.csv').relative_to(R).as_posix()
        summary=dict(profile=tag,h_um=m['h'],pad_um=m['pad'],order=m['order'],source_job=job,
           phase_task=pts[0]['source_task'],max_gram_error=max(val(z,'gram_defect') for z in diag),
           max_gram_condition=max(val(z,'gram_condition') for z in diag),
           whitened_defect=max(val(z,'whitened_defect') for z in diag),
           orientation_min_singular=min(val(z,'orientation_singular_min') for z in diag),
           max_Sz_error=max(val(z,'sz_relative_l2') for z in diag),
           max_raw_deviation=max(val(z,'raw_minus_unitary_norm') for z in pts),
           max_unitarity_error=max(val(z,'closure_error') for z in pts),
           evidence=source,sha=sha(d/'transport.csv'),neff_sha=ev['data_sha']['out.nef'],design_sha=ev['design'])
        meta.append(summary)
        for v in pts:
            assert v['neff_sha']==summary['neff_sha']
            a=sorted([z for z in proj if z['axis']==v['axis']],key=lambda q:-float(q['fraction']))
            p=[val(z,'fraction') for z in a]
            assert abs(sum(p)-1)<1.e-10
            # Diagnostic only. Compare the full 4×4 flux calculation against the
            # independently identifiable leading doublet's closed-form transfer.
            gap=abs(val(a[0],'neff')-val(a[1],'neff'))
            predicted=4*p[0]*p[1]*math.sin(math.pi*val(v,'L_um')*gap/1.31)**2
            full=val(v,'power_to_other_axis_and_polarization')
            out=dict(**v,h_um=m['h'],pad_um=m['pad'],order=m['order'],profile_source=source,
               branch_a=a[0]['fem_index'],branch_b=a[1]['fem_index'],higher_fraction=p[0],
               lower_fraction=p[1],other_branches=sum(p[2:]),leading_split=gap,
               predicted_doublet=predicted,remainder_vs_doublet=full-predicted,method='six_mode_flux_subspace',
               absolute_loss_validated=False)
            rows.append(out)
        for k in ([pts[0]['source_task'],job] if job!='bfit_vector_beat_v2' else [job] if tag=='ref_7w' else []):
            science.append(dict(id=k,status='PARTIALLY_VALIDATED',evidence=source,
                 reason='孤立直段六模通量闭合及横向配准通过。无弯曲、辐射模或器件接收器。'))
    return rows,meta,science
def compare(rows):
    scales={q['source_rid']:abs(val(q,'first_change_signed_deg')) for q in read(P/'phase_accuracy.csv')
           if q['scope']=='fund' and q['trial']=='raw'}
    treatments=[('ref_7w','ref_7m','window'),('w35','ref_7w','window'),('w42','w35','window'),
        ('r35','w35','mesh'),('u35','r35','mesh'),('ref2','ref','order')]
    by={(v['profile'],v['source_rid'],v['axis']):v for v in rows}
    steps=[]
    for t,r,axis in treatments:
        for src,u,pol in sorted(by):
            if src!=t or (r,u,pol) not in by:continue
            a=by[t,u,pol];b=by[r,u,pol]
            assert val(a,'L_um')==val(b,'L_um')
            for g,k in [('window','pad_um'),('mesh','h_um'),('order','order')]:
                assert (val(a,k)!=val(b,k))==(g==axis)
            diff=wrap(val(a,'relative_phase_deg')-val(b,'relative_phase_deg'))
            conversion=val(a,'power_to_other_axis_and_polarization')-val(b,'power_to_other_axis_and_polarization')
            margin=sum(val(p,'rounded_neff_phase_allowance_deg') for p in (a,b))
            rad=sum(val(p,'rounded_neff_retention_allowance') for p in (a,b))
            thresh=scales.get(u) if pol.endswith('oddY') else None
            steps.append(dict(source_rid=u,axis=pol,factor=axis,treatment=t,reference=r,
                 phase_change_deg=diff,rounding_allowance_deg=margin,phase_resolved_vs_digit_limit=abs(diff)>margin,
                 conversion_change=conversion,retention_allowance=rad,conversion_resolved_vs_digit_limit=abs(conversion)>rad,
                 scalar_005_sensitivity_deg=thresh,phase_change_exceeds_scalar_scale=abs(diff)>thresh+margin if thresh else None,
                 raw_neff_sha_a=a['neff_sha'],raw_neff_sha_b=b['neff_sha']))
    return steps
def scalar_comparison(rows):
    phases=read(P/'phase_accumulation.csv')
    current=[q for q in phases if q['id'] in (H421,H209) and q['tier'] in ('M','F','U','X','Z')]
    out=[]
    for a in rows:
        if a['source_rid'] not in ('421','209') or not a['axis'].endswith('oddY'):continue
        for b in current:
            if b['id']!=(H421 if a['source_rid']=='421' else H209):continue
            assert abs(val(a,'L_um')-val(b,'straight_length_um'))<1.e-6
            one=val(b,'accumulated_mod_360_deg')
            diff=wrap(val(a,'relative_phase_deg')-one)
            out.append(dict(profile=a['profile'],source_rid=a['source_rid'],axis=a['axis'],scalar_source=b['source'],
               tier=b['tier'],scalar_advance_deg=one,vector_same_channel_advance_deg=a['relative_phase_deg'],
               vector_minus_scalar_deg=diff,vector_same_channel_fraction=a['retained_fraction'],
               scalar_mon_sha=b['sha256'],fem_neff_sha=a['neff_sha'],scope='vector same-axis phase comparison only'))
    return out
def update(items):
    rows,meta,science=verified(items)
    if not rows:return
    table(P/'vector_transport.csv',rows);table(P/'vector_precision.csv',meta)
    table(P/'vector_controls.csv',compare(rows));table(P/'vector_scalar_phase.csv',scalar_comparison(rows))
    table(P/'vector_transport.science.csv',science)
if __name__=='__main__':
    from reduce import done
    update(done())
