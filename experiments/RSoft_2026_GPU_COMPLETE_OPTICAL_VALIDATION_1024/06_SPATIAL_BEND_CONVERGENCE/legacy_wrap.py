"""Recompute terminal straight loss, global envelope phase and kinetic wrap in archived scalar runs."""
from aggregate import *
import statistics
D=B/'cuda_step/archive';F=V/'03_real_geometry_simulations/scalar_pairs.csv'
def wrap(x):return (x+180)%360-180
def key(q):return q['id'],q['tier']
def run():
    D.mkdir(parents=True,exist_ok=True)
    a=read(F);data=[];lookup={};profiles=defaultdict(list)
    assert len(a)==1026
    for q in a:
        d=S/q['path']
        assert sha(d/'result.json')==q['result_sha256']
        descriptor=load(d/'input.json');r=load(d/'result.json');job=r['job'];u=r['reference'];v=r['sample']
        assert all(descriptor[k]==val for k,val in job.items())
        assert descriptor['key']==r['key']==q['job_sha256']
        assert key(job)==key(q)
        c=job['options'];x=c['dx'];s=c['ds'];k0=2*math.pi/c['wave']
        b=k0*c['no'];bf=k0*(u['neff'][0]-c['no'])
        maximum=4./(b*x*x);critical=2*math.pi/(maximum+bf)
        assert all(abs(c[ck]-float(q[tag]))<1.e-11 for ck,tag in [('dx','dx_um'),('ds','dz_um'),('half','pad_um'),('lead','lead_um'),('core','width_um')])
        length=sum(t[0] for t in job['sequence'])+2*c['lead']
        assert max(abs(length-h['length_um']) for h in (u,v))<1.e-6
        assert abs(length-2*c['lead']-float(q['length_um']))<1.e-6
        amp=complex(u['amps'][0],u['amps'][3])
        assert abs(abs(amp)**2-u['fund'])<1.e-10
        entry=dict(id=q['id'],tier=q['tier'],step_um=s,pitch_um=x,half_um=c['half'],cap_um=c['cap'],lead_um=c['lead'],
             law=c['law'],length_um=length,steps=u['steps'],first_wrap_um=critical,
             max_kinetic_phase=maximum*s,wrapped=bool(s>=critical),nominal_beta_rad_um=bf,
             phase_error_wrapped_deg=wrap(math.degrees(math.atan2(amp.imag,amp.real)-bf*length)),
             input_sha=sha(d/'input.json'),key=q['job_sha256'],result_sha=q['result_sha256'],source=q['path'])
        for sc in ('fund','guided','window'):
            straight=-10*math.log10(u[sc]);raw=-10*math.log10(v[sc])
            assert abs(u[sc]-float(q['ref_'+sc]))<1.e-10
            assert abs(raw-straight-float(q[sc+'_db']))<1.e-9
            entry.update({sc+'_straight_db':straight,sc+'_effective_db_cm':straight*10000./length,
                         sc+'_sample_raw_db':raw,sc+'_matched_db':raw-straight})
        data.append(entry);profiles[q['tier']].append(entry)
        assert key(q) not in lookup;lookup[key(q)]=entry
    table(D/'readings.csv',data)
    grouped=[];contrast=[]
    for grid,rows in sorted(profiles.items()):
        v=rows[0]
        assert all(all(t[k]==v[k] for k in ['step_um','pitch_um','half_um','cap_um','law','wrapped']) for t in rows)
        losses=[a['fund_effective_db_cm'] for a in rows]
        grouped.append(dict(tier=grid,n=len(rows),pitch_um=v['pitch_um'],step_um=v['step_um'],half_um=v['half_um'],
                  cap_um=v['cap_um'],law=v['law'],lead_um=v['lead_um'],max_phase_rad=v['max_kinetic_phase'],
                  critical_um=v['first_wrap_um'],wrapped=v['wrapped'],median_loss_db_cm=statistics.median(losses),
                  min_db_cm=min(losses),max_db_cm=max(losses),max_loss_db=max(t['fund_straight_db'] for t in rows),
                  median_abs_phase_deg=statistics.median(abs(v['phase_error_wrapped_deg']) for v in rows)))
    table(D/'groups.csv',grouped)
    for item in profiles['U']:
        i=item['id']
        for a,b in [('dx','M'),('ds','M'),('dx','F'),('U','F'),('M','F')]:
            p=lookup[i,a];q=lookup[i,b]
            assert abs(p['length_um']-q['length_um'])<1.e-6
            for sc in ('fund','guided','window'):
                gap=lambda k:p[sc+'_'+k]-q[sc+'_'+k]
                raw=gap('sample_raw_db');ref=gap('straight_db');norm=gap('matched_db')
                assert abs(raw-ref-norm)<1.e-10
                contrast.append(dict(id=i,left=a,right=b,scope=sc,same_pitch=p['pitch_um']==q['pitch_um'],
                      same_step=p['step_um']==q['step_um'],same_half=p['half_um']==q['half_um'],
                      sample_gap_db=raw,reference_gap_db=ref,excess_gap_db=norm,reference_shift_reverses_sign=(raw*norm<0),
                      reference_shift_changes_threshold=(abs(raw)<=EPS)!=(abs(norm)<=EPS),
                      first_wrap_changed=p['wrapped']!=q['wrapped']))
    table(D/'differences.csv',contrast)
    compare=[]
    for state in (False,True):
        v=[q for q in data if q['wrapped']==state]
        compare.append(dict(wrapped=state,observations=len(v),tiers=sorted(set(q['tier'] for q in v)),
               min_db_cm=min(q['fund_effective_db_cm'] for q in v),max_db_cm=max(q['fund_effective_db_cm'] for q in v),
               geometries=len(set(q['id'] for q in v)),
               max_straight_db=max(q['fund_straight_db'] for q in v)))
    save(D/'proof.json',dict(program=sha(Path(__file__)),source=sha(F),formula=sha(V/'scripts/field.py'),
           checked_outputs=len(data),conditions=compare,matched_checks=len(contrast),
           separation_factor=compare[1]['min_db_cm']/compare[0]['max_db_cm'],
           limits=['This is an endpoint normalization in dB per centimeter, not a longitudinal least-squares slope. The reference length includes both numerical leads.',
           'Archive rows sharing one configuration are not independent replicas of the threshold test. Pitch, step, width and absorber differ in this historical archive.',
           'A kinetic wrap is a necessary spectral opportunity for the first extra resonance. The strength also depends on the discrete mode, core sampling and allowed frequencies.']))
if __name__=='__main__':run()
