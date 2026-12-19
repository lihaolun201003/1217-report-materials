"""Matched physical controls across source propagation, receiving basis, windows and grid."""
from board_base import *
from scipy.ndimage import maximum_filter1d,minimum_filter1d
from numpy.linalg import norm
import numpy as np
P5=NEW/'05_REAL_3D_PROXIMITY/exposure_pairs.csv'
SEQUENCE=('C','M','F','W','U','Mcompact')
ASSOCIATED={530:666,312:324}
def ready(d):
    file=d/'task.json'
    return file.exists() and jread(file)['state']=='COMPLETED'
def submit(tag,requests='ready'):
    if requests=='ready':
        requests=[(s,t)for s in ASSOCIATED for t in SEQUENCE if ready(JOB/f'projection{s}_{t}') and ready(JOB/f'mix{s}_{t}_summary')]
    assert requests and len(requests)==len(set(requests))
    ids=[f'board_{branch}' for s,t in requests for branch in (f'mix{s}_{t}_summary',f'projection{s}_{t}')]
    params=[f'{s}_{t}'for s,t in requests]
    return feed(tag,[(tag,'mixed_synthesis.py',params,['observations.csv','substrates.csv','mesh_controls.csv','projection_controls.csv',
          'local_checks.csv','sources.csv','checks.json','catalog_items.json'],dict(priority=8.92,lane='post',ram=240,deps=ids))])
def base(s,t):
    return dict(board='Z1778',source=s,receiver=ASSOCIATED[s],tier=t)
def pwr(a):return np.sum(abs(a)**2,axis=-1)
def bounded_margin(sig,bg):
    with np.errstate(divide='ignore',invalid='ignore'):return np.where((bg>0)&(sig>0),10.*np.log10(sig/bg),np.nan)
def wrap(x): return (x+180.)%360.-180.
def passes(d):return d=='True' or d is True
def observe(s,t,old,files,projs,locals_,atlas,items):
    prefix=f'mix{s}_{t}_'
    lead,join,summary,quality=paths=[JOB/k for k in [prefix+'src',prefix+'join',prefix+'summary',f'projection{s}_{t}']]
    assert all(ready(d)for d in paths)
    files.extend([d/'task.json'for d in paths])
    files.extend([lead/'meta.json',lead/'design.ind',lead/'out.fld',lead/'out.mon',join/'evidence.csv',summary/'summary.csv',
        summary/'probes.csv',summary/'traces.npz',summary/'seams.csv',quality/'powers.csv',quality/'projections.csv',quality/'checks.json'])
    meta=jread(lead/'meta.json');a,=cread(summary/'summary.csv');q,=cread(join/'evidence.csv')
    assert int(a['source'])==s and int(a['receiver'])==ASSOCIATED[s]
    prior=old.get((s,meta['old_tier']))
    assert prior is not None or t=='U'
    p=jread(quality/'checks.json');seam=cread(summary/'seams.csv');pow_rows=cread(quality/'powers.csv')
    assert {r['matched_input_sha']for r in seam}=={a['incident_hash']}=={q['sha_fld']}=={sha(lead/'out.fld')}
    index=max(max(abs(float(r['source_index'])-1.5065),abs(float(r['receiver_index'])-(1.5065 if r['role']=='live'else 1.5)))for r in seam)
    energy=max(abs(float(i[k]))for i in pow_rows for k in ('end_to_end_window_error_db','prefix_restored_minus_monitor_db','branch_restored_minus_monitor_db'))
    phase_max=max(float(r['norm_complex_seam'])for r in seam)
    readings=cread(quality/'projections.csv')
    validproj=[float(r['difference_db'])for r in readings if r['projector']=='n15_monitor_shape' and r['difference_db']!='']
    assert validproj and abs(max(map(abs,validproj))-p['largest_readout_delta_db'])<1.e-8
    projs.extend(readings)
    with np.load(summary/'traces.npz',allow_pickle=False)as z: val={k:z[k]for k in z.files}
    co=val['live_receiver_phasor'];bg=val['blank_receiver_phasor']
    stations=val['z_um'];dz=float(a['dz_um']);stop=stations[-1]
    assert abs(stop-float(a['length_um']))<1.e-8 and np.max(abs(np.diff(stations)-dz))<1.e-7
    assert np.max(abs(abs(co)**2-val['live_received']))<1.e-12
    active=pwr(co);blank=pwr(bg)
    assert max(abs(db(active[-1])-float(a['active_endpoint_db'])),abs(db(blank[-1])-float(a['blank_endpoint_db'])))<1.e-8
    lead0=val['full_prefix_monitor'];c=lead0[-1]
    x0=np.sqrt(c[[1,3,4]])*np.exp(1j*np.deg2rad(c[5:8]))
    assert abs(pwr(x0)-float(a['source_prefix_guided']))<1.e-7
    heading=meta['real_geometry']['heading_difference_deg']
    size=round(25./dz)*2+1
    offpeak=maximum_filter1d(blank,size=size,mode='nearest')
    span=maximum_filter1d(active,size=size,mode='nearest')-minimum_filter1d(active,size=size,mode='nearest')
    floor=np.maximum(span,offpeak);margin=bounded_margin(active,floor)
    assert abs(margin[-1]-float(a['local_margin_db']))<1.e-6
    global_margin=db(active[-1]/max(blank))
    assert abs(global_margin-float(a['whole_blank_margin_db']))<1.e-6
    ok=(margin>=10.)&np.isfinite(margin)
    starts=np.flatnonzero(np.diff(np.r_[0,ok,0].astype(int))==1)
    stops=np.flatnonzero(np.diff(np.r_[0,ok,0].astype(int))==-1)-1
    assert len(starts)==len(stops)
    max_interval=max([stations[b]-stations[a]for a,b in zip(starts,stops)]or[0.])
    for i in np.unique([0,len(stations)-1,int(np.argmax(active)),int(np.argmax(blank)),int(np.nanargmax(margin)),*starts,*stops]):
        locals_.append(dict(**base(s,t),z_um=stations[i],active_db=db(active[i]),blank_db=db(blank[i]),floor_db=db(floor[i]),
           local_margin_db=margin[i] if np.isfinite(margin[i])else None,local_pass=bool(ok[i]),absolute_valid=False))
    for k,v in [('z_um',stations),('active',co),('blank',bg),('floor',floor),('margin_db',margin),('pre_amplitudes',x0)]:
        atlas[f'n{s}_{t}_{k}']=v
    raw_ok=passes(a['seam_pass'])and energy<=.005 and index<2.e-5 and p['largest_readout_delta_db']<=1.
    background=bool(ok[-1]and global_margin>=10.)
    prior_db=float(prior['active_db'])if prior else None
    initial=float(q['oddY'])/float(q['guided_launch'])
    scalar_scale_db=db(initial)
    y_equiv=prior_db+scalar_scale_db if prior_db is not None else None
    h=dict(**base(s,t),geometry_key=meta['source_record_sha'],entry_field_hash=a['incident_hash'],length_um=stop,
        input_mm=a['s0_mm'],theta_deg=heading,x_um=a['x_um'],dz_um=dz,pad_um=a['pad_um'],window=a['window_type'],
        incident_guided=float(q['guided']),incident_odd_fraction=float(q['odd_fraction']),X_power=float(q['oddX']),Y_power=float(q['oddY']),
        X_deg=wrap(float(q['x_relative_phase_deg'])),Y_deg=wrap(float(q['y_relative_phase_deg'])),
        prefix_total_power=float(q['window']),active_db=db(active[-1]),blank_db=db(blank[-1]),floor_db=db(floor[-1]),local_margin_db=margin[-1],
        worst_blank_db=db(blank.max()),worst_blank_z_um=stations[np.argmax(blank)],whole_margin_db=global_margin,highest_margin_db=np.nanmax(margin),
        local_pass_count=int(ok.sum()),station_count=len(ok),longest_local_pass_um=max_interval,conditional_local_and_global=background,
        weighted_Y_screen_db=y_equiv,raw_minus_weighted_Y_db=db(active[-1])-y_equiv if prior else None,
        reference_Y_tier=prior['tier']if prior else None,reference_Y_db=prior_db,
        reference_Y_local_margin_db=prior['margin_db']if prior else None,reference_Y_whole_margin_db=prior['all_path_margin_db']if prior else None,
        raw_inputs_and_projection_ok=raw_ok,maximum_index_error=index,maximum_seam_complex_error=phase_max,maximum_seam_db=a['seam_max_db'],
        maximum_power_closure_db=energy,independent_projection_worst_db=p['largest_readout_delta_db'],
        conditional_status='PARTIALLY_VALIDATED'if raw_ok and background else 'UNRESOLVED',
        physical_status='UNRESOLVED',nominal_port_db=None,absolute_valid=False)
    return h
def contrast(s,rows,atlas):
    pairs=[('C','M','dx_and_pad'),('M','F','dz'),('M','U','dx'),('M','W','padding'),('M','Mcompact','prefix_window')]
    output=[]
    for x,y,meaning in pairs:
        if not all((s,t) in rows for t in [x,y]):continue
        a=rows[s,x];b=rows[s,y];assert abs(float(a['input_mm'])-float(b['input_mm']))<1.e-10
        delta=b['active_db']-a['active_db'];ext=b['blank_db']-a['blank_db']
        lhs=atlas[f'n{s}_{x}_pre_amplitudes'];rhs=atlas[f'n{s}_{y}_pre_amplitudes']
        inner=np.vdot(lhs,rhs)
        gate=bool(a['conditional_local_and_global'] and b['conditional_local_and_global'])
        valid=bool(a['raw_inputs_and_projection_ok']and b['raw_inputs_and_projection_ok'])
        step_ok=abs(delta)<=1.
        prefix_ok=abs(db(b['incident_guided']/a['incident_guided']))<=.005
        out=dict(board='Z1778',source=s,receiver=ASSOCIATED[s],baseline=x,contrast=y,factor=meaning,
           active_change_db=delta,blank_change_db=ext,odd_fraction_change=b['incident_odd_fraction']-a['incident_odd_fraction'],
           phase_change_X_deg=wrap(b['X_deg']-a['X_deg']),phase_change_Y_deg=wrap(b['Y_deg']-a['Y_deg']),
           relative_launch_change=norm(rhs*np.exp(-1j*np.angle(inner))-lhs)/norm(lhs),
           guided_change_db=db(b['incident_guided']/a['incident_guided']),Y_input_change_db=db(b['Y_power']/a['Y_power']),
           Y_reference_change_db=b['reference_Y_db']-a['reference_Y_db'] if a['reference_Y_db'] and b['reference_Y_db']else None,
           active_1db_screen=step_ok,prefix_005db_screen=prefix_ok,both_background=gate,both_independent_checks=valid,
           refinement_status='PARTIALLY_VALIDATED'if step_ok and prefix_ok and valid else 'UNCONVERGED',
           absolute_status='UNRESOLVED',physical_value_db=None,absolute_valid=False)
        for role in ('active','blank'):
            l=atlas[f'n{s}_{x}_{role}'][-1];r=atlas[f'n{s}_{y}_{role}'][-1];v=np.vdot(l,r)
            out[role+'_normalized_inner']=abs(v)/norm(l)/norm(r)
            out[role+'_aligned_relative_norm']=norm(r*np.exp(-1j*np.angle(v))-l)/norm(l)
            out[role+'_raw_phase_change_deg']=np.angle(v,deg=True)
        output.append(out)
    return output
def main():
    files=[Path(__file__),HERE/'board_base.py',HERE/'native_projection.py',P5]
    old={(int(r['source']),r['tier']):r for r in cread(P5)}
    projs=[];locals_=[];rows={};atlas={};items=[]
    for v in sys.argv[1:]:
        s,t=v.split('_');s=int(s);files.append(HERE/f'mixed{s}.py')
        rows[s,t]=observe(s,t,old,files,projs,locals_,atlas,items)
    comp=sum((contrast(s,rows,atlas)for s in ASSOCIATED),[])
    assert comp
    substrates=[]
    for key,r in sorted(old.items()):
        if int(r['source'])not in {s for s,t in rows}:continue
        substrates.append(dict(**r,background_both=min(float(r['margin_db']),float(r['all_path_margin_db']))>=10.,
             input_class='legacy extended isolated Y, conditional section',absolute_valid=False))
    tables=[('observations',list(rows.values())),('mesh_controls',comp),('substrates',substrates),('projection_controls',projs),('local_checks',locals_)]
    for name,data in tables:
        cwrite(name+'.csv',data)
        items.append(dict(section='real_structure',kind='paired_mixed_'+name,name=name+'.csv',board='Z1778',units='dB, power, um, deg',
          scope='actual isolated native prefix and local paired receiver window. 312→324 and/or 530→666 as available',
          tier='native_local_with_background',status='UNRESOLVED',notes='Raw powers without blank subtraction. Weighted legacy Y is a conditional diagnostic.'))
    np.savez_compressed('profiles.npz',**atlas)
    items.append(dict(section='mode_conversion',kind='paired_mixed_profiles',name='profiles.npz',board='Z1778',
        units='complex amplitudes, dB, um',scope='paired native traces and phase-resolved isolated history',
        tier='native_local_with_background',status='UNRESOLVED',notes='Active and blank share the exact same field. Endpoints omitted.'))
    jwrite('catalog_items.json',items);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(cases=len(rows),refinement_contrasts=len(comp),input_pairs_same_hash=True,
         passes_raw=sum(int(r['raw_inputs_and_projection_ok']) for r in rows.values()),passes_strict_background=sum(int(r['conditional_local_and_global'])for r in rows.values()),
         passes_step_and_background=sum(int(r['both_background']and r['refinement_status']=='PARTIALLY_VALIDATED')for r in comp),
         noise='within ±25 um, peak blank or active peak-to-peak, plus full blank maximum compared to terminal signal',
         pure_Y='conditional response scaled by observed monitor Y at the source cutoff. Ignores phase, cross terms and basis differences. No attribution of the total.',
         projection='same tilt sign and n=1.5 to match native monitor. Same file power restored using actual launch grid.',
         endpoint=False,physical_status='UNRESOLVED'))
if __name__=='__main__':main()
