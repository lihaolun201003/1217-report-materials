"""Conditional input release for native width stress. The one propagation pair
tests #610 only. Numerical and process screens are separate, neither substitutes for measurements.
"""
from pathlib import Path
import sys,os,re,math,json
B=Path(__file__).resolve().parent;R=B.parent;P=R/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(P));sys.dont_write_bytecode=True
from aggregate import table,read,readq,load,save,sha,evidence,val,SC,EPS,native
W=B/'width610'
CASES={'nom':(7.,.25),'lo':(6.75,.25),'hi':(7.25,.25),'loR':(6.75,.125),'hiR':(7.25,.125)}
def release(tag,scope,priority):
    name='65_width_'+tag+'_'+scope
    entry=B/(name+'.queue.jsonl')
    if entry.exists():return False
    import bpm_plan as bp
    basis=W/('basis_'+tag)
    w,dx=CASES[tag]
    meta=load(basis/'basis_info.json')
    assert meta['core_side_um']==w and meta['dx_um']==dx and meta['gram_saved']<1e-8 and meta['n_guided']==6
    assert tag=='nom' or meta['check_below_cladding_pair']
    specs=[]
    def case(kind,t,q,ref=False):
        nominal=load(q/'case.json')
        seq=nominal['sequence'];short='v' if scope=='probe' else 'r'
        ident='w'+tag+'_'+short+'_'+kind
        a=bp.frame(ident,seq,t,ref)
        assert a['settings']['length_um']==nominal['settings']['length_um']
        if nominal['ref']==ref:
            assert bp.digest(a['design'])==nominal['design_sha256']==sha(q/'design.ind')
        assert a['design'].count('\nwidth = 7\nheight = 7\n')==1
        a['design']=a['design'].replace('\nwidth = 7\nheight = 7\n',f'\nwidth = {w:g}\nheight = {w:g}\n')
        a['settings']=dict(a['settings'],core_side_um=w)
        g=dict(nominal['details'] if not ref else {},sensitivity='square_core_side',core_side_um=w,
            basis_mesh_um=dx,basis_check=sha(basis/'basis_info.json'),width_tag=tag,scope=scope,
            nominal_case=nominal['id'],nominal_sha256=nominal['design_sha256'])
        if 'alias' in g:g.pop('alias')
        if kind in ('O0','O2'):g.update(board=kind,route_id=610)
        spec=bp.normal_case(B,'width',ident,t,seq,priority+.0001*len(specs),raw=a,
                as_ref=ref,refid=None if ref else specs[0]['id'],details=g,profile_dir=basis)
        spec['deps']=['bfit_modal_'+tag]
        specs.append(spec)
    if scope=='probe':
        q=P/'jobs/device_V450_M'
        case('A','M',q,True);case('V450','M',q)
    else:
        t=scope
        assert t in ('M','F','U')
        case('A',t,B/'jobs'/('ruler_route_'+t),True)
        for board in ('O0','O2'):
            ref='Z1778' if board=='O0' and t=='U' else board
            case(board,t,B/'jobs'/('whole_'+ref+'_610_'+t))
    bp.archive_panel(B,name,specs)
    assert not entry.exists()
    (B/(name+'.pending.jsonl')).replace(entry)
    return True
def checked(tag,items):
    key='bfit_modal_'+tag
    if key not in items:return None
    d,m=items[key];v=load(d/'basis_info.json')
    assert m['outputs']['basis_info.json']==sha(d/'basis_info.json') and v['inputs']==m['inputs']['input.json']
    assert d==W/('basis_'+tag) and (v['core_side_um'],v['dx_um'])==CASES[tag]
    for name,h in v['basis_sha256'].items():assert sha(d/name)==m['outputs'][name]==h
    assert v['n_guided']==6 and v['gram_saved']<1e-8 and (tag=='nom' or v['check_below_cladding_pair'])
    return v
def update(new,done):
    data={q['id']:q for q in new}
    published=False
    measurements=[];readouts=[];proof=[];audit=[];gates={}
    for tag,(w,dx) in CASES.items():
        v=checked(tag,done)
        if not v:continue
        d=W/('basis_'+tag)
        proof.append(dict(id='bfit_modal_'+tag,status='PARTIALLY_VALIDATED',evidence=(d/'basis_info.json').relative_to(R).as_posix(),
             reason='复算实电场奇偶投影、归一化及正交性。固定偏振的标量模基，不等同于矢量本征传播。'))
        spectrum=read(d/'spectrum.csv')
        for q in read(d/'mode_projection.csv'):
            measurements.append(dict(tag=tag,w_um=w,dx_um=dx,**q,n_guided=v['n_guided'],
                cutoff_margin=min(float(z['neff_minus_clad']) for z in spectrum[:6]),
                next_margin=max(float(z['neff_minus_clad']) for z in spectrum[6:]) if len(spectrum)>6 else None,
                gram_saved=v['gram_saved'],basis_sha256=v['basis_sha256']['basis'+str(('fund','oddX','oddY').index(q['mode']))+'.dat'],
                source=v['source'],job=v['fem_job']))
        published|=release(tag,'probe',24.151 if tag=='nom' else 24.162 if dx==.25 else 42.221)
        key='bpm_width_w'+tag+'_v_V450_M'
        t=data.get(key);orig=data.get('bpm_device_V450_M')
        if not t or not orig:continue
        control=data[t['reference']]
        assert abs(val(t,'length_mm')-val(orig,'length_mm'))<1e-9
        assert t['sequence_sha256']==orig['sequence_sha256']
        accepted=abs(val(t,'input_fund')-1)<.0005 and val(t,'max_power_excess')<=.0005
        for sc in SC:
            f=val(t,sc+'_db');delta=f-val(orig,sc+'_db')
            shape=abs(val(t,'normalized_shape_'+sc+'_db'))
            if tag=='nom' and abs(delta)>.005:accepted=False
            if shape>.005:accepted=False
            readouts.append(dict(width_tag=tag,core_side_um=w,basis_dx_um=dx,scope=sc,label='V450',
                loss_db=f,nominal_legacy_basis_db=val(orig,sc+'_db'),change_db=delta,
                input_power_fund=t['input_fund'],shift_span_db=t['monitor_shift_'+sc+'_db'],
                shape_error_db=shape,ref_drift_db=control['reference_drift_db'],readout=t['status'],evidence=evidence(t)))
        gates[tag]=accepted
    for tag in ('lo','hi'):
        if gates.get('nom') and gates.get(tag):
            for tier,pri in (('M',43.81),('F',55.21),('U',73.31)):
                if tier=='U' and tag=='hi':continue
                published|=release(tag,tier,pri+(1.03 if tag=='hi' else 0))
    if published:
        import dispatcher_costs
        dispatcher_costs.gather()
    if measurements:table(W/'basis_summary.csv',measurements)
    if proof:table(W/'basis.science.csv',proof)
    if readouts:table(W/'launch_control.csv',readouts)
    effects=[];pairs=[]
    model={(q['scenario'],q['scope']):q for q in readq(P/'O2_process_contrast.csv')}
    for tag in ['base','lo','hi']:
        w=CASES[tag][0] if tag!='base' else 7.
        for sc in SC:
            info=model.get(('width_minus' if tag=='lo' else 'width_plus',sc))
            traces={}
            for tier in ['M','F','U']:
                arm={};excess={};source={};ok=True
                for board in ['O0','O2']:
                    name=('Z1778' if tier=='U' and board=='O0' else board)
                    baseline='bpm_whole_'+name+'_610_'+tier
                    key=baseline if tag=='base' else 'bpm_width_w'+tag+'_r_'+board+'_'+tier
                    if key not in data:continue
                    row=data[key]
                    if tag!='base':
                        a=load(R/row['path']/'case.json');b=load(B/'jobs'/baseline[4:]/'case.json')
                        assert a['settings']['core_side_um']==w and a['details']['nominal_case']==baseline
                        assert a['sequence_sha256']==b['sequence_sha256']
                        assert a['details']['route_sha256']==b['details']['route_sha256']
                    excess[board]=val(row,sc+'_db')
                    arm[board]=excess[board]+val(row,'propagation_db')
                    source[board]=evidence(row)
                    origin=data.get(baseline)
                    launch=val(row,'input_fund')
                    shape=abs(val(row,'normalized_shape_'+sc+'_db'));span=val(row,'monitor_shift_'+sc+'_db')
                    checked_readout=(shape<=EPS and span<=EPS and abs(launch-1)<.0005 and val(row,'peak_window')<=1.0005 and val(row,'max_power_excess')<=.0005)
                    ok&=checked_readout
                    effects.append(dict(tag=tag,width_um=w,scope=sc,tier=tier,board=board,route_id=610,task=key,
                      excess_db=excess[board],with_alpha_db=arm[board],propagation_db=row['propagation_db'],
                      change_vs_same_grid_7um_db=excess[board]-val(origin,sc+'_db') if origin else None,
                      control_id=baseline,ref_id=row['reference'],ref_fund_power=row['ref_fund'],
                      observed=checked_readout,shape_error_db=shape,span_db=span,evidence=evidence(row)))
                if len(arm)<2:continue
                delta=arm['O2']-arm['O0']
                local=val(info,'O2_minus_O0_at610_db' if tag!='base' else 'baseline_max_contrast_db')
                if tag=='base' and info and any(info[b+'_worst_route_nominal']!='610' for b in ['O0','O2']):local=None
                traces[tier]=delta
                pairs.append(dict(tag=tag,width_um=w,scope=sc,tier=tier,route_id=610,continuous_O2_minus_O0_db=delta,
                  native_excess_contrast_db=excess['O2']-excess['O0'],propagation_contrast_db=delta-excess['O2']+excess['O0'],
                  local_O2_minus_O0_db=local,continuous_minus_local_db=delta-local if local is not None else None,
                  sign_agrees_with_local=bool(delta*local>0) if local is not None else None,
                  same_width_prior_mesh=tier=='F' and 'M' or tier=='U' and 'F' or None,
                  readout_acceptable=ok,O0_evidence=source['O0'],O2_evidence=source['O2'],board_extreme_test=False))
            for q in pairs:
                if q['tag']!=tag or q['scope']!=sc:continue
                p=q['same_width_prior_mesh']
                q['difference_vs_prior_mesh_db']=traces[q['tier']]-traces[p] if p in traces else None
    if effects:table(W/'native_610.csv',effects)
    if pairs:table(W/'contrast_610.csv',pairs)
    save(W/'status.json',dict(modal_calibrations=len(measurements)//3,probe_acceptance=gates,
        inspected_physical_runs=len(effects)//2,paired_differences=len(pairs),notes='One route, scalar fixed-polarization channel, matched-width reference. No claim on the actual peak over 1024 routes.'))
if __name__=='__main__':
    from reduce import done
    update(native(),done())
