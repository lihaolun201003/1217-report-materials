"""Independent terminal reprojection and end-to-end comparisons for channel 699.
All input rows must have a valid immutable native-independent receipt.
"""
from p8_common import *
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np,cmath
from p8_fft_tables import verify
OBS=('fund','guided','window')
ARMS=('blank','joint','straight')
MODES=('fund','odd_x','odd_y')
def val(row,prefix,metric):return float(row[prefix+'_'+metric])
def coeff(row,arm):return [complex(a,b)for a,b in zip(json.loads(row[arm+'_coeff_real']),json.loads(row[arm+'_coeff_imag']))]
def phase(a,b):
    # Mask phases when either projection is negligible. This threshold is
    # only for displaying complex phase, not a measured crosstalk floor.
    if min(abs(a)**2,abs(b)**2)<1.e-10:return None
    return math.degrees(cmath.phase(a*b.conjugate()))
def trace_analysis(rec,r):
    k=r['id'];data=verify(rec,k,'history.csv.gz');terminal=verify(rec,k,'end_fields.npz')
    station=verify(rec,k,'events.csv')
    history=jread(verify(rec,k,'analysis.json'))
    key=uid([sha(__file__),rec.done[k]['outputs']])
    cache=ROOT/'route_diagnostics'/(k+'.json')
    if cache.exists()and '--verify'not in sys.argv:
        saved=jread(cache)
        if saved['identity']==key:return saved
    events={e['event']:e for e in rows(station)}
    by=defaultdict(dict);previous={};xprev=-1e10;max_error=0.;max_rise=0.;diag=[];n=0
    lead=history['config']['lead'];length=float(r['length_um'])
    assert abs(history['length_um']-length)<1.e-8
    prearm=None
    meta=dict(job=k,board=r['board'],tier=r['tier'])
    for row in rows(data):
        n+=1;pos=float(row['station_um'])
        assert pos+1.e-8>=xprev
        xprev=pos
        if n==1:assert abs(pos+lead)<1.e-8 and row['kind']=='launch'
        for arm in ARMS:
            z=coeff(row,arm);p=[val(row,arm,x)for x in MODES]
            guided=val(row,arm,'guided');window=val(row,arm,'window')
            assert min(p)>=0 and min(guided,window)>0
            max_error=max(max_error,max(abs(pi-abs(zi)**2)for pi,zi in zip(p,z)),abs(guided-sum(p)),
                abs(1.-window-val(row,arm,'absorbed')),abs(window-guided-val(row,arm,'nonbasis')),guided-window)
            max_rise=max(max_rise,window-previous.get(arm,1.));previous[arm]=window
            if row['kind']in ('before','after'):
                e=events[row['event']];part=row['kind']
                assert abs(pos-float(e['entrance_um'if part=='before'else'exit_um']))<1e-8
                by[row['event']][part]=row
                diag.append(dict(**meta,event=row['event'],neighbor=e['neighbor'],angle_deg=e['angle_deg'],
                    segment=row['segment'],plane=part,station_um=pos,path=arm,
                    fund_power=p[0],odd_x_power=p[1],odd_y_power=p[2],guided_power=guided,window_power=window,
                    residual_window_power=window-guided,odd_x_relative_phase_deg=phase(z[1],z[0]),
                    odd_y_relative_phase_deg=phase(z[2],z[0]),phase_visibility_floor=1.e-10))
        last=row
    assert len(by)==int(r['event_count']) and abs(pos-lead-length)<1.e-7
    assert max_error<1.e-10 and max_rise<2.e-8,(k,max_error,max_rise)
    terminal_error=0.;balance_error=0.;sums=[]
    with np.load(terminal)as t:
        axis=t['axis_um'];basis=t['basis'];b=basis.reshape(3,-1)
        assert np.max(abs(b@b.conj().T-np.eye(3)))<1.e-10
        assert abs(axis[1]-axis[0]-float(r['nominal_dx_um']))<1.e-10
        for arm in ARMS:
            field=t[arm]
            power=float(np.sum(abs(field)**2))
            z=[np.vdot(mode,field)for mode in basis]
            terminal_error=max(terminal_error,abs(power-val(last,arm,'window')),
                   max(abs(x-y)for x,y in zip(z,coeff(last,arm))))
    assert terminal_error<1.e-10
    for scope in OBS:
        local=0.;change=0.;peak_drift=0.;peak_event=None
        for event,planes in by.items():
            assert set(planes)=={'before','after'}
            before,after=planes['before'],planes['after']
            def read(v):return -10*math.log10(val(v,'joint',scope)/val(v,'blank',scope))
            delta=read(after)-read(before)
            v=events[event];iso=-10*math.log10(json.loads(v['local_cross'])[scope]/json.loads(v['local_blank'])[scope])
            assert abs(delta-float(v[scope+'_observed_change_db']))<1.e-9 and abs(iso-float(v[scope+'_local_db']))<1.e-9
            if abs(delta-iso)>abs(peak_drift):peak_drift=delta-iso;peak_event=event
            local+=iso;change+=delta
        blank=-10*math.log10(val(last,'blank',scope)/val(last,'straight',scope))
        joint=-10*math.log10(val(last,'joint',scope)/val(last,'straight',scope))
        excess=joint-blank
        residual=excess-local
        inside=change-local;outside=excess-change
        err=max(abs(excess-float(r[scope+'_joint_vs_blank_db'])),abs(local-float(r[scope+'_isolated_sum_db'])),
                   abs(residual-float(r[scope+'_joint_minus_sum_db'])),abs(inside-float(r[scope+'_local_context_db'])),
                   abs(outside-float(r[scope+'_outside_events_db'])),abs(residual-outside-inside))
        assert err<1.e-9
        balance_error=max(balance_error,err)
        sums.append(dict(**meta,scope=scope,events=len(events),geometry_blank_db=blank,routed_joint_db=joint,relative_joint_db=excess,
              isolated_sum_db=local,joint_minus_sum_db=residual,context_inside_events_db=inside,changes_outside_events_db=outside,
              largest_event_context_shift_db=peak_drift,event_with_largest_shift=peak_event,endpoint_abs_variation_db=float(r[scope+'_exit_lead_variation_db']),
              sum_error_exceeds_005_db=abs(residual)>.005,identity_error_db=err))
    quality=dict(**meta,stations=n,events=len(events),projected_terminal_error=terminal_error,max_window_increase=max_rise,
                 max_per_station_balance_error=max_error,max_loss_identity_error_db=balance_error,
                 input_sha256=r['input_identity'],terminal_sha256=rec.done[k]['outputs']['end_fields.npz'],
                 readback=terminal.relative_to(ROOT.parent).as_posix())
    saved=dict(identity=key,quality=quality,event_diagnostics=diag,decomposition=sums)
    save(cache,saved)
    return saved
def compare(all_rows):
    levels=defaultdict(dict);gates=[]
    for x in all_rows:levels[x['board'],x['scope']][x['tier']]=x
    for (board,scope),by in sorted(levels.items()):
        m=by.get('M')
        if not m:continue
        required=('C','M','F28','D','MW')
        for key in ('geometry_blank_db','routed_joint_db','relative_joint_db','isolated_sum_db','joint_minus_sum_db','context_inside_events_db','changes_outside_events_db'):
            numbers={k:s[key] for k,s in by.items()}
            gaps={k:numbers[k]-numbers['M'] for k in numbers if k!='M'}
            important=[abs(gaps[k]) for k in ('F28','D','MW') if k in gaps]
            worst=max(important,default=None)
            pending=[k for k in required if k not in numbers]
            fine=not any(k in pending for k in ('F28','D','MW'))
            lead=max(x['endpoint_abs_variation_db']for x in by.values())
            fails=lead>.005 or any(x>.005 for x in important)
            passes=fine and not fails
            allpass=passes and 'C'in gaps and abs(gaps['C'])<=.005
            status='UNCONVERGED'if fails or 'C'in gaps and abs(gaps['C'])>.005 else 'PARTIALLY_VALIDATED'if allpass else'UNRESOLVED'
            vals=list(numbers.values())
            sign=bool(min(vals)>0 or max(vals)<0)
            gates.append(dict(board=board,scope=scope,observable=key,available=sorted(numbers),pending=pending,
                 **{k+'_value_db':numbers.get(k)for k in required},coarse_to_mid_db=-gaps['C']if 'C'in gaps else None,
                 mid_to_fine_combined_db=gaps.get('F28'),half_step_minus_mid_db=gaps.get('D'),wider_minus_mid_db=gaps.get('MW'),
                 max_fine_comparison_db=worst,endplane_span_max_db=lead,fine_checks_pass=passes if fine else None,
                 all_adjacent_checks_pass=allpass if not pending else None,status=status,
                 min_observed_db=min(vals),max_observed_db=max(vals),same_sign_and_beyond_005_on_all_levels=bool(sign and min(map(abs,vals))>.005)if not pending else None,
                 interpretation='C to M changes grid step and span. F28 changes grid and step. D isolates the step. MW changes span and absorber.'))
    return gates
def route_checks(rec,route):
    audits=[trace_analysis(rec,r)for r in route]
    all_rows=[x for f in audits for x in f['decomposition']]
    gates=compare(all_rows)
    for f,v in [('route699_readback.csv',[q['quality']for q in audits]),
                ('route699_mode_evolution.csv',[x for q in audits for x in q['event_diagnostics']]),
                ('route699_additivity.csv',all_rows),('route699_convergence.csv',gates)]:
        if v:table(f,v)
    return dict(route_checked=len(audits),route_observable_controls=Counter(t['status']for t in gates),
                route_terminal_max_error=max([q['quality']['projected_terminal_error']for q in audits],default=None),
                route_energy_identity_max_error=max([q['quality']['max_per_station_balance_error']for q in audits],default=None))
if __name__=='__main__':
    from p8_tables import Records,route699
    rec=Records()
    print(route_checks(rec,route699(rec)))
