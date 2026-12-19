"""Interference at the internal plane of a *measured numerical* forward pair.

Recontract the stored transverse fields. This does not launch a solver. The
mode-only and phase-shifted cases are controlled numerical counterfactuals.
The complement of the three scalar basis functions is not a calibrated
radiation channel. A matrix transpose in these contractions is algebraic.
"""
from p8_common import *
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from p8_fft_tables import verify
ARMS=('blank','A','B','AB')
def intensity(v,n):
    return np.sum(abs(v[...,:n])**2,axis=-1)
def interaction(v):
    # v order [blank,A,B,AB]. Guard against division in nearly dark ports.
    if min(v)<=1.e-12:return None
    return -10.*math.log10(float(v[3]*v[0]/(v[1]*v[2])))
def sub(x,y):return x-y if x is not None and y is not None else None
def decompose(rec,fft):
    balance=[];curves=[];summary=[]
    for r in fft:
        if r['parity']!='even':continue
        path=verify(rec,r['job'],'transfer.npz')
        with np.load(path) as z:
            assert z['arm_names'].tolist()==list(ARMS)
            assert z['mode_names'].tolist()==['fundamental','odd_x']
            f=z['midpoint_forward'].reshape(2,2,2)[:,0,:] # [A absent/present,mid mode] for fundamental input
            g=z['midpoint_transpose'].reshape(2,2,2) # [B absent/present,out,mid mode]
            contrib=np.stack([g[i//2]*f[i%2][None,:] for i in range(4)])
            even=contrib[...,0];odd=contrib[...,1]
            modal=even+odd;actual=z['full'][:,:,0]
            residual=actual-modal
            assert np.max(abs(modal-z['restricted'][:,:,0]))<1.e-12
        info={k:r[k] for k in ('job','board','tier','events','group','physical_separation_um')}
        for scope,n in [('fund',1),('guided',2)]:
            p=intensity(actual,n);m=intensity(modal,n);a=intensity(even,n);b=intensity(odd,n)
            c=intensity(residual,n)
            ab=2*np.sum(np.real(np.conj(even[:,:n])*odd[:,:n]),axis=1)
            mc=2*np.sum(np.real(np.conj(modal[:,:n])*residual[:,:n]),axis=1)
            err=abs(p-a-b-c-ab-mc)
            assert np.max(err)<1.e-12
            base=interaction(p);proj=interaction(m);random_phase=interaction(a+b)
            single=interaction(a)
            assert base is not None and abs(base-r[scope+'_interaction_db'])<1.e-9
            assert proj is not None and abs(proj-r[scope+'_projected_mid_interaction_db'])<1.e-9
            for j,arm in enumerate(ARMS):
                balance.append(dict(**info,scope=scope,arm=arm,input='fund',mid_fund_power=float(abs(f[j%2,0])**2),
                   mid_odd_x_power=float(abs(f[j%2,1])**2),mid_fund_path_power=float(a[j]),mid_odd_path_power=float(b[j]),
                   coherent_mixed_term=float(ab[j]),predicted_modal_power=float(m[j]),
                   complementary_path_power=float(c[j]),mixed_term_with_complement=float(mc[j]),
                   full_transmitted_power=float(p[j]),identity_error=float(err[j]),
                   evidence=path.relative_to(ROOT.parent).as_posix()))
            changes=[];controlled=[]
            for deg in range(0,360,5):
                tmp=even+np.exp(1j*math.radians(deg))*odd
                full=interaction(intensity(tmp+residual,n));modes=interaction(intensity(tmp,n))
                if deg==0:assert abs(full-base)<1.e-12 and abs(modes-proj)<1.e-12
                changes.append(full);controlled.append(modes)
                curves.append(dict(**info,scope=scope,relative_odd_phase_increment_deg=deg,all_other_fields_unchanged_db=full,
                                   omit_complement_db=modes,mode_only_phase_averaged_power_db=random_phase,
                                   nominal_station=deg==0,protocol='odd_x rephasing at cut. Synthetic diagnostic'))
            meta=dict(**info,scope=scope,stored_full_interaction_db=base,projected_interaction_db=proj,
                      incoherent_interaction_db=random_phase,single_mode_interaction_db=single,
                      coherent_minus_incoherent_db=sub(proj,random_phase),
                      full_minus_coherent_db=sub(base,proj),full_minus_single_mode_db=sub(base,single),
                      decomposition_error_max=float(np.max(err)),number_unresolved_phases=changes.count(None),
                      cross_section_rephasing_only=True)
            for tag,values in [('full',changes),('modal',controlled)]:
                pairs=[(i*5,x) for i,x in enumerate(values)if x is not None]
                lo=min(pairs,key=lambda t:t[1]);hi=max(pairs,key=lambda t:t[1])
                meta.update({tag+'_min_deg':lo[0],tag+'_min_db':lo[1],tag+'_max_deg':hi[0],tag+'_max_db':hi[1],
                             tag+'_span_db':hi[1]-lo[1],tag+'_sign_switch':lo[1]<0.<hi[1]})
            summary.append(meta)
    for f,data in [('midpoint_components.csv',balance),('midpoint_phase_diagnostics.csv.gz',curves),('midpoint_interference.csv',summary)]:
        if data:table(f,data)
    return summary
def level_consistency(fft):
    # Compare the same observable and station. There is no power floor
    # interpretation on Δ = IL_AB - IL_A - IL_B.
    groups=defaultdict(dict);rows0=[]
    for r in fft:groups[r['group'],r['parity']][r['tier']]=r
    for (group,parity),t in groups.items():
        base=t.get('M')
        if not base:continue
        for scope in ['fund','guided'] if parity=='even'else['guided']:
            for q in ['interaction','joint']:
                k=scope+'_'+q+'_db'
                required=['M','F','U','W','T']+(['FW','UW','L']if group in ('G','V')else[])
                if parity=='odd':required=[z for z in required if z not in ('T','W','L')]
                estimates={tier:float(v[k])for tier,v in t.items()if k in v}
                missing=sorted(set(required)-set(estimates))
                anchors=[(x,y)for x,y in [('M','F'),('F','U'),('M','W'),('F','FW'),('U','UW'),('F','T'),('F','L'),('FW','UW')] if {x,y}<=set(required)]
                deltas={x+'_'+y:estimates[y]-estimates[x]for x,y in anchors if x in estimates and y in estimates}
                absmax=max([abs(v)for v in deltas.values()],default=None)
                agrees=absmax is not None and absmax<=.005
                observed=list(estimates.values());minimum=min(observed);maximum=max(observed)
                same_sign=minimum>0 or maximum<0
                verdict=('UNCONVERGED'if absmax is not None and not agrees else
                         'PARTIALLY_VALIDATED'if agrees and not missing else'UNRESOLVED')
                robust=bool(same_sign and min(map(abs,observed))>.005 and not missing)if q=='interaction'else None
                rows0.append(dict(group=group,board=base['board'],events=base['events'],parity=parity,scope=scope,observable=q,
                              launched_mode='fund'if parity=='even'else'odd_y',required_levels=required,pending_levels=missing,
                              observed_levels_db=estimates,matched_differences_db=deltas,
                              largest_control_change_db=absmax,minimum_db=minimum,maximum_db=maximum,span_db=maximum-minimum,
                              same_sign_and_above_005_all_required=robust,coincident_005db_change_test=agrees and not missing,
                              status=verdict,scope_limit='forward scalar, fixed nominal gap. Signed interaction != absolute crosstalk'))
    if rows0:table('fft_nominal_convergence.csv',rows0)
    return rows0
def native_controls(native,fft):
    # Spacing controls preserve each code's native boundary placement. Never
    # substitute the nearest spacing for an exact matched geometry.
    samples=defaultdict(list)
    if not (ROOT/'fft_spacing_samples.csv.gz').is_file():return []
    for r in rows(ROOT/'fft_spacing_samples.csv.gz'):
        if r['parity']!='even'or r['group']not in('G','V'):continue
        samples[r['board'],r['tier']].append(r)
    out=[]
    for v in native:
        if v['variant']not in ('m','f','a','b','w','t','x','p','q'):continue
        for (board,tier),series in samples.items():
            if board!=v['board']:continue
            sep=float(v['separation_um'])
            raw=min(series,key=lambda x:abs(float(x['separation_um'])-sep));error=float(raw['separation_um'])-sep
            if abs(error)>1.12:continue
            for scope in ['fund','guided']:
                a=float(v[scope+'_interaction_db']);b=float(raw[scope+'_interaction_db'])
                aa=float(v['AB_'+scope+'_db']);bb=float(raw[scope+'_joint_db'])
                out.append(dict(board=board,route=699,events=v['events'],scope=scope,variant=v['variant'],native_sep_um=sep,
                      scalar_tier=tier,scalar_sep_um=float(raw['separation_um']),station_difference_um=error,
                      native_interaction_db=a,scalar_interaction_db=b,native_minus_scalar_interaction_db=a-b,
                      matching_sign=a*b>0.,native_joint_db=aa,scalar_joint_db=bb,native_minus_scalar_joint_db=aa-bb,
                      native_in_run_status=v['status'],native_evidence=v['source'],scalar_job=raw['job'],
                      no_interpolation=True,protocol='Cross-method consistency diagnostic, independent meshes, transverse profile and boundary treatment'))
    if out:table('joint_699_model_comparison.csv',out)
    return out
def additivity(rec,fft,native):
    summary=decompose(rec,fft);controls=level_consistency(fft);compare=native_controls(native,fft)
    return dict(phase_resolved_midpoint_observables=len(summary),level_comparisons=len(controls),native_scalar_pairs=len(compare),
                midpoint_balance_max=max([r['decomposition_error_max']for r in summary],default=None))
if __name__=='__main__':
    from p8_tables import Records,fft_tables,multi_native
    rec=Records()
    print(additivity(rec,fft_tables(rec),multi_native(rec)))
