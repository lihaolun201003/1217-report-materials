"""Interference and launch decomposition tests. Matched blank and active channels remain separate throughout."""
from board_base import *
from paired_control import ident,mainpath,paths,CONTRAST,ROLES,read_monitor,read_field,verify
from mixed530 import ARCH
import numpy as np
from numpy.linalg import norm
def mag(f):return np.sum(abs(f)**2,axis=-1)
def power(f):return float(np.vdot(f,f).real)
def stat(y,z):
    a,b=y
    m=z>=z[-1]-25.;i=int(np.argmax(a));j=int(np.argmax(b))
    quiet=max(np.ptp(a[m]),np.max(b[m]))
    local=db(a[-1]/quiet)if quiet>0 else None
    along=db(a[-1]/np.max(b))if np.max(b)>0 else None
    return dict(active_db=db(a[-1]),blank_db=db(b[-1]),peak_blank_db=db(b[j]),peak_blank_um=z[j],
        peak_live_db=db(a[i]),peak_live_um=z[i],floor_db=db(quiet),tail_margin_db=local,whole_margin_db=along,
        pass_both=bool(local is not None and along is not None and min(local,along)>=10.))
def main(src,tier):
    key=ident(src,tier);design=JOB/(key+'_setup');proof=mainpath(src,tier,'join')
    d=paths(src,tier);inputs={r['component']:r for r in cread(design/'launches.csv')}
    check=jread(design/'checks.json');base=cread(proof/'evidence.csv')[0]
    guide0=float(base['guided_launch']);end_window=float(base['window'])
    assert abs(end_window-check['monitor_window'])<1e-9
    h=jread(mainpath(src,tier,'src')/'meta.json')['x_um']
    files=[Path(__file__),HERE/'paired_control.py',HERE/'paired_basis.py',HERE/'board_base.py',proof/'evidence.csv',
       design/'components.npz',design/'launches.csv',design/'checks.json',design/'task.json']
    meta=dict(board='Z1778',source=src,receiver=int(inputs['raw']['dst']),tier=tier,x_um=h)
    rows=[];traces={};closures=[];initial=[];z=None
    with np.load(design/'components.npz')as basis:
        for role in ROLES:
            fields={};padded_hist={}
            for c in ('raw',*CONTRAST):
                branch=mainpath(src,tier,role)if c=='raw' else d[c,role]
                verify(branch,['out.mon','out.fld'])
                if c!='raw':
                    assert sha(branch/'incident.fld')==inputs[c]['incident_sha']
                    assert sha(branch/'design.ind')==sha(mainpath(src,tier,role)/'design.ind')
                files.extend(branch/t for t in ('design.ind','incident.fld','task.json','out.mon','out.fld'))
                m=read_monitor(branch/'out.mon',14)
                if z is None:z=m[:,0].copy()
                assert np.array_equal(m[:,0],z)
                X,Y,u,q=read_field(branch/'out.fld')
                assert abs(q-z[-1])<.01
                fields[c]=u
                factor=float(inputs[c]['window_fraction'])*end_window/guide0/m[0,2]
                inlet=float(inputs[c]['power'])
                total=power(u)*h*h/inlet
                main=np.sqrt(m[:,[1,3,4]]*factor)*np.exp(1j*np.deg2rad(m[:,5:8]))
                rx=np.sqrt(m[:,8:11]*factor)*np.exp(1j*np.deg2rad(m[:,11:14]))
                expected=basis[c+'_readout']*np.sqrt(end_window/check['window_power']/guide0)
                initial.append(dict(**meta,role=role,component=c,input_sha=sha(branch/'incident.fld'),input_monitor=m[0,2],factor=factor,
                    launched_component_power=inlet,restored_window_power=total,monitor_window_end=m[-1,2],
                    normalized_window_delta_db=db(total/m[-1,2]),readout_error_amp=norm(main[0]-expected),
                    input_main_norm=norm(main[0]),max_window_increase=float(np.max(m[:,2]-m[0,2])),
                    min_unassigned=float(np.min(m[:,2]-np.sum(m[:,[1,3,4,8,9,10]],axis=1)))))
                traces[role+'_'+c]=rx;traces[role+'_'+c+'_source']=main
                traces[role+'_'+c+'_window']=m[:,2]*factor
            # Two independent linear identities in the same native phase reference.
            for method,c1,c2,c3,k2,k3 in [('incident','raw','guided','residual',-1.,-1.),('odd_sign','guided','flip','fund',1.,-2.)]:
                E=fields[c1]+k2*fields[c2]+k3*fields[c3]
                r=traces[role+'_'+c1]+k2*traces[role+'_'+c2]+k3*traces[role+'_'+c3]
                R=traces[role+'_'+c1]
                det=power(r[-1])
                closures.append(dict(**meta,role=role,identity=method,end_window_relative_norm=norm(E)/norm(fields[c1]),
                    receive_relative_fro=norm(r)/max(norm(R),1.e-25),peak_residual_power_db=db(mag(r).max()),
                    terminal_residual_db=db(det),terminal_reference_db=db(power(R[-1])),
                    final_closure_margin_db=db(power(R[-1])/det)if det>0 else None))
                traces[role+'_'+method+'_closure']=r
            guided=traces[role+'_guided'];flip=traces[role+'_flip'];X=traces[role+'_X']
            traces[role+'_odd_linear']=.5*(guided-flip)
            traces[role+'_fund_linear']=.5*(guided+flip)
            traces[role+'_Y_linear']=traces[role+'_odd_linear']-X
    components=('raw',*CONTRAST,'odd_linear','fund_linear','Y_linear')
    for c in components:
        a,b=[traces[role+'_'+c] for role in ROLES]
        data=stat((mag(a),mag(b)),z)
        if c in inputs:key0=float(inputs[c]['prefix_equivalent'])
        elif c=='Y_linear':key0=float(inputs['Y']['prefix_equivalent'])
        elif c=='fund_linear':key0=float(inputs['fund']['prefix_equivalent'])
        else:key0=float(inputs['X']['prefix_equivalent'])+float(inputs['Y']['prefix_equivalent'])
        rows.append(dict(**meta,component=c,isolated_direct=c in ('raw',*CONTRAST),incident_equivalent_power=key0,
            relative_to_component_input_db=db(power(a[-1])*guide0/key0),**data,
            active_fund_db=db(abs(a[-1,0])**2),active_odd_X_db=db(abs(a[-1,1])**2),active_odd_Y_db=db(abs(a[-1,2])**2),
            absolute_valid=False))
    raw=cread(mainpath(src,tier,'summary')/'summary.csv')[0]
    assert abs(rows[0]['active_db']-float(raw['active_endpoint_db']))<1.e-5
    assert abs(rows[0]['blank_db']-float(raw['blank_endpoint_db']))<1.e-5
    comparisons=[]
    for role in ROLES:
        for kind,x,y in [('guided_and_residual','guided','residual'),('fund_and_odd','fund','odd_linear'),('odd_X_and_odd_Y','X','Y_linear')]:
            A=traces[role+'_'+x][-1];B=traces[role+'_'+y][-1]
            incoh=power(A)+power(B);width=2.*abs(np.vdot(A,B))
            comparisons.append(dict(**meta,role=role,comparison=kind,component_a_db=db(power(A)),component_b_db=db(power(B)),
                fixed_phase_sum_db=db(power(A+B)),incoherent_db=db(incoh),phase_low_db=db(max(0.,incoh-width)),
                phase_high_db=db(incoh+width),relative_complex_inner_product=np.angle(np.vdot(A,B),deg=True),
                phase_intervention_only=True,absolute_valid=False))
    exposure=NEW/'05_REAL_3D_PROXIMITY/exposure_pairs.csv';files.append(exposure)
    side,=[r for r in cread(exposure) if r['source']==str(src)and r['tier']==tier]
    y=rows[-1]
    compare=dict(**meta,legacy_extended_Y_db=float(side['active_db']),current_inferred_Y_db=y['relative_to_component_input_db'],
        Y_difference_db=y['relative_to_component_input_db']-float(side['active_db']),current_X_db=next(r['relative_to_component_input_db']for r in rows if r['component']=='X'),
        cross_basis_difference='source 91 um square parity FD vs archived rectangular Y, matched geometry',absolute_valid=False)
    cwrite('decomposition.csv',rows);cwrite('input_normalization.csv',initial);cwrite('closure.csv',closures)
    cwrite('phase_interference.csv',comparisons);cwrite('Y_control.csv',[compare])
    np.savez_compressed('control_fields.npz',z_um=z,**traces)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(**meta,terminal_plane_um=float(z[-1]),native_launch_tests=2*len(CONTRAST),nominal_port=False,
        field_closure_max=max(r['end_window_relative_norm']for r in closures),
        receiver_closure_max=max(r['receive_relative_fro']for r in closures),
        max_normalization_error_db=max(abs(r['normalized_window_delta_db'])for r in initial),
        raw_both_background_pass=rows[0]['pass_both'],physical_status='UNRESOLVED',
        reference='native component monitor multiplied by measured launch power and prefix window. Same absolute phase convention.',
        residual='everything outside the three extended isolated modes, including radiation and launch-basis mismatch',
        controls='guided plus and minus odd launch, fundamental, X and residual each propagated separately',
        derived='Y, joint odd, and fund_linear use complex monitor combinations. Raw result has no blank subtraction.'))
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2])
