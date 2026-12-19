"""Validate material, seams, normalization, local readout planes and physical direction for opposing O2 387 and 396."""
from counter_native import *
from native_projection import measures,basis_files,qpow
def observe(src,tier):
    def d(part):return folder(src,tier,part)
    q=jread('meta.json');lead=d('src');join=d('join');P=np.array(q['points'])
    files=[Path(__file__),HERE/'witness_pair.py',HERE/'native_projection.py',HERE/'paired_control.py',HERE/'board_base.py',ASEC,ROUTES,RBASE,HERE/'counter_native.py',
          lead/'out.fld',lead/'out.mon',lead/'task.json',join/'input.csv',join/'checks.json',join/'task.json',*(BASIS/f for f in BFILES)]
    input0,=cread(join/'input.csv');t=read_monitor(lead/'out.mon',8)
    p0=float(input0['source_input_guided']);p1=float(input0['window_monitor']);supply=float(input0['window_file'])
    base=dict(board='O2',source=src,receiver=q['receiver'],tier=tier,x_um=q['x_um'],dz_um=q['dz_um'],pad_um=q['pad_um'],pade=q['pade'],
        chord_step_um=q['geometry_step_um'],L_um=q['L'],source_start_um=q['s0_um'],receiver_start_um=q['rx_start_um'],
        receiver_finish_um=q['rx_end_um'],ray='IN_to_IN_local',reached_facing=q['accessible_other_input'],user_target=q['nominal_other_output'],requested=q['requested'],includes_complete_receiver=False,absolute_valid=False)
    checks=[];traces={};readout=[]
    short=basis_files()
    for side in ('live','blank'):
        idx=d('idx_'+side);job=d(side)
        verify(idx,['out.ipf']);verify(job,['out.fld','out.mon'])
        for branch in (idx,job):
            assert sha(branch/'design.ind')==q[side+'_sha']and sha(branch/'incident.fld')==sha(lead/'out.fld')==input0['input_sha']
            files.extend([branch/'task.json',branch/'design.ind',branch/'incident.fld'])
        files.extend([idx/'out.ipf',job/'out.mon',job/'out.fld'])
        X,Y,I,Z=read_field(idx/'out.ipf')
        assert abs(Z-q['mid_z_um'])<.005
        def index_check(x,y,expected):
            i=np.argmin(abs(X-x));j=np.argmin(abs(Y-y))
            adjust=1.503*(X[i]*q['mid_kx']+Y[j]*q['mid_ky'])
            value=I[j,i]+adjust
            return float(value),abs(float(value)-expected)
        n0,e0=index_check(0.,0.,1.5065)
        n1,e1=index_check(*q['mid_xy'],1.5065 if side=='live'else 1.5)
        valid_index=max(e0,e1)<2.e-5
        a=read_monitor(job/'out.mon',14);z=a[:,0]
        assert abs(z[0])<.001 and abs(z[-1]-q['L'])<.05
        x,y,u,zf=read_field(job/'out.fld')
        assert abs(zf-q['L'])<.05 and np.array_equal(x,X)and np.array_equal(y,Y)
        raw=a[:,8:11];weights=p1/a[0,2]/p0;normed=raw*weights
        traces[side+'_receiver_power']=normed
        traces[side+'_receiver_field']=np.sqrt(normed)*np.exp(1j*np.deg2rad(a[:,11:14]))
        traces[side+'_monitor']=a
        traces[side+'_main_window']=a[:,2]*weights
        traces[side+'_unprojected']=weights*(a[:,2]-np.sum(a[:,[1,3,4,8,9,10]],axis=1))
        traces[side+'_guided']=weights*a[:,[1,3,4]].sum(axis=1)
        xx,yy=np.meshgrid(X,Y)
        # Diagnostic phase correction at the exit uses the last chord as in native MONITOR_FILE_POWER.
        # measures() expects its first station to be zero, including a noninitial chord.
        fd=P[-2:].copy();fd[:,2]-=fd[0,2]
        assert fd[0,2]==0. and fd[1,2]>0.
        dummy={'real_geometry':{'points':fd}}
        for method,B,g in measures(xx,yy,u,dummy,P[-1],q['x_um'],short,None):
            c=B.conj()@u.ravel()*(q['x_um']**2/np.sqrt(supply))
            ref=np.sqrt(raw[-1])*np.exp(1j*np.deg2rad(a[-1,11:14]))
            readout.append(dict(**base,role=side,method=method,independent_db=db(qpow(c)*weights),
                reported_db=db(qpow(ref)*weights),difference_db=db(qpow(c)/qpow(ref)) if qpow(ref)>0. else None,
                gram_defect=g,relative_complex_error=norm(c-ref)/max(norm(ref),1.e-25)))
        seam=abs(db((a[0,[1,3,4]].sum()/a[0,2])/(t[-1,[1,3,4]].sum()/t[-1,2])))
        cm=np.max(abs(coeff(t[-1])-coeff(a[0])))
        norm_error=db(qpow(u)*q['x_um']**2/supply/a[-1,2])
        checks.append(dict(**base,side=side,corrected_index_source=n0,corrected_index_other=n1,material_error=max(e0,e1),
            material_pass=valid_index,peak_monitor_increase=np.max(a[:,2]-a[0,2]),minimum_residual=np.min(traces[side+'_unprojected']),
            normalization_error_db=norm_error,normalization_pass=abs(norm_error)<=.005,initial_seam_db=seam,initial_complex_discrepancy=cm,
            seam_pass=seam<.005 and cm<1.e-3,final_raw_window=a[-1,2],input_hash=input0['input_sha']))
    assert np.array_equal(traces['live_monitor'][:,0],traces['blank_monitor'][:,0])
    on=traces['live_receiver_power'].sum(axis=1);off=traces['blank_receiver_power'].sum(axis=1)
    traces['z_um']=z
    traces['chord_geometry']=P
    traces['receiver_s_um']=np.interp(z,P[:,2],P[:,3])
    traces['dx_um']=np.interp(z,P[:,2],P[:,0]);traces['dy_um']=np.interp(z,P[:,2],P[:,1])
    traces['gap_um']=np.hypot(traces['dx_um'],traces['dy_um'])
    traces['heading_deg']=np.interp(z,P[:,2],P[:,5])
    traces['coherent_difference']=traces['live_receiver_field']-traces['blank_receiver_field']
    test=np.flatnonzero(np.diff(np.signbit(traces['dx_um'])))
    assert len(test)==0 and np.max(abs(np.diff(traces['receiver_s_um'])+np.diff(z)))<1.e-7
    probes=[];ids=np.r_[0,test,np.argmin(traces['gap_um']),np.argmax(on),np.argmax(off),len(z)-1]
    for i in sorted(set(ids)):
        m=abs(z-z[i])<=25.001
        floor=max(np.max(off[m]),np.ptp(on[m]))
        v=traces['live_receiver_power'][i]
        probes.append(dict(**base,z_um=z[i],source_station_um=q['s0_um']+z[i],receiver_station_um=traces['receiver_s_um'][i],
            gap_um=traces['gap_um'][i],heading_deg=traces['heading_deg'][i],active_db=db(on[i]),blank_db=db(off[i]),
            floor_db=db(floor),margin_db=db(on[i]/floor)if floor else None,coherent_difference_db=db(qpow(traces['coherent_difference'][i])),
            active_fund_db=db(v[0]),active_odd_X_db=db(v[1]),active_odd_Y_db=db(v[2])))
    local=probes[-1];broad=db(on[-1]/off.max())if off.max()>0 else None
    a0=all(c['material_pass']and c['seam_pass']and c['normalization_pass']for c in checks)
    passes=bool(local['margin_db']is not None and local['margin_db']>=10. and broad is not None and broad>=10.)
    status='PARTIALLY_VALIDATED'if a0 and passes else 'UNRESOLVED'
    final=dict(**base,entry_odd_fraction=input0['odd_fraction'],anchor_odd_fraction=q['odd_anchor'],entry_guide_power=input0['guided'],
        all_seam_index_power_checks=a0,active_db=local['active_db'],blank_db=local['blank_db'],tail_floor_db=local['floor_db'],
        local_margin_db=local['margin_db'],whole_blank_db=db(off.max()),whole_margin_db=broad,background_pass=passes,
        peak_active_db=db(on.max()),peak_z_um=z[np.argmax(on)],peak_blank_z_um=z[np.argmax(off)],
        conditional_status=status,absolute_status='UNRESOLVED',nominal_receiver_db=None)
    cwrite('pair.csv',[final]);cwrite('endpoints.csv',checks);cwrite('readout.csv',readout);cwrite('witnesses.csv',probes)
    np.savez_compressed('profiles.npz',**traces);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(**base,conditional_status=status,absolute_status='UNRESOLVED',paired_identical_raw_launch=True,
       guard='both central indices, matched coherent seam and independently normalized end-window power',
       coverage='source +s meets receptor -s. Local projection toward the other input. No backscatter model or receiver continuation',
       noise='maximum of active peak-to-peak and matched blank in final 25 um, plus separate whole-blank maximum'))
    print(final)
if __name__=='__main__':observe(int(sys.argv[1]),sys.argv[2])
