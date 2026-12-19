"""Vertical transition intervention, with an independently inactive receiver on each geometry. Never subtract blank powers."""
from contact476_setup import *
from terminal_setup import bases
from paired_control import read_field,verify,read_monitor
from control_post import stat,mag
def register_read(name0,levels):
    jobs=[]
    for tier in levels:
        jobs.append((name(tier,'observe'),'contact476_readout.py',[tier],['checks.json','material.csv','stations.csv','pair.csv','comparison.csv',
            'overlap.csv','projections.npz','profiles.npz','sources.csv','catalog_items.json'],
            dict(lane='post',priority=8.44,ram=836,deps=['board_'+name(tier,b)for b in BRANCHES]+[f'board_contact476_history_{n}'for n in (24,28,32)])))
    return feed(name0,jobs)
def analyze(tier):
    src=path(tier,'setup');meta=jread(src/'meta.json');launch=table(src/'launch.npz');rec=record()
    h=meta['grid_um'];q0=meta['guided_power'];F=Full(table(MODE))
    files=[Path(__file__),HERE/'contact476_setup.py',HERE/'contact476.py',HERE/'terminal_setup.py',HERE/'control_post.py',HERE/'native_projection.py',
       HERE/'arc_pair.py',HERE/'paired_control.py',HERE/'mixed530.py',HERE/'board_base.py',HERE/'flux_fields.py',HERE/'angular_geometry.py',
       MODE,SEM/'spectral.py',GE/'pair.json',GE/'joins.csv',GE/'task.json',*(BASIS/f for f in BFILES),
       *(src/f for f in ['launch.npz','real.npz','straight.npz','checks.json','geometry.csv','meta.json','incident.fld','task.json'])]
    refs={}
    for n in [24,28,32]:
        p=JOB/f'contact476_history_{n}';files.extend(p/v for v in ['states.npz','task.json','checkpoints.csv']);refs[n]=table(p/'states.npz')
    info=dict(board=meta['board'],source=SOURCE,receiver=RECEIVER,tier=tier,grid_um=h,dz_um=meta['dz_um'],padding_um=meta['pad_um'],
       chord_um=meta['chord_um'],length_um=SPAN,source_start_um=meta['source_start_um'],source_end_um=meta['source_end_um'],
       receiver_end_um=meta['receiver_end_um'],terminal='OUT',peak_true_chord_error_um=meta['chord_max_um'],
       peak_true_rectangle_error_um=meta['rectangle_error_um'],input_power=q0,input_odd_fraction=meta['odd_fraction'])
    materials=[];cuts=[];pairs=[];screen=[];hist={};ops={};blanks={};receipts={}
    for branch in BRANCHES:
        straight=branch.startswith('straight');off='blank'in branch;d=path(tier,branch);idx=path(tier,'idx_'+branch)
        geometry='synthetic_straight'if straight else'real'
        arrays=table(src/('straight.npz'if straight else'real.npz'))
        verify(d,['out.mon','out.fld']);verify(idx,['out.ipf'])
        for base in (idx,d):
            assert sha(base/'design.ind')==meta['design_sha'][branch]and sha(base/'incident.fld')==meta['incident_sha']
            files.extend(base/n for n in ['design.ind','incident.fld','task.json'])
        files.extend([idx/'out.ipf',d/'out.fld',d/'out.mon'])
        X,Y,I,Z=read_field(idx/'out.ipf');assert abs(Z-meta['index_slice_um'])<.005
        t=meta['control_mid' if straight else'actual_mid']
        def index(q):return float(np.real(I[np.argmin(abs(Y-q[1])),np.argmin(abs(X-q[0]))]))
        n0=index((0.,0.));n1=index(t);err=max(abs(n0-1.5065),abs(n1-(1.5 if off else 1.5065)))
        x,y,field,zf=read_field(d/'out.fld');m=read_monitor(d/'out.mon',14);z=m[:,0]
        assert abs(zf-SPAN)<.05 and abs(z[-1]-SPAN)<.05 and abs(z[0])<.001
        assert np.array_equal(X,x)and np.array_equal(Y,y)
        grid=np.array_equal(x,launch['grid_x'])and np.array_equal(y,launch['grid_y'])
        mismatch=max(max(abs(x-launch['grid_x'])),max(abs(y-launch['grid_y'])))if x.shape==launch['grid_x'].shape and y.shape==launch['grid_y'].shape else None
        scale=q0/m[0,2];rx=np.sqrt(m[:,8:11]*scale)*np.exp(1j*np.deg2rad(m[:,11:14]))
        tx=np.sqrt(m[:,[1,3,4]]*scale)*np.exp(1j*np.deg2rad(m[:,5:8]))
        seam=norm(tx[0]-launch['native_overlap']@launch['input_state']);ratio=qpow(field)*h*h/(m[-1,2]*scale)
        key=dict(**info,model=geometry,branch=branch,material_enabled=not off)
        diag=dict(**key,incident_sha=meta['incident_sha'],mid_z_um=Z,source_n=n0,passive_n=n1,index_error=err,
            material_pass=err<2.e-5,repeated_grid=grid,coordinate_discrepancy_um=mismatch,
            seam_error=seam,seam_pass=bool(mismatch is not None and mismatch<.001 and seam<.005),
            launch_normalization_factor=scale,field_normalization_delta_db=db(ratio),normalization_pass=abs(db(ratio))<.005,
            source_power=qpow(tx[-1]),passive_power=qpow(rx[-1]),exit_window_power=m[-1,2]*scale,
            exit_unassigned=m[-1,2]*scale-qpow(tx[-1])-qpow(rx[-1]),absolute_valid=False)
        materials.append(diag);receipts[branch]=diag
        if off:blanks[branch]=field.copy()
        for j,label,ax,ay,w in [(0,'entry',launch['grid_x'],launch['grid_y'],launch['initial_field']),(-1,'exit',x,y,field)]:
            S,R,T,A,g=bases(F,ax,ay,arrays,j,h)
            cs,cr,co=[v.conj()@w.ravel()*h*h for v in (S,R,T)];alias=A@cs
            head=f'{branch}_{label}_'
            for f0,y0 in [('source',cs),('receive',cr),('deflated',co),('overlap',A),('source_leakage',alias)]:ops[head+f0]=y0
            remaining=(meta['receiver_length_um']-arrays['t'][j])*.001;length=arrays['s'][j]*.001+remaining
            for n in (24,28,32):
                raw_end=clean_end=None
                if not straight or j==-1:
                    tail=refs[n]['receiver_suffix'][j];assert abs(refs[n]['t_um'][j]-arrays['t'][j])<.001
                    R1=tail@cr;R2=tail@co
                    ops[head+f'h{n}_out']=R1;ops[head+f'h{n}_clean']=R2
                    raw_end=db(qpow(R1)*10**(-.0005*length));clean_end=db(qpow(R2)*10**(-.0005*length))
                cuts.append(dict(**key,plane=label,level=n,source_station_um=arrays['s'][j],receiver_coordinate_um=arrays['t'][j],
                     center_gap_um=arrays['gap'][j],local_native_readout_db=db(qpow(rx[j])),local_sem_readout_db=db(qpow(cr)),
                     isolated_source_reprojection_db=db(qpow(alias)),local_sem_deflated_db=db(qpow(co)),
                     deflation_shift_db=db(qpow(co)/qpow(cr))if qpow(cr)else None,overlap_operator_norm=norm(A,2),
                     source_gram_error=g[0],receive_gram_error=g[1],deflated_gram_error=g[2],field_unassigned=qpow(w)*h*h-qpow(cs)-qpow(co),
                     power_path_mm=length if not straight or j==-1 else None,projection_plus_suffix_db=raw_end,deflated_plus_suffix_db=clean_end,
                     valid_suffix=not straight or j==-1,absolute_valid=False))
            del S,R,T
        hist[branch+'_source']=tx;hist[branch+'_receiver']=rx;hist[branch+'_window']=m[:,2]*scale;hist[branch+'_monitor']=m
    z=hist['live_monitor'][:,0];hist['z_um']=z
    assert all(np.array_equal(z,hist[k+'_monitor'][:,0])for k in BRANCHES)
    residual=norm(blanks['blank']-blanks['straight_blank'])/norm(blanks['blank']);del blanks
    for a,b,geometry in [('live','blank','real'),('straight','straight_blank','synthetic_straight')]:
        one=mag(hist[a+'_receiver']);two=mag(hist[b+'_receiver']);e=stat((one,two),z)
        diag=all(receipts[j][test]for j in (a,b)for test in ('material_pass','seam_pass','normalization_pass'))
        d=project(rec,z,a=='straight')
        hist[a+'_gap_um']=d['gap'];hist[a+'_t_um']=d['t'];hist[a+'_center_xy_um']=d['Q']
        samples=np.unique(np.r_[0,len(z)-1,np.argmax(one),np.argmax(two),np.argmin(d['gap']),
                [np.argmin(abs(z-j))for j in rec['knots_um']]])
        for i in samples:
            mask=abs(z-z[i])<=25.0001
            floor=max(np.max(two[mask]),np.ptp(one[mask]))
            screen.append(dict(**info,model=geometry,z_um=z[i],source_um=d['s'][i],receiver_coordinate_um=d['t'][i],center_gap_um=d['gap'][i],
              x_um=d['Q'][i,0],y_um=d['Q'][i,1],active_db=db(one[i]),blank_db=db(two[i]),local_floor_db=db(floor),
              local_margin_db=db(one[i]/floor)if floor else None,absolute_valid=False))
        pairs.append(dict(**info,model=geometry,**e,matched_metadata=diag,blank_field_residual=residual,
             conditional_status='PARTIALLY_VALIDATED'if diag and e['pass_both']and residual<1.e-5 else'UNRESOLVED',
             absolute_status='UNRESOLVED',absolute_valid=False))
    out0=ops['live_exit_receive'];out1=ops['straight_exit_receive']
    diff=qpow(out0-out1);nrm=max(qpow(out0),qpow(out1))
    pivot=dict(**info,true_active_db=pairs[0]['active_db'],control_active_db=pairs[1]['active_db'],
       real_minus_control_db=pairs[0]['active_db']-pairs[1]['active_db'],exit_wave_delta_db=db(diff),exit_change_over_stronger_db=db(diff/nrm)if nrm else None,
       matched_blank_field_residual=residual,all_conditional_pass=all(r['conditional_status']=='PARTIALLY_VALIDATED'for r in pairs),
       absolute_valid=False)
    cwrite('material.csv',materials);cwrite('pair.csv',pairs);cwrite('comparison.csv',[pivot]);cwrite('overlap.csv',cuts);cwrite('stations.csv',screen)
    np.savez_compressed('profiles.npz',**hist);np.savez_compressed('projections.npz',**ops)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(**pivot,notes='Single true 50 um closest point. Primary and artificial straightened receiver share the same launch and physical exit.',
       controls='Active and inactive pairs are kept separately along the whole aperture. Because the source remains unchanged, blank exit fields must agree despite monitor locations.',
       caution='The complex difference is an intervention in the guided projection, not independently resolved XT. The three-mode scalar prefixes and suffixes omit radiation.',
       geometry='The artificial reference changes height and curvature together in the upstream segment and cannot isolate a single cause.'))
    jwrite('catalog_items.json',[dict(board='Z1778',section='real_structure',kind=f'paired_drop_{tier}_'+f.split('.')[0],name=f,
        units='um, dB, normalized power, complex amplitude',scope='Local source to a receiver with a vertical double arc versus a synthetic straight control.',
        tier='native_local_with_matched_blank_and_scalar_history',status='PARTIALLY_VALIDATED'if pivot['all_conditional_pass']else'UNRESOLVED',
        notes='True input and output roles retained. Only the real geometry represents route 455. No full-board acceptance.')
        for f in ['stations.csv','material.csv','pair.csv','comparison.csv','overlap.csv','profiles.npz','projections.npz']])
    print(pivot,flush=True)
if __name__=='__main__':analyze(sys.argv[1])
