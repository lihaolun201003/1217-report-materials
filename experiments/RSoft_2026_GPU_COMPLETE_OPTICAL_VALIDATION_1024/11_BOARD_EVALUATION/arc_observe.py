"""Read raw BeamPROP powers and isolate end-aperture nonorthogonality on two O2 double contacts."""
from arc_pair import *
from paired_control import verify,read_monitor,read_field
from native_projection import qpow,measures,basis_files
from control_post import stat,mag
def queue(name,levels):
    jobs=[]
    for tier,priority in levels:
        for j,src in enumerate(SITES):
            q=priority+.004*j
            def key(stage):return ident(src,tier,stage)
            setup=(key('setup'),'arc_pair.py',['setup',str(src),tier],
                ['launch.npz','incident.fld','geometry.csv','meta.json','checks.json','sources.csv'],
                dict(lane='post',ram=535,priority=8.41,deps=['board_arc_history_28','board_arc_geometry']))
            jobs.append(setup)
            baseline=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
            for side in ('live','blank'):
                idx='idx_'+side
                test=['index_profile=1','domain_min=2252.','domain_max=2252.','slice_display_mode=DISPLAY_CONTOURMAPXY']
                jobs.append((key(idx),'',[],['out.ipf'],dict(lane='cpu',cmd=baseline+test,group='board_arc_pair',limit=1,priority=q-.015,
                   ram=400,threads=1,timeout=3600,deps=['board_'+key('setup')])))
                jobs.append((key(side),'',[],['out.fld','out.mon'],dict(lane='cpu',cmd=baseline+[f'monitor_step_size={MESHS[tier][1]}'],
                  group='board_arc_pair',limit=1,priority=q+.001*(side=='blank'),ram=475,threads=1,timeout=24000,
                  deps=['board_'+key('idx_live'),'board_'+key('idx_blank')])))
            jobs.append((key('observe'),'arc_observe.py',[str(src),tier],
                ['checks.json','pair.csv','stations.csv','overlap.csv','material.csv','readout.csv','profiles.npz','projections.npz',
                 'catalog_items.json','sources.csv'],
                dict(lane='post',priority=8.43,ram=701,deps=['board_'+key('live'),'board_'+key('blank'),
                    'board_arc_history_24','board_arc_history_28','board_arc_history_32'])))
    return feed(name,jobs)
def assess(full,X,Y,disp,M,h):
    # Relative cut geometry in the source frame. Receiver axes supplied in the same orientation as the local branch.
    assert norm(M.T@M-np.eye(3))<1.e-7 and M[2,2]>.35
    p=full(X.ravel(),Y.ravel())[0]
    S,gs=readset(p,h);delta=np.column_stack([X.ravel()-disp[0],Y.ravel()-disp[1],np.full(X.size,-disp[2])])
    u,v,t=(delta@M).T
    raw=full(u,v)[0]*(np.sqrt(M[2,2])*np.exp(1j*full.d['beta'][:,None]*t[None,:]))
    R,gr=readset(raw,h)
    # Columns act on source amplitudes. Separate normalization for the receive subspace.
    A=R.conj()@S.T*h*h
    T,gt=readset(R-A.conj()@S,h)
    assert norm(T.conj()@S.T*h*h)<1.e-8
    return S,R,T,A,(gs,gr,gt)
def close(full,x,y,d,signed_deg,field,h):
    theta=np.deg2rad(signed_deg);c=np.cos(theta);s=np.sin(theta)
    M=np.array([[c,0.,s],[0.,1.,0.],[-s,0.,c]])
    X,Y=np.meshgrid(x,y);S,R,T,A,g=assess(full,X,Y,(d[0],d[1],0.),M,h)
    cs=S.conj()@field.ravel()*h*h;cr=R.conj()@field.ravel()*h*h;co=T.conj()@field.ravel()*h*h
    return cs,cr,co,A,g
def observe(src,tier):
    def folder(stage):return taskdir(src,tier,stage)
    setup=folder('setup');meta=jread(setup/'meta.json');h=meta['x_um'];P=np.array(meta['points']);L=meta['length_um']
    F=Full(table(MODE));en=table(setup/'launch.npz');q0=meta['input_power']
    refs={};base='s'+str(src)+'_'
    files=[Path(__file__),HERE/'arc_pair.py',HERE/'native_projection.py',HERE/'paired_control.py',HERE/'control_post.py',HERE/'board_base.py',
       HERE/'flux_fields.py',MODE,SEM/'spectral.py',*(setup/x for x in ('launch.npz','checks.json','incident.fld','geometry.csv','task.json','meta.json')),
       *(BASIS/f for f in BFILES)]
    for n in (24,28,32):
        p=JOB/f'arc_history_{n}';refs[n]=table(p/'states.npz');files.extend([p/'task.json',p/'states.npz',p/'checkpoints.csv'])
    identifier=dict(board='O2',source=src,receiver=meta['receiver'],tier=tier,grid_um=h,dz_um=meta['dz_um'],aperture_pad_um=meta['pad_um'],
        chord_um=meta['step_um'],source_start_um=meta['start_um'],source_end_um=meta['end_um'],receiver_end_um=meta['receiver_end_um'])
    rows=[];planes=[];numeric=[];series={};complex0={};materials=[];stops=[]
    short=basis_files()
    for side in ('live','blank'):
        d=folder(side);idx=folder('idx_'+side)
        verify(d,['out.mon','out.fld']);verify(idx,['out.ipf'])
        for root in (idx,d):
            assert sha(root/'design.ind')==meta['active_sha'if side=='live'else'blank_sha']
            assert sha(root/'incident.fld')==meta['incident_sha']
            files.extend(root/f for f in ('task.json','design.ind','incident.fld'))
        files.extend([d/'out.mon',d/'out.fld',idx/'out.ipf'])
        X,Y,I,Z=read_field(idx/'out.ipf')
        assert abs(Z-meta['mid_z_um'])<.005
        def center(x,y):return float(np.real(I[np.argmin(abs(Y-y)),np.argmin(abs(X-x))]))
        n0=center(0.,0.);n1=center(*meta['mid_xy'])
        materr=max(abs(n0-1.5065),abs(n1-(1.5065 if side=='live'else 1.5)))
        x,y,u,z1=read_field(d/'out.fld');m=read_monitor(d/'out.mon',14);z=m[:,0]
        assert abs(z1-L)<.05 and abs(z[-1]-L)<.05 and abs(z[0])<.001
        assert np.array_equal(x,X)and np.array_equal(y,Y)
        dx=max(max(abs(x-en['grid_x'])),max(abs(y-en['grid_y'])))if len(x)==len(en['grid_x'])and len(y)==len(en['grid_y'])else None
        inp=en['initial_field'];raw=qpow(inp)*h*h
        assert abs(raw-q0)<1.e-7
        # RSoft normalizes to each launch. Restore the actual three-mode power relative to one prefix excitation.
        factor=q0/m[0,2];power=m[:,8:11]*factor
        rx=np.sqrt(power)*np.exp(1j*np.deg2rad(m[:,11:14]))
        a=np.sqrt(m[:,[1,3,4]]*factor)*np.exp(1j*np.deg2rad(m[:,5:8]))
        ratio=qpow(u)*h*h/(factor*m[-1,2])
        seam=norm(a[0]-en['native_vs_sem']@en['input_state'])
        info=dict(**identifier,side=side,input_sha=meta['incident_sha'],index_slice_um=Z,n_source=n0,n_receiver=n1,
             max_index_error=materr,material_pass=materr<2.e-5,input_grid_discrepancy_um=dx,input_3mode_power=q0,
             monitor_input_window=m[0,2],input_monitor_factor=factor,field_normalization_delta_db=db(ratio),launch_vector_error=seam,
             source_measured_at_entry=qpow(a[0]),minimum_unassigned=min(factor*m[:,2]-mag(rx)-mag(a)),
             normalization_pass=abs(db(ratio))<.005,seam_pass=seam<.003,absolute_valid=False)
        materials.append(info)
        xx,yy=np.meshgrid(x,y)
        end=np.array(P[-2:]);end[:,2]-=end[0,2];dummy={'real_geometry':{'points':end}}
        for method,W,g in measures(xx,yy,u,dummy,P[-1],h,short,None):
            pr=W.conj()@u.ravel()*h*h
            numeric.append(dict(**identifier,side=side,method=method,native_db=db(qpow(rx[-1])),independent_db=db(qpow(pr)),
                 relative_magnitude_delta_db=db(qpow(pr)/qpow(rx[-1]))if qpow(rx[-1])else None,
                 complex_relative_error=norm(pr-rx[-1])/max(norm(rx[-1]),1.e-30),gram_defect=g,absolute_valid=False))
        for name,point,ax,ay,v in (('entry',P[0],en['grid_x'],en['grid_y'],inp),('exit',P[-1],x,y,u)):
            cs,cr,co,A,G=close(F,ax,ay,point[:2],point[4],v,h)
            leak=A@cs
            stem=side+'_'+name
            for h0,n0a in [('source',cs),('receive',cr),('remove_source',co),('overlap',A),('leakage',leak)]:complex0[stem+'_'+h0]=n0a
            j=0 if name=='entry'else -1
            for level in (24,28,32):
                R=refs[level][base+'receiver_suffix'][j]
                path=(meta['start_um']+point[2]+meta['receiver_length_um']-point[3])*.001
                out=R@cr;clean=R@co
                planes.append(dict(**identifier,plane=name,side=side,level=level,dx_um=point[0],dy_um=point[1],yaw_deg=point[4],
                  local_native_readout_db=db(qpow(rx[j])),local_sem_readout_db=db(qpow(cr)),isolated_source_reprojection_db=db(qpow(leak)),
                  local_sem_deflated_db=db(qpow(co)),deflation_shift_db=db(qpow(co)/qpow(cr))if qpow(cr)else None,
                  overlap_operator_norm=norm(A,2),source_gram_error=G[0],receive_gram_error=G[1],deflated_gram_error=G[2],
                  power_path_mm=path,projection_plus_suffix_db=db(qpow(out)*10**(-.0005*path)),
                  deflated_plus_suffix_db=db(qpow(clean)*10**(-.0005*path)),deflation_amplitude_change=norm(cr-co),absolute_valid=False))
                complex0[stem+f'_suffix_{level}']=out;complex0[stem+f'_suffix_deflated_{level}']=clean
        series[side+'_monitor']=m;series[side+'_receiver']=rx;series[side+'_source']=a;series[side+'_window']=m[:,2]*factor
    assert np.array_equal(series['live_monitor'][:,0],series['blank_monitor'][:,0])
    a=mag(series['live_receiver']);b=mag(series['blank_receiver']);result=stat((a,b),z)
    series['z_um']=z
    points=intersection(data(src),meta['start_um']+z)
    series['actual_plane']=points;gap=norm(points[:,:2],axis=1);cross=np.flatnonzero(np.diff(np.signbit(points[:,0])))
    assert len(cross)==2
    keys=np.unique(np.r_[0,cross,np.argmax(a),np.argmax(b),np.argmin(gap),len(z)-1])
    for j in keys:
        group=abs(z-z[j])<=25.0001
        floor=max(max(b[group]),np.ptp(a[group]))
        rows.append(dict(**identifier,z_um=z[j],dx_um=points[j,0],dy_um=points[j,1],angle_deg=points[j,4],
            receiver_s_um=points[j,3],center_gap_um=gap[j],active_db=db(a[j]),blank_db=db(b[j]),local_floor_db=db(floor),
            local_margin_db=db(a[j]/floor)if floor else None,absolute_valid=False))
    matched=all(r['material_pass']and r['normalization_pass']and r['seam_pass']for r in materials)
    report=dict(**identifier,**result,metadata_pass=matched,entry_three_mode_power=q0,entry_odd_fraction=meta['input_odd_fraction'],
       source_sha=meta['source_sha'],receiver_sha=meta['receiver_sha'],chord_error_um=meta['peak_chord_error_um'],
       conditional_status='PARTIALLY_VALIDATED'if matched and result['pass_both']else'UNRESOLVED',absolute_status='UNRESOLVED',absolute_valid=False)
    cwrite('pair.csv',[report]);cwrite('stations.csv',rows);cwrite('readout.csv',numeric);cwrite('overlap.csv',planes);cwrite('material.csv',materials)
    np.savez_compressed('profiles.npz',**series);np.savez_compressed('projections.npz',**complex0)
    cwrite('sources.csv',manifest(files))
    items=[]
    for n in ('pair.csv','stations.csv','readout.csv','overlap.csv','material.csv','profiles.npz','projections.npz'):
        items.append(dict(board='O2',section='real_structure',kind=f'arc_pair_{src}_{tier}_'+n.split('.')[0],name=n,units='um, degrees, relative power, dB, complex amplitudes',
           scope='4.5 mm native straight-source and curved-receiver local test, actual isolated projected launch',
           tier='native_local_with_matched_blank_and_scalar_history',status=report['conditional_status'],
           notes='Only paired local numerators are native. Readout with a reconstructed suffix, launch and overlap correction remain scalar model diagnostics.'))
    jwrite('catalog_items.json',items)
    jwrite('checks.json',dict(**report,absolute_reference='Source prefix excitation. Three-mode launch retained without renormalizing that physical component to unity.',
        physical_omissions='Full vector polarization, non-guided input residual, other nearby guides and true end-to-end propagation.',
        overlap_test='Project onto an isolated tilted SEM receive aperture on the measured output field. Orthogonalize it against the three actual local source templates, then compare to the unmodified projection. No blank subtraction.'))
    print(report,flush=True)
if __name__=='__main__':observe(int(sys.argv[1]),sys.argv[2])
