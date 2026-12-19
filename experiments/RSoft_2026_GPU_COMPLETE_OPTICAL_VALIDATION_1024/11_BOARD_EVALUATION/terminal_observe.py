"""Separate forward energy arriving at a passive input from any unmeasured transfer to its output."""
from terminal_setup import *
from paired_control import verify,read_monitor,read_field
from native_projection import basis_files
from control_post import mag,stat
def register_readout(name,levels):
    rows=[]
    for src,tier in levels:
        rows.append((ident(src,tier,'observe'),'terminal_observe.py',[str(src),tier],
          ['checks.json','pair.csv','stations.csv','overlap.csv','material.csv','profiles.npz','projections.npz','catalog_items.json','sources.csv'],
          dict(lane='post',ram=835,priority=8.42,deps=['board_'+ident(src,tier,side)for side in ['live','blank']]+[f'board_terminal_history_{n}'for n in [24,28,32]])))
    return feed(name,rows)
def evaluate(src,tier):
    def path(stage):return folder(src,tier,stage)
    setup=path('setup');meta=jread(setup/'meta.json');h=meta['grid_um'];p=table(setup/'geometry.npz');q=table(setup/'launch.npz')
    rec=record(src);L=rec['half_um']*2.;q0=meta['input_power'];assert abs(q0-qpow(q['input_state']))<1.e-8
    F=Full(table(MODE));files=[Path(__file__),HERE/'terminal_pair.py',HERE/'terminal_setup.py',HERE/'local_axes.py',HERE/'angular_geometry.py',
      HERE/'native_projection.py',HERE/'control_post.py',HERE/'paired_control.py',HERE/'mixed530.py',HERE/'board_base.py',HERE/'flux_fields.py',MODE,
      SEM/'spectral.py',GE/f'pair{src}.json',*(setup/n for n in ['launch.npz','incident.fld','geometry.npz','geometry.csv','meta.json','checks.json','task.json']),
      *(BASIS/name for name in BFILES)]
    aux={};key=f's{src}_'
    for n in (24,28,32):
        other=JOB/f'terminal_history_{n}';aux[n]=table(other/'states.npz');files.extend([other/'task.json',other/'states.npz',other/'checkpoints.csv'])
        assert abs(aux[n][key+'t_um'][-1]-p['t'][-1])<1.e-6
    lead=dict(board=meta['board'],source=src,receiver=meta['receiver'],terminal='IN',tier=tier,chart=meta['chart'],grid_um=h,dz_um=meta['dz_um'],
       aperture_pad_um=meta['pad_um'],chord_um=meta['step_um'],pade_denominator=meta['pade'],nominal_angle_deg=meta['nominal_angle'],
       acute_angle_deg=meta['common_angle'],source_start_um=meta['source_start_um'],source_end_um=meta['source_end_um'],
       receiver_start_um=meta['receiver_start_um'],receiver_end_um=meta['receiver_end_um'])
    fields={};raw={};planes=[];check=[];records=[]
    for side in ('live','blank'):
        d=path(side);idx=path('idx_'+side);verify(d,['out.mon','out.fld']);verify(idx,['out.ipf'])
        for j in (idx,d):
            assert sha(j/'design.ind')==meta[side+'_sha'] and sha(j/'incident.fld')==meta['incident_sha']
            files.extend(j/k for k in ['design.ind','incident.fld','task.json'])
        files.extend([idx/'out.ipf',d/'out.mon',d/'out.fld'])
        X,Y,I,Z=read_field(idx/'out.ipf');assert abs(meta['mid_z_um']-Z)<.005
        K=rec['sequence'][0][1:]
        def center(point,n):
            j=np.argmin(abs(X-point[0]));i=np.argmin(abs(Y-point[1]))
            expected=n-1.503*(K[0]*X[j]+K[1]*Y[i])
            measured=float(np.real(I[i,j]));return measured,expected
        n0,x0=center(meta['mid_source_xy_um'],1.5065);n1,x1=center(meta['mid_passive_xy_um'],1.5065 if side=='live'else 1.5)
        materr=max(abs(n0-x0),abs(n1-x1))
        x,y,u,z1=read_field(d/'out.fld');m=read_monitor(d/'out.mon',14);z=m[:,0]
        assert abs(z1-L)<.05 and abs(z[-1]-L)<.05 and abs(z[0])<.001
        assert np.array_equal(x,X)and np.array_equal(y,Y)
        dx=max(max(abs(x-q['grid_x'])),max(abs(y-q['grid_y'])))if len(x)==len(q['grid_x']) and len(y)==len(q['grid_y'])else None
        factor=q0/m[0,2]
        rx=np.sqrt(m[:,8:11]*factor)*np.exp(1j*np.deg2rad(m[:,11:14]))
        tx=np.sqrt(m[:,[1,3,4]]*factor)*np.exp(1j*np.deg2rad(m[:,5:8]))
        ratio=qpow(u)*h*h/(factor*m[-1,2])
        assert ratio>0
        power0=qpow(tx[0])/q0
        check.append(dict(**lead,side=side,index_slice_um=Z,n_source_measured=n0,n_source_expected=x0,n_receiver_measured=n1,n_receiver_expected=x1,
           material_max_error=materr,material_pass=materr<2.e-5,coordinate_shift_um=dx,incident_sha=meta['incident_sha'],
           launch_three_mode_power=q0,monitor_input_window=m[0,2],monitor_factor_to_prefix=factor,monitor_input_projected_fraction=power0,
           launch_pass=bool(dx is not None and dx<.001 and .99<power0<1.01),
           field_normalization_delta_db=db(ratio),normalization_pass=abs(db(ratio))<.005,
           output_window=m[-1,2]*factor,output_source_three=qpow(tx[-1]),output_receiver_three=qpow(rx[-1]),
           output_window_residual=m[-1,2]*factor-qpow(tx[-1])-qpow(rx[-1]),absolute_valid=False))
        for name,j,ax,ay,w in [('entry',0,q['grid_x'],q['grid_y'],q['initial_field']),('exit',-1,x,y,u)]:
            S,R,T,A,err=bases(F,ax,ay,p,j,h);cs,cr,co=[M.conj()@w.ravel()*h*h for M in (S,R,T)]
            leak=A@cs;code=side+'_'+name+'_'
            for label,v in [('source',cs),('receive',cr),('deflated',co),('overlap',A),('leakage',leak)]:fields[code+label]=v
            path_mm=(p['s'][j]+p['t'][j])*.001
            for n in (24,28,32):
                tail=aux[n][key+'to_other_input'][j]
                end=tail@cr;clean=tail@co;fields[code+f'input_{n}']=end;fields[code+f'deflated_input_{n}']=clean
                planes.append(dict(**lead,side=side,plane=name,level=n,station_um=p['z'][j],gap_um=norm(p['Q'][j]-p['P'][j]),
                   local_native_readout_db=db(qpow(rx[j])),local_sem_readout_db=db(qpow(cr)),isolated_source_reprojection_db=db(qpow(leak)),
                   local_sem_deflated_db=db(qpow(co)),deflation_shift_db=db(qpow(co)/qpow(cr))if qpow(cr)else None,
                   overlap_operator_norm=norm(A,2),source_gram_error=err[0],receive_gram_error=err[1],deflated_gram_error=err[2],
                   source_sem_power=qpow(cs),receive_sem_power=qpow(cr),field_unguided_residual=qpow(w)*h*h-qpow(cs)-qpow(co),
                   power_path_mm=path_mm,projection_plus_suffix_db=db(qpow(end)*10**(-.0005*path_mm)),
                   deflated_plus_suffix_db=db(qpow(clean)*10**(-.0005*path_mm)),deflation_amplitude_change=norm(cr-co),
                   valid_at_nominal_output=False,absolute_valid=False))
            del S,R,T
        raw[side+'_monitor']=m;raw[side+'_receiver']=rx;raw[side+'_source']=tx;raw[side+'_window']=m[:,2]*factor
    assert np.array_equal(raw['live_monitor'][:,0],raw['blank_monitor'][:,0])
    z=raw['live_monitor'][:,0]
    v=mode(rec,z-rec['half_um']);g=norm(v['P']-v['Q'],axis=1)
    a=mag(raw['live_receiver']);b=mag(raw['blank_receiver'])
    local=stat((a,b),z)
    raw.update(z_um=z,gap_um=g,source_um=v['s'],receiver_um=v['t'],source_center=v['P'],receiver_center=v['Q'])
    for j in np.unique(np.r_[0,len(z)-1,np.argmin(g),np.argmax(a),np.argmax(b)]):
        near=abs(z-z[j])<=25.0001
        floor=max(np.max(b[near]),np.ptp(a[near]))
        records.append(dict(**lead,z_um=z[j],source_station_um=v['s'][j],receiver_station_um=v['t'][j],center_gap_um=g[j],
          active_db=db(a[j]),blank_db=db(b[j]),local_floor_db=db(floor),local_margin_db=db(a[j]/floor)if floor else None,absolute_valid=False))
    ok=all(r['material_pass']and r['launch_pass']and r['normalization_pass'] for r in check)
    row=dict(**lead,**local,metadata_pass=ok,entry_three_mode_power=q0,entry_odd_fraction=meta['odd_fraction'],
      source_sha=meta['input_sha'],receiver_sha=meta['passive_sha'],peak_chord_error_um=max(meta['source_chord_error_um'],meta['receiver_chord_error_um']),
      peak_rectangle_error_um=max(meta['source_rectangle_error_um'],meta['receiver_rectangle_error_um']),
      conditional_status='PARTIALLY_VALIDATED'if ok and local['pass_both']else'UNRESOLVED',valid_at_nominal_output=False,absolute_status='UNRESOLVED',absolute_valid=False)
    cwrite('pair.csv',[row]);cwrite('material.csv',check);cwrite('stations.csv',records);cwrite('overlap.csv',planes)
    np.savez_compressed('profiles.npz',**raw);np.savez_compressed('projections.npz',**fields)
    cwrite('sources.csv',manifest(files))
    items=[]
    for f in ('pair.csv','material.csv','stations.csv','overlap.csv','profiles.npz','projections.npz'):
        items.append(dict(board=meta['board'],section='real_structure',kind=f'to_input_{src}_{tier}_'+f.split('.')[0],name=f,
          units='um, degrees, dB, complex amplitudes',scope='Antiparallel contact. Effective forward branch ends at the other input.',
          tier='native_local_with_matched_blank_and_scalar_history',status=row['conditional_status'],
          notes='The passive X and T axes are reversed. SEM projected prefix, overlap and backward suffix are model quantities. No backscatter measurement at nominal OUT.'))
    jwrite('catalog_items.json',items)
    jwrite('checks.json',dict(**row,readout='Local normalized powers keep the isolated input-to-section guided power. Active and inactive second core remain separate.',
        deflation='Reproject raw complex fields using normalized tilted guided modes, with and without orthogonalization against the source modes.',
        limits='One-way scalar BeamPROP. Equal-area section projection. No calibrated vector radiation, physical backscatter, or full-chip transfer.',
        controls='Both material and launch checks, grid variation and local plus whole blank margins remain necessary.'))
    print(row,flush=True)
if __name__=='__main__':evaluate(int(sys.argv[1]),sys.argv[2])
