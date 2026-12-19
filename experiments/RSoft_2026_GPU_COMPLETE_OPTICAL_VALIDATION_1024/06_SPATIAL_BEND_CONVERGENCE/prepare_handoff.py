"""Controlled transfer between the independent propagation code and RSoft.
No new propagation runs here. Use only full complex incident fields already verified by phase_worker.
"""
from bpm_plan import *
from verify_migration import pb
D=P/'handoff';D.mkdir(exist_ok=True)
pb.BASIS=BASIS
def save_launch(rid,rotate):
    d=P/'phase'/str(rid)
    result=jread(d/'results.json')
    raw=jread(d/'input.json')
    assert sha(d/'matched_fields.npz')==result['fields_sha256']
    z=np.load(d/'matched_fields.npz');x=z['x_um'];dx=x[1]-x[0]
    modes=z['basis'];waves=z['last_bend_input']
    q=np.vdot(modes[2],waves)
    phase=result['phase_change_applied_deg'] if rotate else 0.
    field=waves+(np.exp(1j*np.deg2rad(phase))-1)*q*modes[2]
    norm=np.vdot(field,field).real
    assert abs(norm-result['incident_power'])<1.e-10
    field=field/dx/math.sqrt(norm)
    op='rot' if rotate else 'raw'
    f=D/(str(rid)+'_'+op+'.dat')
    if not f.exists():
        with f.open('wt',encoding='ascii',newline='\n') as h:
            h.write('/rn,a,b/nx0/ls1\n/r,qa,qb\n')
            h.write(f'{len(x)} {x[0]} {x[-1]} 0 OUTPUT_AMP_PHASE_3D Wavelength=1.31\n')
            h.write(f'{len(x)} {x[0]} {x[-1]}\n')
            np.savetxt(h,np.stack([abs(field.T),np.angle(field.T,deg=True)],axis=2).reshape(len(x),-1),fmt='%.12e')
    xx,yy,test,_=pb.read_field(f)
    assert np.array_equal(x,xx) and np.array_equal(x,yy) and np.linalg.norm(test-field)<1e-9
    pr,area,dev=pb.ortho_projector(tuple(x),tuple(x))
    amplitudes=pr@field.ravel();power=abs(amplitudes)**2
    fft_coefs=modes.reshape(3,-1)@field.ravel()*dx
    assert min(power[0],power[2])>.005 and power[1]<1.e-15
    seq=jread(S/raw['fft_folder']/'input.json')['sequence']
    final=seq[len(seq)//2+1:]+[[100.,0.,0.]]
    values=result['corrected_hypothesis'] if rotate else result['nominal']
    meta=dict(trial=op,nominal_id=result['id'],source_rid=rid,source_phase_shift_deg=phase,source_sha256=result['fields_sha256'],
        incident_sha256=sha(f),build_error=float(np.linalg.norm(test-field)),raw_fft_input_window=norm,
        target_oddY=power[2],target_phase_y_deg=float(np.angle(amplitudes[2]/amplitudes[0],deg=True)),expected_fund=power[0],
        fft_input_oddY=float(abs(fft_coefs[2])**2),fft_input_fund=float(abs(fft_coefs[0])**2),
        fft_exit_fund=values['fund'],fft_exit_guided=values['guided'],fft_exit_window=values['window'],output_lead_um=100.)
    return f,final,meta
def make():
    cases=[];audit=[]
    for rid,extra in [(209,'U'),(421,'X')]:
        for rotate in [False,True]:
            path,seq,g=save_launch(rid,rotate)
            audit.append(g)
            for t in ['M','F',extra]:
                stamp=f'h{rid}_'+g['trial'];pri=(20.9 if t=='F' else 24.12 if t=='M' else 28.5)
                for ref in [True,False]:
                    name=stamp+('_A' if ref else '_D')
                    raw=sj.job(name,seq,t,ref=ref,options=dict(CC[t],lead=0))
                    assert raw['design'].count('launch_file = basis0.dat')==1
                    raw['design']=raw['design'].replace('launch_file = basis0.dat','launch_file = incident.dat')
                    # No artificial entry propagation before the last bend. Terminal probe
                    # offset is the explicitly appended 100 um straight, preceding code.
                    item=normal_case(P,'handoff',name,t,seq,pri+(0 if ref else .01)+(.1 if rotate else 0),as_ref=ref,
                        refid=None if ref else previous,details=g,raw=raw,addfiles={'incident.dat':path})
                    if ref:previous=item['id']
                    item.update(group='handoff',limit=2)
                    cases.append(item)
    cwrite(D/'launches.csv',audit)
    archive_panel(P,'54_full_handoff',cases)
    f=P/'54_full_handoff.pending.jsonl'
    if f.exists() and '--activate' in sys.argv:f.replace(P/'54_full_handoff.queue.jsonl')
if __name__=='__main__':make()
