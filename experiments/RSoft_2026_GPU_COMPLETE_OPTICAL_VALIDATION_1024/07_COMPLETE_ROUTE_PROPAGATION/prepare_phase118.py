"""Short terminal-section replay of the real 118 modal history.
Each input derives from the archived complex monitor coefficients at the same physical plane.
The radiative remainder is omitted and tabulated. No independent propagation is run here.
"""
from pathlib import Path
import sys
B=Path(__file__).resolve().parent;P=B.parent/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(P))
from bpm_plan import *
from verify_migration import readmon,pb
D=B/'phase118';D.mkdir(exist_ok=True)
pb.BASIS=BASIS
def at_plane(case,cut):
    d=S/case['path']
    assert sha(d/'out.mon')==case['monitor_sha256'] and sha(d/'out.fld')==case['field_sha256']
    f=readmon(d/'out.mon')
    j=int(np.searchsorted(f[:,0],cut))
    u=f[j];assert round(u[0],4)==cut and u[4]>.01
    fund=float(u[1]);oddx=float(u[3]);oddy=float(u[4]);guide=fund+oddx+oddy
    phase=lambda w:float((w+180)%360-180)
    x,y,field,z=pb.read_field(d/'out.fld')
    pr,area,dev=pb.ortho_projector(tuple(x),tuple(y))
    amp=pr@field.ravel();endphi=float(np.angle(amp[2]/amp[0],deg=True))
    err=phase(endphi-(f[-1,7]-f[-1,5]))
    assert abs(err)<.05
    return dict(tier=case['tier'][-1],source=str(d),monitor_sha256=case['monitor_sha256'],field_sha256=case['field_sha256'],
        z_um=cut,window=float(u[2]),fund=fund,oddX=oddx,oddY=oddy,guided=guide,omitted_window=float(u[2]-guide),
        relative_phase_x_deg=phase(u[6]-u[5]),relative_phase_y_deg=phase(u[7]-u[5]),end_phase_error_deg=err,
        final_fund=float(f[-1,1]),final_oddX=float(f[-1,3]),final_oddY=float(f[-1,4]),final_window=float(f[-1,2]),
        final_guided=float(f[-1,1]+f[-1,3]+f[-1,4]),final_z_um=float(f[-1,0]))
def synth(power,phase,key):
    c0,c1,c2=[pb.read_field(BASIS/b) for b in BFILES]
    x,y=c0[:2];area=(x[1]-x[0])*(y[1]-y[0])
    xphase=power['relative_phase_x_deg'];yphase=phase['relative_phase_y_deg']
    amplitudes=np.sqrt([power['fund'],power['oddX'],power['oddY']])*np.exp(1j*np.deg2rad([0,xphase,yphase]))
    wave=sum(a*b[2] for a,b in zip(amplitudes,[c0,c1,c2]))
    wave/=math.sqrt(np.vdot(wave,wave).real*area)
    path=D/('modal_'+key+'.dat')
    if not path.exists():
        with path.open('wt',encoding='ascii',newline='\n') as f:
            f.write('/rn,a,b/nx0/ls1\n/r,qa,qb\n')
            f.write(f'{len(x)} {x[0]} {x[-1]} 0 OUTPUT_AMP_PHASE_3D Wavelength=1.31\n')
            f.write(f'{len(y)} {y[0]} {y[-1]}\n')
            np.savetxt(f,np.stack([abs(wave.T),np.angle(wave.T,deg=True)],axis=2).reshape(len(x),-1),fmt='%.12e')
    _,_,test,_=pb.read_field(path)
    assert np.linalg.norm(test-wave)<1.e-10
    projector,_,_=pb.ortho_projector(tuple(x),tuple(y));a=projector@test.ravel()
    assert abs(np.angle(a[2]/a[0],deg=True)-yphase)<1.e-7
    return path,dict(amplitude_source=power['tier'],phase_source=phase['tier'],target_oddY=float(abs(a[2])**2),
        target_phase_y_deg=yphase,expected_fund=float(abs(a[0])**2),cut_um=power['z_um'],relative_x_deg=xphase,
        build_error=float(np.linalg.norm(test-wave)),incident_sha256=sha(path))
def make():
    route=jread(B/'jobs/whole_Z1778_118_M/case.json')
    seq=route['sequence'];assert len(seq)==9 and seq[5][1:]==[0.,0.]
    edge=100+sum(z for z,_,_ in seq[:6]);cut=math.floor(edge-100)
    lead=edge-cut
    suffix=[v[:] for v in seq[6:]]
    suffix[-1][0]+=100-lead
    assert abs(sum(x[0] for x in suffix)+2*lead+cut-route['settings']['length_um'])<1.e-9
    obs={r['tier'][-1]:at_plane(r,cut) for r in cread(NR/'supplement/monitor_pairs.csv') if r['id']=='LZ1778_118'}
    assert set(obs)==set('MU')
    cwrite(D/'historical_input_states.csv',obs.values())
    jwrite(D/'station.json',dict(edge_um=edge,source_um=cut,lead_um=lead,remaining_sequence=suffix,route_sha=route['details']['route_sha256']))
    specs=[];sources=[]
    for k in ['MM','MU','UU','UM']:
        path,meta=synth(obs[k[0]],obs[k[1]],k)
        sources.append(dict(id=k,**meta))
        for t in 'MU':
            priority={'MM':18.45,'MU':18.55,'UU':19.8,'UM':20.15}[k]+(.35 if t=='U' else 0)
            for ref in [True,False]:
                name='r118_'+k+('_A' if ref else '_D')
                raw=sj.job(name,suffix,t,ref=ref,options=dict(CC[t],lead=lead))
                assert raw['design'].count('launch_file = basis0.dat')==1
                raw['design']=raw['design'].replace('launch_file = basis0.dat','launch_file = incident.dat')
                item=normal_case(B,'tail',name,t,suffix,priority+(.015 if not ref else 0),as_ref=ref,
                   refid=None if ref else rid,details=dict(board='Z1778',route_id=118,trial=k,**meta),
                   raw=raw,addfiles={'incident.dat':path})
                if ref:rid=item['id']
                item.update(group='tail118',limit=2)
                specs.append(item)
    cwrite(D/'mixed_mode_fields.csv',sources)
    archive_panel(B,'52_tail118',specs)
    src=B/'52_tail118.pending.jsonl'
    if src.exists() and '--activate' in sys.argv:src.replace(B/'52_tail118.queue.jsonl')
if __name__=='__main__':make()
