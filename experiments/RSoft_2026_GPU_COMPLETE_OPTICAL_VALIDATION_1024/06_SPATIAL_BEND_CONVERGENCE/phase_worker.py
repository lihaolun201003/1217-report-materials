"""Single-thread controlled intervention on the actual mixed incoming field at the second bend.
Scheduled NUM job. The archived independent F solve is reproduced before any inference.
"""
from pathlib import Path
import os,sys,json,math
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
sys.dont_write_bytecode=True
from prepare_migration import S,P,R,V,sha
sys.path.insert(0,str(V/'scripts'));sys.path.insert(0,str(R/'17_AUTOMATION'))
from field import Config,basis
from scipy import fft
import numpy as np
from record import save,load,table
from verify_migration import readmon

def run():
    d=Path.cwd()
    assert d.is_relative_to(P/'phase')
    plan=load(d/'input.json')
    assert sha(V/'scripts/field.py')==plan['field_source_sha256']
    raw=S/plan['fft_folder'];beam=S/plan['beam_folder']
    for f,h in plan['originals'].items():assert sha(S/f)==h
    a=load(raw/'input.json');b=load(raw/'result.json')
    arch=np.load(raw/'trace.npz')
    assert arch['trace'].shape[1]==12 and sha(raw/'trace.npz')==b['trace_sha256']
    cfg=Config(**a['options'])
    assert cfg.law=='metric' and cfg.ds==.5 and cfg.dx==.25
    seq=a['sequence']
    assert len(seq)%2==1
    i=len(seq)//2
    assert seq[i][1:]==[0.,0.] and all(abs(z[1])<1e-12 for z in seq)
    x,n2,modes,kin,absorb,meta=basis(cfg)
    assert np.array_equal(arch['x_um'],x)
    k=2*math.pi/cfg.wave
    B=k*cfg.no
    cache={}
    def propagate(f,segments):
        f=np.array(f,dtype=np.complex128,copy=True)
        for L,kx,ky in segments:
            g=kx*x[None,:]+ky*x[:,None]
            pot=(k*k*(n2*(1-g)**2-cfg.no**2)+(kx*kx+ky*ky)*.25)/(2*B)
            cnt=int(L/cfg.ds)
            for ds,N in [(cfg.ds,cnt),(L-cnt*cfg.ds,1)]:
                if ds<1.e-10 or N<=0:continue
                half=np.exp((1j*pot-absorb)*(ds/2))
                both=half**2
                if ds not in cache:cache[ds]=np.exp(1j*kin*ds)
                free=cache[ds]
                f*=half
                for rep in range(N):
                    f=fft.fft2(f,overwrite_x=True,workers=1)
                    f*=free
                    f=fft.ifft2(f,overwrite_x=True,workers=1)
                    f*=half if rep==N-1 else both
        return f
    def project(q):return modes.reshape(3,-1)@q.ravel()
    def power(q):return np.vdot(q,q).real
    def phase(q):
        a=project(q)
        assert min(abs(a[0]),abs(a[2]))>1e-3 and abs(a[1])<1e-8
        return np.angle(a[2]/a[0],deg=True)
    def wrap(x):return (x+180)%360-180
    lead=[cfg.lead,0.,0.]
    first=propagate(modes[0],[lead,*seq[:i]])
    incident=propagate(first,[seq[i]])
    amps=project(incident)
    odd=amps[2]*modes[2];fund=amps[0]*modes[0]
    residue=incident-fund-odd
    initial_power=power(incident)
    assert abs(initial_power-power(fund)-power(odd)-power(residue))<1e-12
    tail=[*seq[i+1:],lead]
    propagated_fund=propagate(fund,tail)
    propagated_odd=propagate(odd,tail)
    propagated_residue=propagate(residue,tail)
    base=propagated_fund+propagated_residue
    pert=propagated_odd
    replay=base+pert
    e=np.linalg.norm(replay-arch['field'])/np.linalg.norm(arch['field'])
    assert e<1.e-8,e
    np.savez_compressed('matched_fields.npz',x_um=x,basis=modes,straight_input=first,last_bend_input=incident,
        residual_input=residue,pure_fund_output=propagated_fund,pure_odd_output=pert,residual_output=propagated_residue,
        recombined_output=replay)
    s0=sum(r[0] for r in seq[:i])+cfg.lead;s1=s0+seq[i][0]
    monitor=readmon(beam/'out.mon')
    j0,j1=np.searchsorted(monitor[:,0],[s0,s1])
    phase_deg=np.rad2deg(np.unwrap(np.deg2rad(monitor[j0:j1+1,7]-monitor[j0:j1+1,5])))
    assert np.min(monitor[j0:j1+1,4])>1e-5
    slope,intercept=np.polyfit(monitor[j0:j1+1,0]-s0,phase_deg,1)
    assert -.99<slope<-.8
    # Align the two sampled phases to analytic boundary z using the fitted straight-run slope only.
    def native_phi(j,s):return wrap(monitor[j,7]-monitor[j,5]+slope*(s-monitor[j,0]))
    ini=native_phi(j0,s0);end=native_phi(j1,s1)
    phase0=phase(first);phase1=phase(incident)
    delta=wrap((end-ini)-(phase1-phase0))
    ref=b['reference']
    aa=project(base);bb=project(pert)
    cross=np.vdot(base,pert)
    norm0=power(base)+power(pert)
    def model(deg):
        z=np.exp(1j*np.deg2rad(deg));m=aa+bb*z
        values=abs(m)**2
        w=norm0+2*(z*cross).real
        assert values.sum()<=w+1e-9 and w<=initial_power+1e-9
        return dict(phase_shift_deg=deg,fund_db=-10*math.log10(values[0]/ref['fund']),
           guided_db=-10*math.log10(values.sum()/ref['guided']),window_db=-10*math.log10(w/ref['window']),
           fund=values[0],odd_y=values[2],guided=values.sum(),window=w)
    nominal=model(0.)
    predicted=model(delta)
    # A second independent replay directly advances the rotated mixed incident field.
    check=propagate(incident+(np.exp(1j*np.deg2rad(delta))-1)*odd,tail)
    corr=np.linalg.norm(check-base-pert*np.exp(1j*np.deg2rad(delta)))/np.linalg.norm(check)
    assert corr<1e-8
    assert max(abs(nominal[k]-b[k]) for k in ('fund_db','guided_db','window_db'))<1.e-8
    scan=[model(v) for v in range(-180,181)]
    table(d/'phase_response.csv',scan)
    summary=dict(id=a['id'],task=plan['task'],s0_um=s0,s1_um=s1,straight_length_um=s1-s0,phase_change_applied_deg=delta,
        beam_tier=plan['beam_tier'],fitted_native_slope_deg_per_um=slope,
        fit_max_abs_residual_deg=np.max(abs(phase_deg-intercept-slope*(monitor[j0:j1+1,0]-s0))),
        native_entry_deg=ini,native_exit_deg=end,fft_entry_deg=phase0,fft_exit_deg=phase1,
        sample_entry_um=monitor[j0,0],sample_exit_um=monitor[j1,0],
        incident_power=initial_power,incident_fund=power(fund),incident_odd=power(odd),incident_residual=power(residue),
        full_field_relative_replay_error=e,phase_rotated_relative_replay_error=corr,
        nominal=nominal,corrected_hypothesis=predicted,outputs={})
    for key in ('fund_db','guided_db','window_db'):
        native=plan['beam_loss'][key]
        diff=nominal[key]-native;d2=predicted[key]-native
        summary['outputs'][key]=dict(BeamPROP_2020=native,FFT_F=nominal[key],FFT_F_rotated=predicted[key],
          original_gap=diff,rotated_gap=d2,abs_gap_reduction_fraction=1-abs(d2/diff) if abs(diff)>1e-10 else None,
          min_sweep=min(a[key] for a in scan),max_sweep=max(a[key] for a in scan))
    summary.update(fields_sha256=sha(d/'matched_fields.npz'),response_sha256=sha(d/'phase_response.csv'),source_sha256=sha(Path(__file__)))
    save(d/'results.json',summary)
    print('passed complex replay',e,corr,'applied phase deg',delta)
if __name__=='__main__':run()
