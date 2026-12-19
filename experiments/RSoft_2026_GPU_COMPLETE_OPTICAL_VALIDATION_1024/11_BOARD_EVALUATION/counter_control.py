"""Two-port interpretation of a four-end pair. No conversion to nominal absolute receiver."""
from board_base import *
from history_xt import table,mag,cp
from sem_kernel import evaluate,derive
from reverse_maps import D
import numpy as np
from scipy.integrate import quad
from collections import defaultdict
REV=JOB/'reverse'
KERNEL=NEW/'04_INTERLAYER_COUPLING/sem_board/counter_kernel_only.csv'
def integral(a,L):
    return np.expm1(a*L)/a
def response(a,L,edge):
    if not edge:return integral(a,L)
    assert 2*edge<L
    q=np.pi/edge
    # Integration by parts avoids subtracting O(1) terms for smooth end caps.
    return (q*q/(2*a*(a*a+q*q)))*(np.exp(a*L)*(1+np.exp(-a*edge))-1-np.exp(a*edge))
def check_response():
    errs=[]
    for b in (7.19,7.21):
        for edge in (0.,.1,1.,5.,12.5):
            L=31.
            def fn(t):
                w=.5-.5*np.cos(np.pi*min(t,L-t)/edge) if edge and min(t,L-t)<edge else 1.
                return w*np.exp((2j*b-1.15129e-6)*t)
            x=response(np.array([2j*b-1.15129e-6]),L,edge)[0]
            y=quad(lambda t:float(fn(t).real),0,L,points=[edge,L-edge],limit=400,epsabs=1.e-11)[0]
            z=quad(lambda t:float(fn(t).imag),0,L,points=[edge,L-edge],limit=400,epsabs=1.e-11)[0]
            errs.append(abs(x-(y+1j*z)))
    assert max(errs)<1.e-10
    return max(errs)
def run():
    files=[Path(__file__),HERE/'reverse_maps.py',HERE/'sem_kernel.py',HERE/'history_xt.py',KERNEL,
       REV/'port_transfer.npz',REV/'reverse_predictions.csv',JOB/'sections/outside_domain.csv']
    sem={int(x['source']):x for x in cread(KERNEL)}
    ev={int(r['source']):r for r in cread(JOB/'sections/outside_domain.csv') if r['sense']=='counter'}
    hist={(r['level'],int(r['source'])):r for r in cread(REV/'reverse_predictions.csv')}
    G=table(REV/'port_transfer.npz')
    transfer=[];stress=[];check=[];archive={}
    for dim in (24,28,32):
        fs=JOB/f'states{dim}/states.npz';files.append(fs)
        st=table(fs);B=st['carrier_um_inv'].item()
        for k,lvl in enumerate(st['levels']):
            matrices={}
            for i,r in ev.items():
                j=int(r['receiver']);H=hist[lvl,i]
                L=float(r['length_um'])
                assert i+j==783 and L==5750.
                forward=G[f'{lvl}_{i}_through'];f=forward[:,0];R=G[f'{lvl}_{j}_reverse']
                T,beta=derive(sem[i]);m=sem[i]
                assert all(abs(float(m[key])-float(r[key]))<1.e-6 for key in ('dx_um','dy_um','length_um'))
                b=st['beta_envelope_um_inv'][k]
                path=float(H['path_mm'])
                att=10**(-.005*path/20.)
                key=dict(board='O2',source=i,other=j,level=lvl,section_um=L,dx_um=r['dx_um'],dy_um=r['dy_um'],
                    actual_section_sense='counter',absolute_native=False,nominal_output_valid=False)
                row,Y,W=evaluate(r,T,b,f,R,att,1.+0.j)
                incoming=R@T@np.diag(np.exp(1.j*L*b))@forward*1j*att
                assert np.linalg.norm(incoming[:,0]-Y)<1.e-9*max(np.linalg.norm(Y),1.e-16)
                matrices[i]=incoming
                archive[f'{lvl}_in{i}_to_in{j}']=incoming
                transfer.append(dict(**key,reference=f'IN_{i}_to_IN_{j}',path_mm=path,pre_odd_fraction=row['pre_odd_frac'],
                     section_0_db=row['pure_0_section_db'],section_odd_db=row['pure_odd_axis_section_db'],
                     local_mixed_db=row['local_db'],back_to_input_guided_db=row['rx_guided_db'],back_to_input_0_db=row['rx_fund_db'],
                     back_to_input_odd_only_db=row['rx_from_incident_odd_db'],
                     legacy_mixed_db=H['mixed_back_to_input_guided_db'],
                     kernel_change_db=row['rx_guided_db']-float(H['mixed_back_to_input_guided_db']),
                     alternative_Y_phase_low_db=row['rx_phaseY_min_db'],alternative_Y_phase_high_db=row['rx_phaseY_max_db'],
                     theory='forward leak, in-to-in scalar guided projection only'))
                # Counterfactual first-order abrupt longitudinal truncation tests.
                # The forward kernel scale is imposed by hypothesis on the opposite direction.
                # Smooth end caps change the Fourier tail. These are not port estimates.
                a,c,d,e=[float(m[t+'_um_inv']) for t in ('k0','kxx','kxy','kyy')]
                K=np.array([[a,0.,0.],[0.,c,d],[0.,d,e]])
                ind=np.flatnonzero(st['suffix_keys']==r['suffix_key'])[0]
                M=st['post_transfer'][ind,k]
                length=float(r['source_entry_mm'])+float(r['receiver_suffix_mm'])
                loss0=10**(-.005*length/20.)
                for edge in (0.,.1,1.,10.,100.,500.):
                    for perturb in (0.,-.05,.05,-.25,.25):
                        Le=L+perturb
                        phase=2j*beta-np.log(10)*.005/10000
                        val=response(phase,Le,edge)
                        # Same-family polarization components only. Receiver axis X reverses.
                        y=1j*D@K@(val*f)
                        u=M@y*loss0
                        stress.append(dict(**key,reference=f'IN_{i}_toward_OUT_{j}',test='hypothetical_first_Born_Fourier_window',
                          edge_ramp_um=edge,length_perturbation_um=perturb,
                          delta_beta_0_inv_um=2*beta[0],delta_beta_odd_inv_um=2*beta[1],
                          period_odd_um=np.pi/beta[1],window_0_um=abs(val[0]),window_odd_um=abs(val[1]),
                          curvature_ignored=True,nominal_measurement_db=None,
                          odd_longitudinal_ratio_db=db(abs(val[1]/Le)**2),
                          toy_straight_mixed_db=db(mag(y)),toy_tail_guided_db=db(mag(u)),
                          physical_bound=False,may_be_roundoff_limited=bool(abs(val[1])<1.e-10)))
            dy=np.linalg.norm(matrices[396]-D@matrices[387].T@D)/np.linalg.norm(matrices[387])
            assert dy<1.e-7
            check.append(dict(level=lvl,relative_operator_reciprocity=dy,fundamental_reciprocity_db=abs(
                db(abs(matrices[396][0,0])**2)-db(abs(matrices[387][0,0])**2))))
    cwrite('wrong_terminal.csv',transfer);cwrite('longitudinal_controls.csv',stress)
    cwrite('reciprocity.csv',check);cwrite('sources.csv',manifest(files))
    np.savez_compressed('operators.npz',**archive)
    jwrite('checks.json',dict(levels=6,rows=len(transfer),envelope_tests=len(stress),
      max_reciprocity=max(r['relative_operator_reciprocity'] for r in check),
      max_integral_test_error_um=check_response(),full_native_receiver_valid=False,
      reference='only IN-to-IN model is a phase matched straight section',
      opposite_direction='unvalidated Fourier window sensitivity only, assumed coupling scale, no measured scattering, no bound'))
if __name__=='__main__':run()
