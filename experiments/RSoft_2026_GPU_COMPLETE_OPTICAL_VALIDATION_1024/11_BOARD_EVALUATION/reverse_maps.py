"""Reverse-terminal control for O2. A forward straight section reaches the neighbour's input."""
from board_base import *
from states import Engine
from coupler import mixer
from history_xt import table,mag,cp
import numpy as np
D=np.diag([1,-1,1])
SC=JOB/'sections'
def run():
    files=[SC/'profiles.json',SC/'outside_domain.csv',JOB/'local_green/counter_kernel_only.csv',
           Path(__file__),HERE/'states.py',HERE/'coupler.py',HERE/'history_xt.py',SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py']
    profiles=jread(SC/'profiles.json')
    events={int(r['source']):r for r in cread(SC/'outside_domain.csv') if r['sense']=='counter'}
    green={int(r['source']):r for r in cread(JOB/'local_green/counter_kernel_only.csv')}
    assert set(green)==set(events)=={387,396}
    arm={};reversed_arm={};keys=set()
    for i,r in events.items():
        assert r['board']=='O2' and int(r['receiver'])==783-i
        arm[i]=r['prefix_key']
        assert uid(profiles[arm[i]])==arm[i]
        rev=[[L,-kx,ky] for L,kx,ky in reversed(profiles[arm[i]])]
        assert abs(sum(x[0] for x in rev)-1000*float(r['source_entry_mm'])-100)<1e-5
        reversed_arm[i]=uid(rev)
        profiles[reversed_arm[i]]=rev
        keys.update([('S',arm[i]),('S',reversed_arm[i])])
    archive={};rows=[];checks=[];ops=[]
    for n in (24,28,32):
        e=Engine(n)
        output,_=e.execute(profiles,keys)
        path=JOB/f'states{n}/states.npz'
        files.append(path)
        state=table(path)
        assert np.array_equal(state['beta_envelope_um_inv'],e.beta)
        ops.extend(e.log.values())
        for k,level in enumerate(state['levels']):
            launch={};reverse={};coeff={};to_other={};paths={}
            for i,r in events.items():
                idx=int(np.where(state['prefix_keys']==arm[i])[0][0])
                launch[i]=output['S',arm[i]][k]
                reverse[i]=output['S',reversed_arm[i]][k]
                coeff[i]=state['incident'][idx,k]
                err=np.linalg.norm(launch[i][:,0]-coeff[i])
                delta=np.linalg.norm(reverse[i]-D@launch[i].T@D)
                assert max(err,delta)<1e-7,(err,delta)
                archive[f'{level}_{i}_through']=launch[i]
                archive[f'{level}_{i}_reverse']=reverse[i]
                checks.append(dict(level=level,guide=i,prefix_mm=r['source_entry_mm'],
                   launch_error=err,reciprocity_error=delta,
                   reverse_norm=np.linalg.norm(reverse[i],2),lead_um=state['lead_um'].item(),
                   longitudinal_law='sqrt' if k else 'paraxial',source_key=arm[i],reverse_key=reversed_arm[i]))
            for i,r in events.items():
                j=int(r['receiver'])
                assert j==783-i
                L=float(r['length_um'])
                assert abs(L-5750)<1e-6
                g=green[i];a,b,c,d=[float(g[t+'_um_inv']) for t in ('k0','kxx','kxy','kyy')]
                K=np.array([[a,0.,0.],[0.,b,c],[0.,c,d]])
                C,T=mixer(K,L)
                phase=np.exp(1j*e.beta[k]*L)
                path_mm=float(events[i]['source_entry_mm'])+L/1000+float(events[j]['source_entry_mm'])
                attenuation=10**(-.005*path_mm/20)
                trans=1j*T@np.diag(phase)
                # D acts on a scalar X-odd lobe only. Both axes at the parallel segment
                # are defined with increasing source arclength when propagating back.
                Y=reverse[j]@trans@launch[i]*attenuation
                to_other[i]=Y
                x=coeff[i];v=trans@x
                assert np.linalg.norm(Y[:,0]-reverse[j]@v*attenuation)<1e-8*max(np.linalg.norm(v),1.e-12)
                prefix=f'{level}_{i}'
                archive[prefix+'_wrong_port']=Y
                archive[prefix+'_green_K']=K
                rows.append(dict(board='O2',source=i,other=j,level=level,nominal_pair=f'{i}->{j}',
                    actual_propagation=f'IN_{i} to IN_{j}',nominal_output_db=None,nominal_output_valid=False,
                    geometry_only_forward_co_directional=True,dx_um=r['dx_um'],dy_um=r['dy_um'],
                    common_length_um=L,source_prefix_mm=events[i]['source_entry_mm'],other_prefix_mm=events[j]['source_entry_mm'],
                    path_mm=path_mm,amplitude_multiplier=attenuation,input_coeff=cp(x),
                    incident_higher_fraction=mag(x[1:])/mag(x),pure_0_section_db=db(T[0,0]**2),
                    pure_odd_axis_section_db=db(np.linalg.norm(T[1:,1:],2)**2),
                    mixed_section_injected_db=db(mag(v)),mixed_section_normalized_db=db(mag(v)/mag(x)),
                    mixed_back_to_input_guided_db=db(mag(Y[:,0])),mixed_back_to_input_fund_db=db(abs(Y[0,0])**2),
                    mixed_higher_only_to_input_guided_db=db(mag(reverse[j][:,1:]@v[1:]*attenuation)),
                    tier='partial_theory_wrong_terminal',absolute_valid=False))
            recipro=np.linalg.norm(to_other[396]-D@to_other[387].T@D)/np.linalg.norm(to_other[387])
            assert recipro<1e-7,recipro
            for a in checks[-2:]:a['operator_reciprocity_relative']=recipro
    assert len(rows)==12
    np.savez_compressed('port_transfer.npz',**archive)
    cwrite('reverse_predictions.csv',rows)
    cwrite('propagation_checks.csv',checks)
    cwrite('operator_inputs.csv',ops)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board='O2',cases=len(rows),co_section_reaches='other_input',
       unresolved=['other_output','backscatter','reflection','other_neighbours','cross_family_conversion_in_section'],
       max_launch_error=max(x['launch_error'] for x in checks),
       max_reverse_error=max(x['reciprocity_error'] for x in checks),
       max_relative_error=max(x['operator_reciprocity_relative'] for x in checks),
       absolute_endpoint_valid=False))
if __name__=='__main__':run()
