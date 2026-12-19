"""Cross-validate a second independent transverse kernel with archived propagation histories."""
from board_base import *
from history_xt import table,cp,mag,aggregate
from coupler import mixer
from collections import defaultdict
import numpy as np
SEM=NEW/'04_INTERLAYER_COUPLING/sem_board'
HEAD=JOB/'sections'
def derive(r):
    a,b,c,d=[float(r[k+'_um_inv']) for k in ('k0','kxx','kxy','kyy')]
    R=np.array([[a,0.,0.],[0.,b,c],[0.,c,d]])
    L=float(r['length_um'])
    C,T=mixer(R,L)
    kl=np.linalg.norm(R[1:,1:],2)
    assert abs(kl/float(r['kmax_odd_um_inv'])-1)<1.e-7
    assert np.linalg.norm(C.T@C+T.T@T-np.eye(3))<1e-10
    beta=np.array([float(r['beta0_um_inv']),float(r['beta1_um_inv']),float(r['beta1_um_inv'])])
    return T,beta
def evaluate(r,tk,beta,f,M,att,phase):
    L=float(r['length_um'])
    p=f*np.exp(1j*L*beta)
    q=1j*tk@p
    W=1j*M@tk@np.diag(p)*phase*att
    y=W.sum(axis=1)
    a=W[:,0]+W[:,1];b=W[:,2]
    c=mag(a)+mag(b);d=2*abs(np.vdot(a,b))
    assert c-d<=mag(y)+1e-15<=c+d+2e-15
    assert mag(y)<=mag(q)*(1+1e-6)
    value=mag(y)
    return dict(pre_guided=mag(f),pre_odd_frac=mag(f[1:])/mag(f),
      local_guided=mag(q),local_db=db(mag(q)),rx_guided=value,rx_guided_db=db(value),
      rx_fund=mag(y[:1]),rx_fund_db=db(mag(y[:1])),rx_from_incident_odd_db=db(mag(W[:,1:].sum(axis=1))),
      rx_from_reset_fund_db=db(mag(M[:,0])*mag(f)*attenuation_power(att)*tk[0,0]**2),
      rx_phaseY_min_db=db(max(c-d,0)),rx_phaseY_max_db=db(c+d),
      pure_0_section_db=db(tk[0,0]**2),pure_odd_axis_section_db=db(np.linalg.norm(tk[1:,1:],2)**2),
      incident=cp(f),coupled=cp(q),rx_abs_phase=cp(y)),y,W
def attenuation_power(x):return float(x*x)
def main():
    paths=[Path(__file__),HERE/'board_base.py',HERE/'history_xt.py',HERE/'coupler.py',
      SEM/'local_coefficients.csv',SEM/'meta.json',HEAD/'events.csv',JOB/'local_green/operators.npz']
    src=cread(HEAD/'events.csv')
    coeffs={(r['board'],r['event']):r for r in cread(SEM/'local_coefficients.csv')}
    assert len(coeffs)==len(src)==2380
    old=table(JOB/'local_green/operators.npz')
    rows=[];waves=[];comps=[];sweep=[];analytic=[];high=[];qsum=[];tkarray=[]
    for n,r in enumerate(src):
        c=coeffs[r['board'],r['event']]
        assert all(c[k]==r[k] for k in ('board','source','receiver','event'))
        assert all(abs(float(c[k])-float(r[k]))<1e-7 for k in ('dx_um','dy_um','length_um'))
        assert c['sense']=='co' and r['compatible']=='True'
        assert old['event'][n]==int(r['event']) and old['tags'][n]==r['board']
        tkarray.append(derive(c))
    for dim in (28,24,32):
        folder=JOB/f'transfer{dim}'
        statepath=JOB/f'states{dim}/states.npz'
        paths.extend([folder/'events.csv',statepath,folder/'summary.csv',folder/'pairs.csv'])
        bykey={(r['board'],r['event'],r['level']):r for r in cread(folder/'events.csv')}
        state=table(statepath)
        lookup={k:i for i,k in enumerate(state['prefix_keys'])}
        output={k:i for i,k in enumerate(state['suffix_keys'])}
        B=state['carrier_um_inv'].item()
        lead=state['lead_um'].item()
        for k,lvl in enumerate(state['levels']):
            levels=[];corners=[]
            for n,r in enumerate(src):
                if dim==32 and r['priority_pair']!='True':continue
                tag,event=r['board'],r['event']
                p=bykey[tag,event,lvl]
                f=state['incident'][lookup[r['prefix_key']],k]
                M=state['post_transfer'][output[r['suffix_key']],k]
                tk,bt=tkarray[n]
                b=state['beta_envelope_um_inv'][k]
                dist=float(r['path_length_mm']);att=10**(-.005*dist/20)
                phase=np.exp(1j*B*(1000.*dist+2*lead))
                A,y,W=evaluate(r,tk,b,f,M,att,phase)
                alt,z,_=evaluate(r,tk,bt-B,f,M,att,phase)
                check,q,_=evaluate(r,old['transfer_without_i'][n],b,f,M,att,phase)
                delta=abs(check['rx_guided_db']-float(p['rx_guided_db']))
                assert delta<1.e-5,(r['board'],r['event'],delta)
                base={key:r[key] for key in ('board','event','source','receiver','length_um','dx_um','dy_um','gap_um',
                   'source_entry_mm','receiver_entry_mm','path_length_mm','priority_pair')}
                A.update(level=str(lvl),old_rx_db=float(p['rx_guided_db']),old_local_db=float(p['local_db']),
                   old_replay_abs_error_db=delta,delta_rx_db=A['rx_guided_db']-float(p['rx_guided_db']),
                   delta_local_db=A['local_db']-float(p['local_db']),own_beta_rx_db=alt['rx_guided_db'],
                   delta_beta_rx_db=alt['rx_guided_db']-A['rx_guided_db'],theory_only=True,absolute_valid=False)
                rows.append({**base,**A});waves.append(y);comps.append(W);levels.append(A['delta_rx_db'])
                sweep.append(z);corners.append(A['delta_beta_rx_db'])
                if lvl=='h28w':analytic.append(tk)
            print(lvl,'sites',len(levels),'kernel dB quantiles',np.quantile(levels,[0,.5,.95,1]),flush=True)
            qsum.append(dict(level=lvl,sites=len(levels),history_scope='targets_only' if dim==32 else 'all_parallel',
                 kernel_min_db=min(levels),kernel_median_db=np.median(levels),kernel_max_db=max(levels),
                 kernel_max_abs_db=np.max(np.abs(levels)),kernel_n_gt1=int((np.abs(levels)>1).sum()),
                 beta_max_abs_db=np.max(np.abs(corners)),beta_n_gt1=int((np.abs(corners)>1).sum())))
    cwrite('events.csv',rows);cwrite('kernel_sensitivity.csv',qsum)
    np.savez_compressed('operators.npz',transfer_without_i=np.array(analytic),field=np.array(waves),source_mode_terms=np.array(comps),
        own_beta_field=np.array(sweep),board=np.array([r['board'] for r in rows]),event=np.array([int(r['event']) for r in rows]),level=np.array([r['level'] for r in rows]))
    aggregate(rows,np.asarray(waves),28)
    summary=[];drift=[];pairdiff=[];common=defaultdict(list)
    bypair={(r['board'],r['source'],r['receiver'],r['level']):r for r in cread('pairs.csv')}
    oldpk={}
    for dim in (28,24,32):
        folder=JOB/f'transfer{dim}'
        for r in cread(folder/'summary.csv'):oldpk[r['board'],r['level']]=r
        for r in cread(folder/'pairs.csv'):
            p=bypair[r['board'],r['source'],r['receiver'],r['level']]
            key=r['board'],r['source'],r['receiver']
            diff=float(p['guided_db'])-float(r['guided_db'])
            pairdiff.append(dict(board=r['board'],source=r['source'],receiver=r['receiver'],level=r['level'],sections=r['events'],
               green_db=r['guided_db'],sem_db=p['guided_db'],sem_minus_green_db=diff,
               both_finite=True,within_1dB=abs(diff)<=1,native_convergence=False))
            common[key].append(float(p['guided_db']))
    for r in cread('summary.csv'):
        o=oldpk[r['board'],r['level']]
        cs=[t for t in pairdiff if t['board']==r['board'] and t['level']==r['level']]
        assert len(cs)==int(r['eligible_pairs'])
        summary.append(dict(board=r['board'],level=r['level'],all_sites=r['level'] not in ('h32w','s32w'),
           directed_pairs=r['eligible_pairs'],green_source=o['source'],green_receiver=o['receiver'],sem_source=r['source'],sem_receiver=r['receiver'],
           equal_peak_pair=(o['source'],o['receiver'])==(r['source'],r['receiver']),green_peak_db=o['pair_max_db'],sem_peak_db=r['pair_max_db'],
           peak_delta_db=float(r['pair_max_db'])-float(o['pair_max_db']),
           rx_peak_delta_db=float(r['partial_max_inbound_db'])-float(o['partial_max_inbound_db']),
           n_exceed_1db=sum(not t['within_1dB'] for t in cs),largest_abs_pair_delta_db=max(abs(t['sem_minus_green_db']) for t in cs),
           full_board_verified=False))
    cwrite('sensitivity_by_board.csv',summary);cwrite('sensitivity_by_pair.csv',pairdiff)
    cwrite('sources.csv',manifest(paths))
    jwrite('checks.json',dict(kernel_rows=len(src),events_levels=len(rows),pairs_levels=len(bypair),unique_pairs=len(common),
         old_max_verify_db=max(r['old_replay_abs_error_db'] for r in rows),
         same_h28w_peak_pair=sum(r['equal_peak_pair'] for r in summary if r['level']=='h28w'),
         reference='scalar forward transported frame, independent signed SEM coupling, original longitudinal phases first',
         own_beta='secondary phase sensitivity uses new beta only inside common straight section',
         all_h32w_s32w_restricted=True,absolute_native=False))
if __name__=='__main__':main()
