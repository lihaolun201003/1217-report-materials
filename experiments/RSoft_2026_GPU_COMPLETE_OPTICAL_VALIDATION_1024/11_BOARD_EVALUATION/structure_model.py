"""Local scalar transfer on each actual common straight. Restore phases independently and expose corrections."""
from board_base import *
from history_xt import table
import numpy as np
from collections import defaultdict
from numpy.linalg import norm
SITES=JOB/'sections/events.csv'
KERNEL=JOB/'sem_kernel'
def power(x):
    return float(np.vdot(x,x).real)
def cdecode(values):
    p=np.array(json.loads(values)).copy()
    return p[...,0]+1j*p[...,1]
def source_fields(dim):
    z=np.load(JOB/f'states{dim}/states.npz',allow_pickle=False)
    keep=['prefix_keys','suffix_keys','levels','beta_envelope_um_inv','lead_um','carrier_um_inv','incident','post_transfer']
    data={t:z[t] for t in keep}
    data.update(ix={k:i for i,k in enumerate(data['prefix_keys'])},iy={k:i for i,k in enumerate(data['suffix_keys'])})
    z.close()
    return data
def main():
    files=[Path(__file__),HERE/'board_base.py',HERE/'sem_kernel.py',HERE/'history_xt.py',SITES,
           KERNEL/'events.csv',KERNEL/'operators.npz',KERNEL/'checks.json']
    events=cread(SITES)
    sites={(r['board'],r['event']):(i,r) for i,r in enumerate(events)}
    sem=table(KERNEL/'operators.npz');rows=cread(KERNEL/'events.csv')
    states={}
    for dim in (24,28,32):
        states[dim]=source_fields(dim);files.append(JOB/f'states{dim}/states.npz')
    passed=0;error=[];headings=[];ports=[];mixed=[];reset=[];output=[];local=[];tails=[];incident=[];sites_ref=[]
    records=[];byboard=defaultdict(list)
    for j,p in enumerate(rows):
        board,idx,level=p['board'],p['event'],p['level']
        k,r=sites[board,idx]; dim=int(level[1:3]);z=states[dim]
        assert board==sem['board'][j] and idx==str(sem['event'][j]) and level==sem['level'][j]
        assert (r['source'],r['receiver'],r['sense'])==(p['source'],p['receiver'],'co')
        a,b=z['ix'][r['prefix_key']],z['iy'][r['suffix_key']]
        i=np.flatnonzero(z['levels']==level).item()
        f=z['incident'][a,i];suffix=z['post_transfer'][b,i]
        assert norm(f-cdecode(p['incident']))<1e-11
        L=float(r['length_um']);D=float(r['path_length_mm'])
        phase=np.exp(1j*z['carrier_um_inv']*(D*1000.+2*z['lead_um']))
        loss=10.**(-.005*D/20.)
        U=1j*sem['transfer_without_i'][k]*np.exp(1j*L*z['beta_envelope_um_inv'][i])[None,:]
        A=phase*loss*(suffix@U)
        y=A@f;ref=sem['field'][j]
        reset_y=A[:,0]*norm(f)
        Y=A*f[None,:]
        err=max(norm(y-ref)/max(norm(ref),1e-25),norm(Y-sem['source_mode_terms'][j])/max(norm(Y),1e-25))
        error.append(err)
        assert err<1.e-8 and norm(U@f-cdecode(p['coupled']))<1.e-10 and norm(suffix,ord=2)<=1.000001
        a0=power(A[:,0]);b1=float(norm(A[:,1:],ord=2)**2)
        total=power(y);z0=power(reset_y);q=power(U@f);inc=power(Y)
        assert total>0 and z0>0 and q>0 and inc>0 and b1>0
        assert abs(db(total)-float(p['rx_guided_db']))<1.e-7
        assert abs(db(z0)-float(p['rx_from_reset_fund_db']))<1.e-7
        f1=float(p['pre_odd_frac'])
        a1=Y[:,1:].sum(axis=1)
        floor=power(Y[:,0])+power(a1)-2*abs(np.vdot(Y[:,0],a1))
        high=power(Y[:,0])+power(a1)+2*abs(np.vdot(Y[:,0],a1))
        assert floor<=total*(1.+1.e-10) and high>=total*(1.-1.e-10)
        r0={t:p[t] for t in ('board','event','level','source','receiver','priority_pair','length_um','gap_um','dx_um','dy_um','source_entry_mm','receiver_entry_mm','path_length_mm')}
        r0.update(row0=j,section_index0=k,source_geometry=r['source_hash'],receiver_geometry=r['receiver_hash'],
          prefix_key=r['prefix_key'],suffix_key=r['suffix_key'],reference='IN_to_OUT_one_straight',
          pre_guided=power(f),pre_odd_fraction=f1,section_mixed_db=db(q),post_guided_db=db(total),
          post_fund_db=db(power(y[:1])),reset_fund_post_db=db(z0),odd_contribution_post_db=db(power(a1)),
          mixed_minus_reset_db=db(total/z0),post_minus_local_db=db(total/q),propagation_included_db=-.005*D,
          post_basis_only_db=db(total/q)+.005*D,incoherent_launch_post_db=db(inc),coherence_delta_db=db(total/inc),
          relative_odd_phase_min_db=db(max(floor,0.)),relative_odd_phase_max_db=db(high),
          Y_relative_only_min_db=p['rx_phaseY_min_db'],Y_relative_only_max_db=p['rx_phaseY_max_db'],
          pure_fund_post_db=db(a0),pure_X_post_db=db(power(A[:,1])),pure_Y_post_db=db(power(A[:,2])),
          peak_odd_post_db=db(b1),single_odd_crossover_fraction=a0/(a0+b1),
          sem_minus_green_db=p['delta_rx_db'],beta_shift_db=p['delta_beta_rx_db'],native_status='UNRESOLVED',
          tier='theory_signed_straight',absolute_valid=False)
        records.append(r0);byboard[board,level].append(r0)
        sites_ref.append(k);local.append(U);tails.append(suffix);incident.append(f);ports.append(A)
        mixed.append(y);reset.append(reset_y);output.append(Y);passed+=1
    assert passed==len(rows) and len(set((r['board'],r['event'],r['level']) for r in records))==passed
    cwrite('real_structure_corrections.csv',records)
    cwrite('priority_corrections.csv',[r for r in records if r['priority_pair']=='True'])
    board=[]
    for (tag,level),rr in sorted(byboard.items()):
        res=dict(board=tag,level=level,events=len(rr),full_set='32' not in level,native_status='UNRESOLVED')
        for field in ('pre_odd_fraction','mixed_minus_reset_db','post_minus_local_db','coherence_delta_db','single_odd_crossover_fraction'):
            vals=[r[field] for r in rr]
            for k,v in zip(['min','p05','median','p95','max'],np.quantile(vals,[0,.05,.5,.95,1.])):res[field+'_'+k]=v
        board.append(res)
    cwrite('corrections_by_board.csv',board)
    np.savez_compressed('mode_transfer.npz',board=sem['board'],event=sem['event'],level=sem['level'],section_index0=np.array(sites_ref),
         launch_at_entrance=np.array(incident),site_transfer=np.array(local),suffix=np.array(tails),port_transfer=np.array(ports),
         post_mixed=np.array(mixed),post_reset=np.array(reset),post_by_launch_mode=np.array(output),mode_order=np.array(['0','X','Y']))
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(completed=passed,all_forward_sites=len(events),max_relative_replay_error=max(error),
        data_scope='only the indicated common straight, with independent isolated source and receiver histories',
        reset='move all pre-guided power to fundamental at the common section entrance, unchanged propagation afterwards',
        crossover='fraction of guided power in optimal odd combination that equals fundamental contribution before interference',
        phase='relative 0 vs joint XY, fixing internal XY phases. Y_relative_only varies Y vs joint 0X',
        post_loss='-0.005 dB/mm along actual source plus section plus receiver length, excludes two 100 um auxiliary leads',
        absolute_valid=False,local_status='PARTIALLY_VALIDATED',native_status='UNRESOLVED'))
if __name__=='__main__':main()
