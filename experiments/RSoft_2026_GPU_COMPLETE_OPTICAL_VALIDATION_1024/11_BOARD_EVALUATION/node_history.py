"""Full nodal propagation on both coordinate charts of every selected connected interval.
The overlapping 32 physical direction/chart calculations are verified from saved complex fields.
"""
from board_base import *
from panel_history import controls,execute,apply,energy,FIRST
from trace_fields import CHOICES
from trace_history import code
from trace_operator import gate,T
from history_xt import table
from numpy.linalg import norm
import numpy as np,time
REVISION=HERE/'registry/nodes_1797680535322043500'
def parent(tag,k):
    label=f'crossfull_{tag}_{k}'
    return ('crossreplay_'if 'board_'+label in jread(REVISION/'commit.json')['not_changed']else'crossfull_')+tag+'_'+k
def job(tag,k,level=28):
    use=parent(tag,k);pilot=tag=='O2'and k=='C'and level==28
    deps=['board_'+use,f'board_sresp_{tag}']
    if controls(tag,k,level):deps+=[f'board_evolve_{tag}_{k}_{level}']
    if not pilot:deps+=['board_nodes_O2_C_28']
    else:deps+=['board_panel_O2_C_28']
    count=jread(JOB/f'trace_{tag}_{k}/checks.json')['quadrature_stations']
    memory=round(680.+.00082*count+(200. if level>28 else 0.))
    priority=12.051 if pilot else ((12.182 if tag in FIRST else 19.2)+.012*'CMF'.index(k)+.15*[28,24,32].index(level))
    return (f'nodes_{tag}_{k}_{level}','node_history.py',[tag,k,str(level)],
     ['checks.json','controls.csv','summary.csv','powers.npz','history.npz','operators.csv','sources.csv','panels.csv'],
     dict(lane='num',priority=priority,group='board_true_core',limit=3,ram=memory,timeout=28800,deps=deps))
def run(tag,k,level):
    start=time.perf_counter();p=JOB/parent(tag,k);q=table(p/'operators.npz')
    ref=JOB/f'evolve_{tag}_{k}_{level}';raw=JOB/f'sresp_{tag}/powers.npz';c=jread(p/'checks.json')
    files=[Path(__file__),HERE/'board_base.py',HERE/'panel_history.py',HERE/'witness_states.py',HERE/'states.py',
       HERE/'trace_fields.py',HERE/'trace_history.py',HERE/'crossfull_archive.py',HERE/'trace_operator.py',REVISION/'intent.json',REVISION/'commit.json',
       SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',SCRIPTS/'spatial.py',BOARDS[tag],p/'operators.npz',p/'nodes.npy',p/'task.json',p/'checks.json',raw,raw.parent/'task.json']
    assert c['board']==tag and c['tier']==k and not c['selected_only']
    t=np.load(p/'nodes.npy',mmap_mode='r',allow_pickle=False)
    m=len(t);n=len(q['source']);a=q['source'];d=q['receiver'];rev=q['reverse_row0']
    assert m==c['stations']and n==c['directed']and np.array_equal(a,d[rev])
    key=t['local_row0'].copy();head=np.r_[0,np.flatnonzero(np.diff(key))+1,m]
    assert len(head)==n+1 and np.array_equal(key[head[:-1]],np.arange(n))
    beta=q['beta'];s0=q['station_um'];t0=s0[rev]
    ids=np.r_[a,a[key],d[key]];loc=np.r_[s0,t['s_um'],t['t_um']]
    f,R,lookup,B,diag=execute(tag,level,ids,loc)
    refid=lookup[:n];left=lookup[n:n+m];right=lookup[n+m:]
    f0=f[refid];R0=R[refid[rev]]
    if level in (24,28):
        with np.load(raw,allow_pickle=False)as h:
            z=q['broad_row0'];assert np.array_equal(h['source'][z],a)
            diag['max_anchor_replay']=max(float(np.max(abs(f0-h[f'h{level}w_incident'][z]))),
               float(np.max(abs(R0-h[f'h{level}w_receiver_suffix'][z]))))
            assert diag['max_anchor_replay']<1.e-7
    # Three guided projections of the full reduced state at every source and receiver node.
    # Use uncompressed arrays so reading a single component never has to decode the full file.
    np.savez('history.npz',anchor_row0=refid,source_node_row0=left,receiver_node_row0=right,
        incident=f,receiver_suffix=R,beta=beta,common_carrier=B)
    del ids,loc
    reference={}
    if controls(tag,k,level):
        reference=table(ref/'fields.npz');files.extend([ref/'checks.json',ref/'task.json',ref/'fields.npz',ref/'summary.csv'])
    pilot=tag=='O2'and k=='C'and level==28;pan=None
    if pilot:
        mid=JOB/'panel_O2_C_28';pan=table(mid/'powers.npz');files.extend([mid/'powers.npz',mid/'checks.json',mid/'task.json'])
        assert np.array_equal(pan['source'],a)and np.array_equal(pan['receiver'],d)
    archive=dict(source=a,receiver=d,reverse_row0=rev,source_anchor_um=s0,receiver_anchor_um=t0,trace_row0=q['trace_row0'],
       broad_row0=q['broad_row0'],f0=f0,R0=R0,beta=beta,carrier=B,head_row0=head,path_mm=q['path_mm'])
    rows=[];bench=[];audit=[]
    family=np.array([[1.,0.,0.],[0.,1.,1.],[0.,1.,1.]])
    largest=0.;agg=0.;var=0.
    for core,swap in [('source',False),('receiver',True)]:
        collect={}
        for j in range(n):
            v=rev[j]if swap else j;sl=slice(head[v],head[v+1]);data=t[sl]
            U=-T(data['response_per_um']).conj()if swap else data['response_per_um']
            L,H=(right[sl],left[sl])if swap else(left[sl],right[sl])
            x,y=(data['t_um'],data['s_um'])if swap else(data['s_um'],data['t_um'])
            ua=x-s0[j];ub=y-t0[j]
            fi=f[L];Ri=R[H]
            launch=fi*np.exp(-1j*ua[:,None]*(beta-B))
            tail=Ri*np.exp(1j*ub[:,None]*(beta-B))[:,None,:]
            length=q['path_mm'][j]+(ua-ub)*.001;assert min(length)>=0.
            carrier=np.exp(1j*B*(q['path_mm'][j]*1.e3+200.))
            coeff=carrier*10**(-.005*length/20.)
            dx=data['weight_um'];gap=data['gap_um'];weight=dx*gate(gap,180.)
            verify=np.sum(U*weight[:,None,None],axis=0)
            expected=-q['operator_180'][v].T.conj()if swap else q['operator_180'][v]
            largest=max(largest,norm(verify-expected,2))
            def contribute(M,src,tg):
                vector=apply(M,src)if src.ndim==2 else M@src
                return apply(tg,vector)if tg.ndim==3 else vector@tg.T
            field=contribute(U,launch,tail)
            V={'all':field,'family':contribute(U*family,launch,tail),
               'fund_input':contribute(U*np.array([1.,0.,0.]),launch,tail),
               'launch_only':contribute(U,launch,R0[j]),'suffix_only':contribute(U,f0[j],tail),
               'frozen':contribute(U,f0[j],R0[j])}
            frozen0=(V['frozen']*weight[:,None]).sum(axis=0)
            agg=max(agg,norm(frozen0-R0[j]@expected@f0[j]))
            by={name:(g*weight[:,None]*coeff[:,None]).sum(axis=0)for name,g in V.items()}
            by['odd_input']=by['all']-by['fund_input']
            by['pre_alpha']=(field*weight[:,None]).sum(axis=0)
            for taper in (140.,220.):
                by['window_'+str(int(taper))]=(field*(dx*gate(gap,taper))[:,None]*coeff[:,None]).sum(axis=0)
            wave_abs=np.sum(norm(field*weight[:,None]*coeff[:,None],axis=1))
            same_station=norm((launch-f0[j]).reshape(len(x),-1),axis=1)
            readout_change=norm((tail-R0[j]).reshape(len(x),-1),axis=1)
            shift=float(max(abs(ua-ub)));var=max(var,shift)
            for name,r in by.items():collect.setdefault(name,[]).append(r)
            collect.setdefault('sum_norm',[]).append(wave_abs)
            headrow=dict(board=tag,mesh=k,level=level,source=a[j],receiver=d[j],core=core,trace_row0=q['trace_row0'][j])
            powers={name+'_db':db(energy(r))for name,r in by.items()}
            rows.append(dict(**headrow,**powers,port0_db=db(abs(by['all'][0])**2),term_norm_sum_db=db(wave_abs**2),
                cancellation_ratio=norm(by['all'])/wave_abs if wave_abs else None,nodes=len(x),maximum_path_shift_um=shift,
                largest_launch_change=max(same_station),largest_readout_change=max(readout_change),absolute_valid=False))
            for name,label in [('all','all_both'),('frozen','all_frozen'),('family','family_both'),('fund_input','fund_input_both'),
                     ('launch_only','all_source'),('suffix_only','all_receiver'),('window_140','all_both'),('window_220','all_both')]:
                end=name[-3:]if name.startswith('window')else'180'
                index=code(core,a[j],d[j])+'_'+label+'_'+end
                if index not in reference:continue
                actual=by[name];truth=reference[index];scale=max(norm(truth),1.e-35)
                bench.append(dict(**headrow,term=name,current_db=db(energy(actual)),control_db=db(energy(truth)),
                  current_minus_control_db=db(energy(actual)/scale**2),absolute_field_error=norm(actual-truth),
                  relative_field_error=norm(actual-truth)/scale,absolute_valid=False))
            if pan is not None:
                old=pan[core+'_all'][j];truth=by['all'];den=max(norm(truth),1.e-35)
                audit.append(dict(**headrow,panel_db=db(energy(old)),node_db=db(energy(truth)),
                 panel_minus_node_db=db(energy(old)/den**2),absolute_field_error=norm(old-truth),relative_field_error=norm(old-truth)/den,
                 nearest_co=q['exact_co'][j],gap_um=q['nearest_um'][j],angle_deg=q['angle_deg'][j],absolute_valid=False))
        archive.update({core+'_'+name:np.stack(v)for name,v in collect.items()})
        print('complete',tag,k,level,core,len(rows),'rows','max_replay',largest,'elapsed',time.perf_counter()-start,flush=True)
    assert largest<1.e-12 and agg<1.e-12
    obs=[r for r in bench if r['term']=='all']
    if reference:assert len(obs)==4*len(CHOICES[tag])
    validate=dict(direct_checks=len(obs),all_checked_terms=len(bench),max_replay_amplitude=max((r['absolute_field_error']for r in bench),default=None),
       max_direct_shift_db=max((abs(r['current_minus_control_db'])for r in obs if r['current_minus_control_db']is not None),default=None),
       max_relative_field_error=max((r['relative_field_error']for r in obs),default=None),
       critical_over_1db=sum(r['current_minus_control_db']is None or abs(r['current_minus_control_db'])>1. for r in obs),
       panel_over_1db=sum(r['panel_minus_node_db']is None or abs(r['panel_minus_node_db'])>1. for r in audit)if pilot else None)
    if bench:assert validate['max_replay_amplitude']<1.e-10
    note=[dict(board=tag,mesh=k,level=level,status='No independent comparison stored at this tier.',absolute_valid=False)]
    cwrite('summary.csv',rows);cwrite('controls.csv',bench or note);cwrite('panels.csv',audit or note)
    np.savez_compressed('powers.npz',**archive)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(**diag,**validate,board=tag,mesh=k,level=level,directed=n,nodes=m,parent=p.name,
       frozen_operator_replay=largest,frozen_field_replay=agg,largest_path_shift_um=var,elapsed_seconds=time.perf_counter()-start,
       history_order='Lookup source_node_row0 and receiver_node_row0 against nodes.npy in the named parent. Modes F X Y. Reduced propagation projects on the three guided modes at each station.',
       phase='Both trajectories referenced to their nearest stations, shared carrier restored with two 100 um leads. In-board alpha 0.005 dB/mm acts on each actual source-to-output path.',
       model='Node-specific launch and readout at every curved sample. Analytic sinc for the exact coextensive straight. Both integration roles kept separately.',
       omissions='physical noise floor, polarization, radiation exchange, depletion, reflection, other neighborhoods, endpoint nonorthogonality and fully coupled fields',absolute_valid=False))
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]))
