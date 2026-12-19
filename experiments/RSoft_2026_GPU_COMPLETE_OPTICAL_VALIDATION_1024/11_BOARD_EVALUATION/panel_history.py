"""Evolve launch and readout along both centerlines of each directed nearest interval."""
from board_base import *
from spatial import derive
from history_xt import table
from trace_operator import T
from trace_fields import CHOICES
from trace_history import code
import witness_states as w
import numpy as np,time
from numpy.linalg import norm
FIRST=('O2','Z1778','Z2177')
def controls(tag,k,level):
    return tag in CHOICES and ((k=='C'and tag=='O2'and level==28)or k in 'FU'or(k=='M'and level==28))
def job(tag,k,level):
    check=controls(tag,k,level);pilot=tag=='O2'and k=='C'and level==28
    deps=[f'board_crossfull_{tag}_{k}',f'board_sresp_{tag}']
    if check:deps.append(f'board_evolve_{tag}_{k}_{level}')
    if not pilot:deps+=['board_panel_O2_C_28']
    priority=(12.084 if pilot else (12.195 if tag in FIRST else 19.17)+.011*'CMFU'.index(k)+.003*[28,24,32].index(level))
    return (f'panel_{tag}_{k}_{level}','panel_history.py',[tag,k,str(level)],
       ['checks.json','summary.csv','controls.csv','powers.npz','history.npz','operators.csv','sources.csv'],
       dict(lane='num',priority=priority,group='board_true_core',limit=2,ram=881,deps=deps,timeout=28800))
def assemble(tag,ids,loc):
    # Build exactly the same analytic sequence and leads as the independently saved witness calculation.
    order=np.argsort(ids,kind='stable')
    chosen,first,count=np.unique(ids[order],return_index=True,return_counts=True)
    paths=load(tag);steps=[];ind=np.empty(len(ids),np.int64);ind[:]=-1;size=0
    for n,(r,start,m)in enumerate(zip(chosen,first,count)):
        row=paths[r-1];assert row['route_id']==r
        seq=[(100.,0.,0.),*map(tuple,derive(row['parts'])['sequence']),(100.,0.,0.)]
        t=np.r_[0.,np.cumsum([p[0]for p in seq])]
        chosen0=order[start:start+m];distance=loc[chosen0]+100.
        assert min(distance)>=100.-1.e-5 and max(distance)<=t[-2]+1.e-5
        d=np.clip(distance,100.,t[-2]);which=1+np.searchsorted(t[2:-2],d,side='right')
        parts=[]
        for j,(L,kx,ky)in enumerate(seq):
            ix=np.nonzero(which==j)[0]
            val,b=np.unique(np.clip(d[ix]-t[j],0.,L),return_inverse=True)
            ind[chosen0[ix]]=size+b
            parts.append((n,L,kx,ky,np.arange(size,size+len(val)),val));size+=len(val)
        steps.append(parts)
    assert max(ind)==size-1 and min(ind)==0
    return steps,size,ind
def execute(tag,level,ids,stations):
    steps,size,idx=assemble(tag,ids,stations)
    print('routes',len(steps),'distinct position samples',size,'of',len(idx),flush=True)
    old=w.N;w.N=len(steps)
    try:
        stream=w.Trajectory(level,steps)
        f,u=stream.execute(size,True);R,v=stream.execute(size,False)
    finally:w.N=old
    peak=max(norm(u-v,axis=1));assert peak<1.e-7
    print('match',peak,flush=True)
    cwrite('operators.csv',stream.e.log.values())
    return f,R,idx,float(stream.z.B),dict(routes=len(steps),positions=size,requested=len(idx),
        operators=len(stream.e.log),forward_suffix_error=peak,maximum_gain=stream.gain)
def energy(v):return np.sum(abs(v)**2,axis=-1)
def apply(A,v):return np.einsum('kij,kj->ki',A,v)
def run(tag,k,level):
    tic=time.perf_counter();root=JOB/f'crossfull_{tag}_{k}';ref=JOB/f'evolve_{tag}_{k}_{level}'
    station=JOB/f'sresp_{tag}';seeds=table(root/'operators.npz');panels=table(root/'panels.npz')
    files=[Path(__file__),HERE/'board_base.py',HERE/'witness_states.py',HERE/'states.py',HERE/'trace_fields.py',
        HERE/'trace_history.py',HERE/'trace_operator.py',SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',SCRIPTS/'spatial.py',BOARDS[tag],
        root/'operators.npz',root/'panels.npz',root/'task.json',root/'checks.json',station/'powers.npz',station/'task.json']
    a=seeds['source'];d=seeds['receiver'];rev=seeds['reverse_row0'];s0=seeds['station_um'];t0=s0[rev]
    assert np.array_equal(a,d[rev])
    idx=panels['local_row0'];s=panels['source_um'];t=panels['receiver_um'];beta=seeds['beta']
    n=len(a);m=len(s)
    ids=np.r_[a,a[idx],d[idx]];loc=np.r_[s0,s,t]
    f,R,lookup,B,diag=execute(tag,level,ids,loc)
    refid=lookup[:n];left=lookup[n:n+m];right=lookup[n+m:]
    f0=f[refid];R0=R[refid[rev]]
    if level in (24,28):
        with np.load(station/'powers.npz',allow_pickle=False)as q:
            z=seeds['broad_row0'];assert np.array_equal(q['source'][z],a)
            diag['max_anchor_replay']=max(float(np.max(abs(f0-q[f'h{level}w_incident'][z]))),
               float(np.max(abs(R0-q[f'h{level}w_receiver_suffix'][z]))))
            assert diag['max_anchor_replay']<1.e-7
    reference={}
    if controls(tag,k,level):
        reference=table(ref/'fields.npz');files.extend([ref/'checks.json',ref/'task.json',ref/'fields.npz',ref/'summary.csv'])
    head=np.r_[0,np.flatnonzero(np.diff(idx))+1];assert np.array_equal(idx[head],np.arange(n))
    fields=dict(source=a,receiver=d,reverse_row0=rev,source_anchor_um=s0,receiver_anchor_um=t0,trace_row0=seeds['trace_row0'],
       broad_row0=seeds['broad_row0'],f0=f0,R0=R0,beta=beta,carrier=B)
    waves=dict(positions=loc,route_ids=ids,position_row0=lookup,incident=f,receiver_suffix=R)
    rows=[];bench=[]
    family=np.array([[1.,0.,0.],[0.,1.,1.],[0.,1.,1.]])
    for core,swap in [('source',False),('receiver',True)]:
        U=-T(panels['operator_180']).conj()if swap else panels['operator_180']
        ix=rev[idx]if swap else idx
        final=rev if swap else np.arange(n)
        L,H=(right,left)if swap else(left,right)
        x,y=(t,s)if swap else(s,t)
        va=x-s0[ix];vb=y-t0[ix]
        launch=f[L]*np.exp(-1j*va[:,None]*(beta-B))
        tail=R[H]*np.exp(1j*vb[:,None]*(beta-B))[:,None,:]
        path=seeds['path_mm'][ix]+(va-vb)*.001;assert min(path)>0.
        coeff=np.exp(1j*B*(seeds['path_mm'][ix]*1000.+200.))*10**(-.005*path/20.)
        def aggregate(y0):return np.add.reduceat(y0,head,axis=0)[final]
        def readout(M,g,h):
            v=apply(h,apply(M,g));return aggregate(v*coeff[:,None]),v
        data={}
        for label,M in [('all',U),('family',U*family),('fund_input',U*np.array([1.,0.,0.]))]:
            data[label],v=readout(M,launch,tail)
            if label=='all':
                data['pre_alpha']=aggregate(v)
                waves[core+'_local_contributions']=v*coeff[:,None]
                wave_abs=aggregate(norm(v*coeff[:,None],axis=1))
                data['launch_only'],_=readout(M,launch,R0[ix])
                data['suffix_only'],_=readout(M,f0[ix],tail)
                data['frozen'],frozen=readout(M,f0[ix],R0[ix])
                center=-T(seeds['operator_180'][rev]).conj()if swap else seeds['operator_180']
                base=apply(R0,apply(center,f0))
                e=norm(aggregate(frozen)-base,axis=1)
                diag[core+'_aggregate_error']=max(e);assert max(e)<1.e-12
        data['odd_input']=data['all']-data['fund_input']
        fields.update({core+'_'+name:z for name,z in data.items()})
        fields[core+'_sum_norm']=wave_abs
        for j in range(n):
            header=dict(board=tag,mesh=k,level=level,source=a[j],receiver=d[j],core=core,trace_row0=seeds['trace_row0'][j])
            p={label+'_db':db(energy(z[j]))for label,z in data.items()}
            rows.append(dict(**header,**p,port0_db=db(abs(data['all'][j,0])**2),term_norm_sum_db=db(wave_abs[j]**2),
                 cancellation_ratio=norm(data['all'][j])/wave_abs[j]if wave_abs[j]else None,absolute_valid=False))
            for label,old in [('all','all_both'),('frozen','all_frozen'),('family','family_both'),('fund_input','fund_input_both')]:
                key=code(core,a[j],d[j])+'_'+old+'_180'
                if key not in reference:continue
                truth=reference[key];actual=data[label][j]
                scale=max(norm(truth),1.e-35)
                bench.append(dict(**header,term=label,panel_db=db(energy(actual)),node_db=db(energy(truth)),
                     panel_minus_node_db=db(energy(actual)/scale**2),difference_norm=norm(actual-truth),
                     relative_field_error=norm(actual-truth)/scale,absolute_valid=False))
    actual=[r for r in bench if r['term']=='all']
    frozen=[r for r in bench if r['term']=='frozen']
    if reference:assert len(actual)==4*len(CHOICES[tag])
    test=dict(direct_checks=len(actual),max_field_error=max((r['relative_field_error']for r in actual),default=None),
         max_shift_db=max((abs(r['panel_minus_node_db'])for r in actual if r['panel_minus_node_db']is not None),default=None),
         max_frozen_error=max((r['relative_field_error']for r in frozen),default=None),
         exceed_one_db=sum(r['panel_minus_node_db']is None or abs(r['panel_minus_node_db'])>1. for r in actual))
    if not bench:
        bench=[dict(board=tag,mesh=k,level=level,status='No independent nodal replay at this tier.',absolute_valid=False)]
    cwrite('summary.csv',rows);cwrite('controls.csv',bench)
    np.savez_compressed('powers.npz',**fields);np.savez_compressed('history.npz',**waves)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(**diag,**test,board=tag,mesh=k,level=level,directed=n,panels=m,elapsed_seconds=time.perf_counter()-tic,
        phase='Isolated launch and suffix demodulated to the nearest anchors. Common carrier restored with 100 um on each lead. Alpha 0.005 dB/mm applies to the path inside the board.',
        approximation='Core phase and geometry at all quadrature nodes. Demodulated isolated amplitudes at panel midpoints. The exact coextensive center is integrated with a sinc.',
        history_order='Look up rows by position_row0. First n anchors, m emitting positions, m receiving positions in panels.npz order. Receiver-side waves correspond to the reversed directed row.',
        omissions='radiation, polarization, backscatter, depletion, separated interaction regions, physical background and end-face overlap',absolute_valid=False))
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]))
