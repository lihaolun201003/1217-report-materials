"""Additional minimax design, fixed lifts and fully observed stress profiles.
Read only the existing rounded costs. Missing values remove a candidate.
No propagation or optical simulation. CLI uses --solve for the MILP only.
"""
from opt_problem import *
import gzip
D=MILP/'robust32';H=D/'R4';C=MILP/'ceilings';TAG='robust32/R4'
def costs(b):
    with gzip.open(C/'profile_costs.csv.gz','rt') as f:prof=list(csv.DictReader(f))
    with gzip.open(C/'process_costs.csv.gz','rt') as f:local=list(csv.DictReader(f))
    fields=list(prof[0])[3:]+list(local[0])[2:]
    assert len(fields)==len(set(fields))==32 and fields[0]=='v3'
    packed={}
    for j,(r,a,q) in enumerate(zip(prof,local,b.data)):
        assert j==int(r['index'])==int(a['index']) and r['route_hash']==a['route_hash']==q['route_hash']
        if b.complete[j] and all(a.values()):
            raw={**r,**a}
            packed[j]=np.array([int(raw[k]) for k in fields],dtype=np.int64)
            assert packed[j][0]==b.v[j]
    assert len(prof)==len(local)==b.n
    base=np.stack([packed[j] for j in b.base])
    peak=base.max(axis=0)
    yes={j for j,v in packed.items() if np.all(v<=peak)}
    mask=np.array([i in yes for i in range(b.n)])
    prev=jread(MILP/'R3/solution.json')['spec']
    assert (~mask).nonzero()[0].tolist()==prev['dropped'] and len(yes)==8318
    idx=b.keep(b.prune(mask))
    cap=np.stack([packed[j] for j in idx])
    delta=cap-base[b.row[idx],:]
    assert delta.shape==(len(idx),32)
    return fields,base,peak,idx,delta
def run(seconds=900):
    b=Problem()
    fields,base,peak,ids,diff=costs(b)
    print('eligible 8318 retained after consistency',len(ids),'profiles',len(fields),flush=True)
    # max over profiles of the difference from O0, before division by 1024.
    factor=1e5
    n=len(ids)
    A=sparse.vstack([b.E[:,ids],b.A[:,ids],b.lift[ids][None,:]],format='csr')
    rhs=np.r_[np.ones(A.shape[0]-1),1778.]
    lb=rhs.copy();lb[1024:-1]=-np.inf
    B=sparse.bmat([[A,None],[sparse.csr_matrix(diff.T/factor),-np.ones((len(fields),1))]],format='csr')
    lim=np.r_[rhs,np.zeros(len(fields))]
    con=LinearConstraint(B,np.r_[lb,np.full(len(fields),-np.inf)],lim)
    now=utc()
    trial=milp(np.r_[np.zeros(n),1.],integrality=np.r_[np.ones(n),0],
        bounds=Bounds(np.r_[np.zeros(n),-np.inf],np.r_[np.ones(n),0.]),constraints=con,
        options=dict(mip_rel_gap=0.,disp=True,time_limit=seconds,presolve=True))
    print('solver',trial.message,flush=True)
    assert trial.x is not None and np.max(abs(trial.x[:-1]-np.rint(trial.x[:-1])))<1e-5
    keep=trial.x[:-1]>.5
    opts=ids[keep];b.validate(opts)
    exact=diff[keep].sum(axis=0)
    table=dict(zip(fields,exact.tolist()))
    bound=trial.mip_dual_bound*factor;score=int(exact.max())
    stats=b.show(opts)
    assert abs(trial.fun*factor-score)<5. and stats['lifts']==1778 and stats['guarded_routes']==0
    assert (exact<0).all() and np.all((diff[keep]+base).max(axis=0)<=peak)
    print('max difference, raw dual, upper',fields[exact.argmax()],bound,score,score/1024e9,flush=True)
    print(stats,table,flush=True)
    cfg=dict(tag=TAG,cap=1778,target='minimize maximum scenario mean difference from original O0',admissible=8318,
          profile_count=32,nominal_peak_upper_db=peak[0]/1e9,
          source_hashes={a.relative_to(ROOT).as_posix():sha(a) for a in [C/'profile_costs.csv.gz',C/'process_costs.csv.gz',
             MILP/'R3/solution.json',MILP/'cliques.json.gz',MILP/'O0/solution.json']})
    status=dict(solver='scipy.optimize.milp/HiGHS',started=now,finished=utc(),success=bool(trial.success),status=int(trial.status),
         message=trial.message,nodes=int(trial.mip_node_count),time_limit=seconds,relative_gap=float(trial.mip_gap),
         unrounded_lower_ndb=float(bound),upper_ndb=score,lower_db=float(bound)/1024e9,upper_db=score/1024e9)
    info=dict(spec=cfg,statistics=stats,solver=status,selected_indices=[int(b.coords[j][1]) for j in opts],max_delta_ndb=score,
         profile_delta_sum_ndb=table,source_sha256=sha(MILP/'candidate_costs.csv'),proof_sha256=sha(PREV))
    jwrite(H/'solution.json',info)
if __name__=='__main__':
    if '--solve' in sys.argv:run()
    else:print(__doc__)

