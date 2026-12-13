"""Joint mean + 0.10 * maximum epigraph. The mean and bottleneck can be certified separately."""
from opt_solve import *
def joint(b):
    j0=b.sel(jread(MILP/'O3/solution.json')['selected_indices'])
    opt=int(b.v[j0].sum());low=int(np.minimum.reduceat(b.v,b.lo).max())
    assert b.v[j0].max()==low
    q=100000
    m=np.minimum.reduceat(b.v,b.lo)
    c=np.r_[(b.v-m[b.row])/q,N*.1]
    n=b.n
    keep=(b.v>low)
    diff=np.maximum(0,b.v-low)/q
    epigraph=b.E@sparse.diags(diff)
    cons=[LinearConstraint(sparse.hstack([b.A,np.zeros((b.A.shape[0],1))]),-np.inf,1.),
          LinearConstraint(sparse.hstack([b.E,np.zeros((N,1))]),1.,1.),
          LinearConstraint(sparse.hstack([epigraph,-np.ones((N,1))]),-np.inf,0.)]
    print('O5 mean + 0.1 max',utc(),opt,low,flush=True)
    trial=milp(c,integrality=np.r_[np.ones(n),0],bounds=Bounds(0,np.r_[np.ones(n),np.max(diff)]),
         constraints=cons,options=dict(mip_rel_gap=0.,disp=True,time_limit=1200,presolve=True))
    assert trial.success and max(abs(trial.x[:-1]-np.rint(trial.x[:-1])))<1.e-5
    ids=np.flatnonzero(trial.x[:-1]>.5)
    assert len(ids)==N and b.v[ids].max()==low and int(b.v[ids].sum())==opt and abs(trial.x[-1])<1.e-7
    status=dict(method='scipy.optimize.milp/HiGHS epigraph',status=int(trial.status),success=bool(trial.success),
       message=trial.message,nodes=int(trial.mip_node_count),relative_gap_offset_objective=float(trial.mip_gap),
       scale=q,dual_joint_db=(trial.mip_dual_bound*q+int(m.sum()))/N/SCALE+low*.1/SCALE,
       mean_proof='O3',bottleneck_ndb=low,joint_times_10N_ndb=int(10*opt+N*low))
    cfg=dict(tag='O5',cap=None,threshold=None,full_planar_F=False,cost='mean_cost_ndb',target='joint',max_weight=0.10)
    record(b,'O5',ids,cfg,status,b.v)
if __name__=='__main__':joint(Problem())
