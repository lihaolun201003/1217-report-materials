"""Loss master MILPs, with independently checkable integer costs and witnesses."""
from opt_problem import *
import argparse
def restrictions(b,tag):
    cfg=dict(tag=tag,cap=None,threshold=None,full_planar_F=False,cost='mean_cost_ndb',target='mean')
    bottleneck=int(np.maximum.reduce(np.minimum.reduceat(b.v,b.lo)))
    if tag in ('R0','R1','R2','R3'):return jread(MILP/'ceilings/spec.json')['groups'][tag]
    if tag=='O0':cfg.update(cost='lifts',target='reference')
    elif tag=='O1':cfg.update(cap=1778)
    elif tag=='O2':cfg.update(cap=1778,threshold=bottleneck,target='worst_then_mean')
    elif tag=='O3':pass
    elif tag=='O4':cfg.update(threshold=bottleneck,target='worst_then_mean')
    elif tag=='O7':cfg.update(cost='upper_cost_ndb',target='mean_upper_pressure')
    elif tag.startswith('P') and tag[1:].isdigit():cfg.update(cap=int(tag[1:]))
    elif tag.startswith(('Q','H')) and tag[1:].isdigit():
        cap=int(tag[1:])
        assert 1778<=cap<=1815 and bottleneck==1394420792
        mid=min(j for j in map(int,b.v) if j>bottleneck)
        assert mid==1414457147
        cfg.update(cap=cap,threshold=bottleneck if tag[0]=='Q' else mid,target='peak_constrained_mean')
    elif tag.startswith('T') and tag[1:].isdigit():cfg.update(threshold=int(tag[1:]),target='epsilon_sum')
    elif tag.startswith('B') and tag[1:].isdigit():cfg.update(cap=1778,threshold=int(tag[1:]),target='epsilon_fixed')
    elif tag.startswith('E') and tag[1:].isdigit():cfg.update(**{**restrictions(b,'O'+tag[1:]),'tag':tag,'full_planar_F':True})
    else:raise ValueError(tag)
    return cfg

def setup(b,cfg):
    mask=b.complete.copy() if cfg['full_planar_F'] else np.ones(b.n,dtype=bool)
    if cfg['threshold'] is not None:mask&=b.v<=cfg['threshold']
    if 'dropped' in cfg:mask[cfg['dropped']]=False
    return b.column(cfg['cost']),mask

def record(b,tag,j,cfg,status,cost):
    folder=MILP/tag
    folder.mkdir(parents=True,exist_ok=True)
    b.validate(j)
    q=b.show(j)
    if cfg['cap'] is not None:assert q['lifts']<=cfg['cap']
    if cfg['threshold'] is not None:assert q['max_ndb']<=cfg['threshold']
    if cfg['full_planar_F']:assert q['guarded_routes']==0
    info=dict(spec=cfg,statistics=q,solver=status,selected_indices=[int(b.coords[x][1]) for x in j],
            integer_sum=int(cost[j].sum()),source_sha256=sha(MILP/'candidate_costs.csv'),proof_sha256=sha(PREV))
    jwrite(folder/'solution.json',info)
    print('retained',tag,q,'ndb or counts',info['integer_sum'],flush=True)

def solve(b,tag,seconds=900):
    cfg=restrictions(b,tag)
    print('start',utc(),cfg,flush=True)
    v,mask=setup(b,cfg)
    if tag=='O0':
        return record(b,tag,b.base,cfg,dict(method='archived exact certificate',dual=1778,gap=0),v)
    d=b.prune(mask)
    if d is None:
        print('infeasible by arc consistency',flush=True)
        return
    keep=b.keep(d)
    mins=np.minimum.reduceat(v,b.lo)
    c=(v-mins[b.row])/100000.
    con=[LinearConstraint(b.E[:,keep],1.,1.),LinearConstraint(b.A[:,keep],-np.inf,1.)]
    if cfg['cap'] is not None:
        con.append(LinearConstraint(b.lift[keep],1778.,cfg['cap']))
    trial=milp(c[keep],integrality=1,bounds=Bounds(0,1),constraints=con,
            options=dict(mip_rel_gap=0.,disp=True,time_limit=seconds,presolve=True))
    print('end',utc(),trial.message,flush=True)
    if trial.x is None:
        print('no incumbent, status',trial.status,flush=True)
        return
    assert max(abs(trial.x-np.rint(trial.x)))<1.e-5
    sel=keep[trial.x>.5]
    bound=trial.mip_dual_bound*100000+int(mins.sum())
    final=dict(method='scipy.optimize.milp/HiGHS',status=int(trial.status),success=bool(trial.success),message=trial.message,
              nodes=int(trial.mip_node_count),relative_gap_offset_objective=float(trial.mip_gap),
              row_offset=int(mins.sum()),cost_scale=100000,dual_sum_units=float(bound),time_limit_s=seconds)
    assert abs(v[sel].sum()-(trial.fun*100000+mins.sum()))<1.
    record(b,tag,sel,cfg,final,v)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('tags',nargs='+');ap.add_argument('--seconds',type=int,default=900)
    a=ap.parse_args()
    b=Problem()
    for tag in a.tags:solve(b,tag,a.seconds)
