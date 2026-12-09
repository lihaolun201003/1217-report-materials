"""Checkpoint reconciliation, original count-SA controls and source-specific error audits."""
from collections import defaultdict
from scipy.stats import spearmanr
import warnings,time
from study import *
from finish import EX,collection,board_data
from proxy import SEEDS,SA
from vbr import tasks,layer_assign
def original_control():
    for name in ['G4','variable_radius','G6']:
        contract=tasks.process_contract(FROZEN)
        contract['payload']=read(geom_path(name))
        instance=layer_assign.build_instance(contract)
        for seed in SEEDS:
            t=time.perf_counter()
            res=layer_assign.anneal(instance,seed=seed,iterations=6000)
            res['seconds']=time.perf_counter()-t
            res['source']='unmodified vbr.layer_assign.anneal'
            res['initial_cost']=layer_assign.total_cost(instance,instance['initial'])
            res['T0']=2.;res['Tend']=.02
            save(SA/'original_E0'/f'{name}_{seed}.json',res)
def diag():
    measures=[]; check=[]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for name in ['G4','variable_radius','G6','G7']:
            hist=[dict(h,mode=r['mode'],seed=r['seed'],start=name) for r in collection() if r['status']=='searched' and r['start']==name and r['mode'] in ('A','B','P0','P1','P2','C','D') for h in r['history']]
            unique={tuple(h['route_ids']):h for h in hist}
            for key in ['proxy_count','proxy_cross_db','proxy_joint_db']:
                hs=list(unique.values())
                corr=spearmanr([h[key] for h in hs],[h['mean_db'] for h in hs]).statistic
                measures.append(dict(start=name,proxy=key,distinct_states=len(hs),spearman_r=float(corr) if np.isfinite(corr) else None))
            # Independent physical arc/line reconstruction at three checkpoints per
            # group in the first seed; all terminal geometries get a separate raw replay.
            for h in hist:
                if h['seed']!=17 or h['mode'] not in ('A','B','C','D','P0','P1','P2') or h['step'] not in (256,512,768):continue
                b,e=full_board(board_data(h),name)
                gap=abs(b[:,:4].sum(1).mean()-h['mean_db'])
                if gap>2e-6 or len(e)!=h['actual_events']:raise ValueError(h)
                check.append(dict(start=name,mode=h['mode'],seed=17,step=h['step'],mean_error_db=gap,events=len(e),mean_db=h['mean_db'],proxy_mean_db=h['proxy_joint_db']))
    table(ROOT/'02_weighted_conflict_graph/state_correlations.csv',measures)
    table(SA/'raw_checkpoint_reconciliation.csv',check)
if __name__=='__main__':
    original_control()
    diag()

